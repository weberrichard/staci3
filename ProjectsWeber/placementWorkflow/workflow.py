#!/usr/bin/env python3
"""Reproducible, private placement -> common evaluator -> gamma/count figure."""
import argparse
import csv
import fcntl
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import platform
import random
import re
import statistics
import subprocess
import time
import threading
import tempfile
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
from collections import defaultdict
from methods import STRATEGIES, OBJECTIVES, canonical, n_rule, n_minus_one
from nsga2 import DEFAULTS as NSGA2_OPTIONS, settings as nsga2_settings
from valve_cost import MODEL as COST_MODEL, total_cost, unit_cost
from cache_store import EvaluationStore


def digest(path):
    hasher = hashlib.sha256()
    with Path(path).open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            hasher.update(block)
    return hasher.hexdigest()


def json_hash(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def write_json(path, value):
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, sort_keys=True, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def external_output(path):
    path = Path(path).resolve()
    if any((p / ".git").exists() for p in (path, *path.parents)):
        raise ValueError("Run outputs must be outside every Git worktree")
    return path


class EvaluationFailed(RuntimeError):
    pass


class Evaluator:
    def __init__(self, config, output, context_hash, input_hash, binary_hash):
        self.config, self.output, self.context_hash = config, output, context_hash
        self.input_hash, self.binary_hash = input_hash, binary_hash
        self.counts = dict(requests=0, cache_hits=0, executed=0, hydraulic_solves=0, failures=0)
        self.lock = threading.Lock()
        self.cache=EvaluationStore(output)

    def close(self): self.cache.close()
    def __del__(self):
        if hasattr(self,'cache'): self.cache.close()

    def verify_context(self):
        if digest(self.config["input"]) != self.input_hash:
            raise RuntimeError("Input changed during the run")
        if digest(self.config["evaluator"]) != self.binary_hash:
            raise RuntimeError("Evaluator changed during the run")

    def call(self, action, result, selection=None, fidelity="full"):
        self.verify_context()
        command = [self.config["evaluator"], "--action", action, "--input", self.config["input"],
                   "--output", str(result), "--policy", self.config["candidate_policy"], "--fidelity", fidelity]
        if selection is not None:
            command += ["--selection", str(selection)]
        for key in ("desired_pressure", "min_pressure", "pd_exponent"):
            command += ["--" + key.replace("_", "-"), str(self.config["physics"][key])]
        result.parent.mkdir(parents=True, exist_ok=True)
        with result.with_suffix(".log").open("w", encoding="utf-8") as log:
            try:
                process = subprocess.run(command, cwd=result.parent, stdin=subprocess.DEVNULL,
                                         stdout=log, stderr=subprocess.STDOUT,
                                         timeout=self.config["evaluation_timeout_s"])
            except subprocess.TimeoutExpired:
                write_json(result, {"status": "failed", "error": "Evaluator timeout"})
                return json.loads(result.read_text())
        if not result.exists():
            write_json(result, {"status": "failed", "error": f"Evaluator exited {process.returncode} without a result"})
        data = json.loads(result.read_text())
        if process.returncode != 0 and data.get("status") == "ok":
            data = {"status":"failed", "error":f"Evaluator exited {process.returncode} after writing a success result"}
            write_json(result, data)
        return data

    def evaluate(self, positions=None, fidelity="full", original=False):
        self.verify_context()
        with self.lock: self.counts["requests"] += 1
        layout = "original" if original else sorted(positions)
        layout_hash = json_hash({"context": self.context_hash, "layout": layout})
        data=self.cache.get(layout_hash,fidelity)
        if fidelity == "approx":
            candidate = self.cache.get(layout_hash,'full')
            if candidate is not None and candidate.get("status") == "ok": data=candidate
        hit = data is not None
        if hit:
            with self.lock: self.counts["cache_hits"] += 1
        else:
            scratch=self.output/'scratch'; scratch.mkdir(exist_ok=True)
            with tempfile.TemporaryDirectory(dir=scratch) as name:
                directory=Path(name); selection=directory/'selection.ids'; result=directory/(fidelity+'.json')
                if not original: selection.write_text(''.join(f'{i}\n' for i in positions))
                data=self.call('original' if original else 'evaluate',result,None if original else selection,fidelity)
                log=result.with_suffix('.log')
                self.cache.put(layout_hash,layout,data,log.read_bytes() if log.exists() else b'',fidelity)
            with self.lock:
                self.counts["executed"] += 1
                self.counts["hydraulic_solves"] += data.get("hydraulic_solves", 0)
        with self.lock:
            with (self.output / "evaluation_trace.jsonl").open("a", encoding="utf-8") as trace:
                trace.write(json.dumps({"layout_sha256": layout_hash, "fidelity": fidelity,
                                        "cache_hit": hit, "status": data.get("status")}) + "\n")
        if data.get("status") != "ok":
            with self.lock: self.counts["failures"] += 1
            raise EvaluationFailed(f"{data.get('error', 'Evaluator failed')}: {layout_hash}")
        expected = ("gamma_approx", "sigma_gamma_approx") + (("gamma", "sigma_gamma") if fidelity == "full" else ())
        if any(not isinstance(data.get(k), (int, float)) or not math.isfinite(data[k]) for k in expected):
            raise EvaluationFailed(f"Nonfinite/missing metric: {layout_hash}")
        if not original and data["actual_valves"] != len(positions):
            raise EvaluationFailed("Actual installed valve count mismatch")
        diameters = data.get("valve_diameters_mm")
        if not isinstance(diameters, list) or len(diameters) != data["actual_valves"]:
            raise EvaluationFailed("Missing/mismatched valve diameters for equipment cost")
        data["valve_cost_eur"], data["cost_extrapolated_valves"] = total_cost(diameters)
        return data, layout_hash, hit


def validate(raw):
    allowed = {"schema_version", "input", "evaluator", "candidate_policy", "budgets", "seeds",
               "methods", "physics", "max_objective_evaluations", "evaluation_timeout_s", "title", "evaluation_workers"}
    if set(raw) - allowed or raw.get("schema_version") != 1:
        raise ValueError("Unknown config field or schema version")
    config = dict(raw)
    for key in ("input", "evaluator"):
        config[key] = str(Path(config[key]).resolve(strict=True))
    if not os.access(config["evaluator"], os.X_OK):
        raise ValueError("Evaluator is not executable")
    config.setdefault("candidate_policy", "junction_ends")
    if config["candidate_policy"] not in ("junction_ends", "all_pipe_ends"):
        raise ValueError("Unknown candidate policy")
    config.setdefault("physics", {"desired_pressure": 10., "min_pressure": 0., "pd_exponent": 2.5})
    physics = config["physics"]
    if set(physics) != {"desired_pressure", "min_pressure", "pd_exponent"}:
        raise ValueError("Incomplete/unknown physics parameters")
    if not all(type(v) in (float, int) and math.isfinite(v) for v in physics.values()):
        raise ValueError("Nonfinite physics parameter")
    if not (0 <= physics["min_pressure"] < physics["desired_pressure"] and physics["pd_exponent"] > 0):
        raise ValueError("Invalid pressure-demand parameters")
    for key, default in (("max_objective_evaluations", 100), ("evaluation_timeout_s", 300)):
        config.setdefault(key, default)
        if type(config[key]) is not int or config[key] <= 0:
            raise ValueError(f"{key} must be a positive integer")
    config.setdefault("evaluation_workers", 1)
    if type(config["evaluation_workers"]) is not int or not 1 <= config["evaluation_workers"] <= 8:
        raise ValueError("evaluation_workers must be an integer from 1 to 8")
    if (not isinstance(config["seeds"], list) or not config["seeds"]
            or any(type(s) is not int or s < 0 for s in config["seeds"])
            or len(set(config["seeds"])) != len(config["seeds"])):
        raise ValueError("Seeds must be unique nonnegative integers")
    ids = set()
    for method in config["methods"]:
        extra = set(NSGA2_OPTIONS) if method.get("strategy") == "nsga2" else set()
        if set(method) - ({"id", "strategy", "objective", "placements"} | extra):
            raise ValueError("Unknown method field")
        name, strategy = method["id"], method["strategy"]
        if not re.fullmatch(r"[A-Za-z][A-Za-z0-9_.-]*", name) or name in ids or name in ("original", "N", "N_minus_one"):
            raise ValueError("Invalid, duplicate or reserved method ID")
        ids.add(name)
        if strategy not in STRATEGIES or method.get("objective", "gamma") not in OBJECTIVES:
            raise ValueError("Unknown strategy/objective")
        if strategy == "external" or (strategy == "nsga2" and "placements" in method):
            method["placements"] = str(Path(method["placements"]).resolve(strict=True))
        if strategy == "nsga2":
            nsga2_settings(method, cap=config["max_objective_evaluations"])
    if not config["methods"]:
        raise ValueError("At least one comparison method is required")
    return config


def prepare(config, output):
    source_files = [Path(__file__).with_name(name) for name in ("workflow.py", "methods.py", "nsga2.py", "valve_cost.py", "cache_store.py")]
    packages = ("matplotlib", "numpy", "pymoo", "scipy", "moocore")
    versions = {}
    for package in packages:
        try: versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError: versions[package] = None
    if any(m["strategy"] == "nsga2" for m in config["methods"]) and versions["pymoo"] != "0.6.2":
        raise ValueError("NSGA-II requires the tested pymoo==0.6.2; install requirements.txt")
    identity = {"config": config, "input_sha256": digest(config["input"]),
                "evaluator_sha256": digest(config["evaluator"]), "python": platform.python_version(),
                "package_versions": versions,
                "valve_cost_model": COST_MODEL,
                "workflow_sources": {p.name: digest(p) for p in source_files},
                "external_sha256": {m["id"]: digest(m["placements"]) for m in config["methods"] if "placements" in m}}
    context_hash = json_hash(identity)
    manifest = output / "manifest.json"
    if manifest.exists() and json.loads(manifest.read_text())["context_sha256"] != context_hash:
        raise ValueError("Run context changed: use a new output directory")
    evaluator = Evaluator(config, output, context_hash, identity["input_sha256"], identity["evaluator_sha256"])
    data = evaluator.call("describe", output / "catalog.json")
    if data.get("status") != "ok":
        raise EvaluationFailed(data.get("error", "Normalization failed"))
    ids = [c["id"] for c in data["candidates"]]
    if ids != list(range(len(ids))):
        raise ValueError("Catalog IDs are not canonical")
    for candidate in data["candidates"]:
        unit_cost(candidate["diameter_mm"])
    n = len(n_rule(data)); budgets = []
    for item in config["budgets"]:
        if type(item) is int:
            k = item
        elif isinstance(item, str) and re.fullmatch(r"N(?:-[0-9]+)?", item):
            k = n - (int(item[2:]) if "-" in item else 0)
        else:
            raise ValueError("Budget must be an integer or N/N-<integer>")
        if not 0 <= k <= len(ids):
            raise ValueError("Budget outside the candidate universe")
        budgets.append(k)
    budgets = sorted(set(budgets))
    if not budgets:
        raise ValueError("Empty budget grid")
    estimates = {}
    for method in config["methods"]:
        if method["strategy"] == "greedy_removal":
            if max(budgets) > n:
                raise ValueError("Greedy-removal starts from N; requested count exceeds N")
            estimates[method["id"]] = 1 + sum(range(min(budgets) + 1, n + 1))
            if estimates[method["id"]] > config["max_objective_evaluations"]:
                raise ValueError(f"{method['id']} needs {estimates[method['id']]} proposals per seed; increase the explicit cap or narrow the smoke grid")
        elif method["strategy"] == "nsga2":
            options = nsga2_settings(method, budgets, len(ids), config["max_objective_evaluations"])
            estimates[method["id"]] = options["population_size"] * options["generations"]
        else:
            estimates[method["id"]] = 0
    identity.update(context_sha256=context_hash, catalog_sha256=digest(output / "catalog.json"),
                    resolved_budgets=budgets, n_rule_count=n, objective_proposals_per_seed=estimates)
    git = subprocess.run(["git", "-C", str(Path(__file__).parent), "rev-parse", "HEAD"], capture_output=True, text=True)
    identity["git_revision"] = git.stdout.strip() if git.returncode == 0 else None
    revision_file=Path(__file__).with_name("SOURCE_REVISION")
    if identity["git_revision"] is None and revision_file.exists():
        revision=revision_file.read_text().strip()
        if not re.fullmatch(r"[0-9a-f]{40}",revision):
            raise ValueError("Invalid frozen source revision")
        identity["git_revision"]=revision
    for method in config["methods"]:
        if method["strategy"] == "external" or (method["strategy"] == "nsga2" and "placements" in method):
            for seed in config["seeds"]:
                context = SimpleNamespace(catalog=data, budgets=budgets, seed=seed,
                                          catalog_hash=identity["catalog_sha256"], input_hash=identity["input_sha256"])
                list(STRATEGIES["external"](context, method))
    write_json(manifest, identity)
    return evaluator, data, identity


def summarize(rows, output):
    groups = defaultdict(list)
    for row in rows:
        groups[row["method"], row["kind"], row["n_valves"]].append(row)
    summary = []
    for (method, kind, count), members in sorted(groups.items()):
        values = [m["gamma"] for m in members]
        costs = [m["valve_cost_eur"] for m in members]
        summary.append(dict(method=method, kind=kind, n_valves=count, n_samples=len(values),
                            n_unique_layouts=len({m["layout_sha256"] for m in members}),
                            gamma_mean=statistics.mean(values), gamma_min=min(values), gamma_max=max(values),
                            gamma_std=statistics.stdev(values) if len(values) > 1 else 0.,
                            valve_cost_eur_mean=statistics.mean(costs), valve_cost_eur_min=min(costs),
                            valve_cost_eur_max=max(costs),
                            cost_extrapolated_valves_max=max(m["cost_extrapolated_valves"] for m in members)))
    for filename, records in (("results.csv", rows), ("summary.csv", summary)):
        with (output / filename).open("w", newline="", encoding="utf-8") as target:
            writer = csv.DictWriter(target, fieldnames=list(records[0])); writer.writeheader(); writer.writerows(records)
    return summary


def plot(summary, output, title, rows=None):
    os.environ["MPLCONFIGDIR"] = str(output / ".matplotlib")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator
    labels = {"original":"Original network", "N":"N rule", "N_minus_one":"N−1 rule",
              "nsga2":"NSGA-II", "criticality":"Greedy vulnerability"}
    fig, axis = plt.subplots(figsize=(8, 5))
    for method in sorted({r["method"] for r in summary}):
        points = sorted((r for r in summary if r["method"] == method), key=lambda r: r["n_valves"])
        x, y = [r["n_valves"] for r in points], [r["gamma_mean"] for r in points]
        lo, hi = [r["gamma_min"] for r in points], [r["gamma_max"] for r in points]
        if points[0]["kind"] == "reference":
            axis.errorbar(x, y, yerr=[[a-b for a,b in zip(y,lo)], [a-b for a,b in zip(hi,y)]],
                          fmt={"original":"*", "N":"s", "N_minus_one":"^"}[method], capsize=3, markersize=8, label=labels.get(method, method))
        else:
            line, = axis.plot(x, y, "o-", label=labels.get(method, method))
            axis.fill_between(x, lo, hi, color=line.get_color(), alpha=.15)
    axis.set(xlabel="Number of isolation valves", ylabel="Length-weighted relative demand shortfall, γ", title=title)
    axis.set_xlim(left=0); axis.set_ylim(bottom=0)
    axis.xaxis.set_major_locator(MaxNLocator(integer=True)); axis.grid(alpha=.25); axis.legend()
    fig.text(.5, .005, "Lines: seed means; shading/error bars: observed min–max (not confidence intervals)", ha="center", fontsize=8)
    fig.tight_layout(rect=(0, .025, 1, 1))
    for extension in ("png", "svg"):
        fig.savefig(output / ("vulnerability_vs_valves." + extension), dpi=300)
    plt.close(fig)
    if rows is not None:
        fig, axis = plt.subplots(figsize=(8, 5))
        optimized_cost = False
        for method in sorted({r["method"] for r in rows}):
            members = [r for r in rows if r["method"] == method]
            fronts = []
            for path in sorted((output/"searches"/method).glob("*/pareto_front.jsonl")):
                status = json.loads(path.with_name("optimizer_status.json").read_text())
                if status["investment_objective"] != "valve_cost_eur":
                    continue
                # Bound rendering memory; complete, unthinned fronts stay on disk.
                points = []
                with path.open(encoding="utf-8") as source:
                    for line in source:
                        r = json.loads(line)
                        points.append({k:r[k] for k in ("gamma", "valve_cost_eur", "n_valves")})
                        if len(points) > 8000:
                            points = points[::2]
                fronts.extend(points)
                if len(fronts) > 16000:
                    fronts = fronts[::2]
                axis.plot([r["valve_cost_eur"] for r in points], [r["gamma"] for r in points], alpha=.15, linewidth=.8)
            if fronts:
                optimized_cost = True
                best, pooled = math.inf, []
                for r in sorted(fronts, key=lambda r:(r["valve_cost_eur"], r["gamma"])):
                    if r["gamma"] < best:
                        pooled.append(r); best = r["gamma"]
                axis.plot([r["valve_cost_eur"] for r in pooled], [r["gamma"] for r in pooled],
                          "o-", markersize=3, linewidth=1.5, label=labels.get(method, method)+" cost–γ front")
            elif members[0]["kind"] == "reference":
                axis.scatter([r["valve_cost_eur"] for r in members], [r["gamma"] for r in members],
                             marker={"original":"*", "N":"s", "N_minus_one":"^"}[method], s=55, label=labels.get(method, method), zorder=5)
            else:
                points = sorted((r for r in summary if r["method"] == method), key=lambda r:r["n_valves"])
                axis.plot([r["valve_cost_eur_mean"] for r in points], [r["gamma_mean"] for r in points],
                          "o-", markersize=3, label=labels.get(method, method)+" seed mean")
        axis.set(xlabel="Estimated valve equipment cost [EUR]", ylabel="Length-weighted relative demand shortfall, γ", title=title)
        axis.set_xlim(left=0); axis.set_ylim(bottom=0)
        axis.grid(alpha=.25); axis.legend()
        extrapolated = max(r["cost_extrapolated_valves"] for r in rows)
        note = "NSGA-II: pooled nondominated cost–γ evaluations; faint lines: individual seeds." if optimized_cost else "Selected count layouts; not a cost-optimized Pareto front."
        fig.text(.5, .005, note+f" Extrapolated valves/layout: 0–{extrapolated}.",
                 ha="center", fontsize=7)
        fig.tight_layout(rect=(0, .025, 1, 1))
        for extension in ("png", "svg"):
            fig.savefig(output / ("vulnerability_vs_cost." + extension), dpi=300)
        plt.close(fig)


def execute(config, output):
    previous_path=output/"run_status.json"
    previous_status=json.loads(previous_path.read_text()) if previous_path.exists() else {}
    if previous_status.get("status")=="complete" and not (output/"manifest.json").exists():
        raise ValueError("Completed run is missing its provenance manifest")
    evaluator, catalog, manifest = prepare(config, output)
    reuse_completed=previous_status.get("status")=="complete"
    if reuse_completed and not (output/"first_completion.json").exists():
        write_json(output/"first_completion.json", {"run_status":previous_status,
                   "searches":json.loads((output/"searches.json").read_text())})
    if (output/"analysis_status.json").exists():
        write_json(output/"analysis_status.json", {"status":"stale", "report_valid":False})
    write_json(output / "run_status.json", {"status":"running", "figure_valid":False})
    rows, searches = [], {}

    def record(method, kind, seed, positions, search_id=""):
        data, key, hit = evaluator.evaluate(positions, original=positions is None)
        count = data["actual_valves"]
        if positions is not None:
            positions = canonical(positions, count, len(catalog["candidates"]))
            write_json(output / "placements" / f"{method}_{seed}_{count}.json",
                       {"schema_version": 1, "catalog_sha256": manifest["catalog_sha256"],
                        "method": method, "seed": seed, "n_valves": count, "positions": positions})
        rows.append(dict(method=method, kind=kind, seed=seed, n_valves=count, gamma=data["gamma"],
                         gamma_approx=data["gamma_approx"], sigma_gamma=data["sigma_gamma"],
                         valve_cost_eur=data["valve_cost_eur"], cost_extrapolated_valves=data["cost_extrapolated_valves"],
                         sigma_gamma_approx=data["sigma_gamma_approx"], segments=data["segment_count"],
                         layout_sha256=key, search_id=search_id, final_cache_hit=hit,
                         final_executed_hydraulic_solves=0 if hit else data["hydraulic_solves"]))

    record("original", "reference", 0, None)
    record("N", "reference", 0, n_rule(catalog))
    for seed in config["seeds"]:
        record("N_minus_one", "reference", seed, n_minus_one(catalog, random.Random(seed)))
    for method in config["methods"]:
        for seed in config["seeds"]:
            start = time.perf_counter(); before = evaluator.counts.copy(); proposals = 0
            if "placements" in method and digest(method["placements"]) != manifest["external_sha256"][method["id"]]:
                raise ValueError("External/warm-start placements changed during the run")

            def fitness_many(placements, objective):
                nonlocal proposals
                if proposals + len(placements) > config["max_objective_evaluations"]:
                    raise RuntimeError("Objective proposal budget exhausted")
                proposals += len(placements)
                # The single coordinator deduplicates before submission. No two
                # workers can write the same layout/fidelity in one batch; all
                # batches join before the next starts. Solver objects are never
                # shared, and accounting/trace writes are protected by a lock.
                keys = [tuple(sorted(p)) for p in placements]
                unique = list(dict.fromkeys(keys))
                def score(key):
                    try:
                        data, _, _ = evaluator.evaluate(list(key), OBJECTIVES[objective])
                        return data[objective]
                    except EvaluationFailed:
                        return math.inf
                workers = min(config["evaluation_workers"], len(unique))
                if workers > 1:
                    with ThreadPoolExecutor(max_workers=workers) as pool:
                        scores = list(pool.map(score, unique))
                else:
                    scores = [score(key) for key in unique]
                by_key = dict(zip(unique, scores))
                return [by_key[key] for key in keys]

            def fitness(positions, objective):
                return fitness_many([positions], objective)[0]

            context = SimpleNamespace(catalog=catalog, budgets=manifest["resolved_budgets"],
                                      rng=random.Random(seed), seed=seed, fitness=fitness,
                                      reuse_completed_search=reuse_completed,
                                      fitness_many=fitness_many, evaluation_workers=config["evaluation_workers"],
                                      search_directory=output / "searches" / method["id"] / str(seed),
                                      max_objective_evaluations=config["max_objective_evaluations"],
                                      valve_unit_costs=[unit_cost(c["diameter_mm"]) for c in catalog["candidates"]],
                                      catalog_hash=manifest["catalog_sha256"], input_hash=manifest["input_sha256"],
                                      evaluator_hash=manifest['evaluator_sha256'],physics=config['physics'],valve_cost_model=COST_MODEL)
            if method["strategy"] == "nsga2" and "placements" in method:
                context.initial_layouts = list(STRATEGIES["external"](context, method))
            placements = list(STRATEGIES[method["strategy"]](context, method))
            if sorted(k for k, _ in placements) != manifest["resolved_budgets"]:
                raise ValueError("Method did not return exactly one layout per requested budget")
            search_id = f"{method['id']}:{seed}"
            elapsed = time.perf_counter()-start
            searches[search_id] = dict(method=method["id"], strategy=method["strategy"], seed=seed,
                                       objective=method.get("objective", "gamma"),
                                       objectives=["gamma", method.get("investment_objective", "n_valves")] if method["strategy"]=="nsga2" else [method.get("objective", "gamma")],
                                       workflow_proposals=proposals, generation_wall_s=elapsed,
                                       historical_evaluations=getattr(context,'historical_evaluations',0),
                                       optimizer_cost_known=method["strategy"]!="external",
                                       optimizer_wall_s=None if method["strategy"]=="external" else getattr(context,"original_optimizer_wall_s",elapsed),
                                       replayed_completed_search=getattr(context,"search_replayed",False),
                                       **{k:evaluator.counts[k]-before[k] for k in before})
            for k, positions in placements:
                record(method["id"], "comparison", seed, canonical(positions, k, len(catalog["candidates"])), search_id)
            write_json(output / "searches.json", searches)
    evaluator.verify_context()
    summary = summarize(rows, output)
    plot(summary, output, config.get("title", "Isolation-valve placement workflow"), rows)
    write_json(output / "run_status.json", {"status": "complete", "rows": len(rows), "counts": evaluator.counts,
                                            "context_sha256": manifest["context_sha256"], "figure_valid":True})
    print(json.dumps({"status": "complete", "rows": len(rows), "counts": evaluator.counts,
                      "budgets": manifest["resolved_budgets"]}))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("plan", "run", "smoke"))
    parser.add_argument("--config"); parser.add_argument("--input"); parser.add_argument("--evaluator")
    parser.add_argument("--output", required=True)
    args = parser.parse_args(); output = external_output(args.output); output.mkdir(parents=True, exist_ok=True)
    with (output / "run.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if args.command == "smoke":
            if not args.input or not args.evaluator:
                parser.error("smoke requires --input and --evaluator")
            raw = dict(schema_version=1, input=args.input, evaluator=args.evaluator, budgets=["N-2", "N-1", "N"],
                       seeds=[11, 23], candidate_policy="junction_ends", max_objective_evaluations=100,
                       title="Workflow smoke test — not a method ranking",
                       methods=[{"id":"random", "strategy":"random"},
                                {"id":"criticality", "strategy":"greedy_removal", "objective":"gamma"},
                                {"id":"sigma_approx_deletion", "strategy":"greedy_removal", "objective":"sigma_gamma_approx"}])
            config = validate(raw)
            if (output / "config.json").exists() and json.loads((output / "config.json").read_text()) != config:
                raise ValueError("Existing smoke config differs; choose another output directory")
            write_json(output / "config.json", config)
        else:
            if not args.config: parser.error("plan/run requires --config")
            with open(args.config, encoding="utf-8") as source:config = validate(json.load(source))
        try:
            if args.command == "plan":
                _, _, manifest = prepare(config, output)
                print(json.dumps({key:manifest[key] for key in ("resolved_budgets", "n_rule_count", "objective_proposals_per_seed")}))
            else:execute(config, output)
        except Exception as error:
            write_json(output / "run_status.json", {"status":"failed", "figure_valid":False, "error":str(error)})
            raise


if __name__ == "__main__":
    main()
