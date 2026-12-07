#!/usr/bin/env python3
"""Validate and summarize a completed private cost/gamma comparison run.

No topology or placement is exported in the aggregate tables. Exact placement
archives remain in the private run directory. Analysis does not solve hydraulics.
"""
import argparse
import csv
from contextlib import closing
from collections import deque
import hashlib
import json
import math
from pathlib import Path
import sqlite3

from valve_cost import unit_cost
from workflow import external_output, json_hash, write_json
from cache_store import EvaluationStore


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as source:
        return list(csv.DictReader(source))


def readonly(path):
    return sqlite3.connect(path.resolve().as_uri()+"?mode=ro", uri=True)


def read_generation_progress(path,limit=5000):
    """Stream diagnostics, retain bounded plot samples and the exact 50-gen tail."""
    samples=[]; tail=deque(maxlen=51); count=0; peak=0; previous=-math.inf; last=None
    keys=('generation','evaluations','rss_bytes','population_size','normalized_hypervolume')
    with path.open() as source:
        for line in source:
            row=json.loads(line)
            if row['history_snapshots']!=0: raise ValueError('Unexpected retained optimizer generation history')
            volume=row['normalized_hypervolume']
            if volume<previous-1e-12: raise ValueError('Archive hypervolume decreased')
            previous=volume; count+=1; peak=max(peak,row['rss_bytes'] or 0)
            tail.append(volume)
            last={key:row[key] for key in keys}
            samples.append(last)
            if len(samples)>2*limit: samples=samples[::2]
    if last is None: raise ValueError('No completed NSGA-II generation')
    if samples[-1]['generation']!=last['generation']: samples.append(last)
    return samples,dict(generations=count,tail=list(tail),peak_rss=peak)


def validate_greedy(run, manifest, rows):
    with EvaluationStore(run,readonly=True) as cache:
        return _validate_greedy(run,manifest,rows,cache)


def _validate_greedy(run,manifest,rows,cache):
    validated = 0
    by_seed = {}
    for row in rows:
        if row["method"] == "criticality":
            by_seed.setdefault(int(row["seed"]), {})[int(row["n_valves"])] = row
    for seed, members in by_seed.items():
        if sorted(members) != list(range(manifest["n_rule_count"]+1)):
            raise ValueError("Full greedy analysis requires every count from zero to N")
        for k in range(manifest["n_rule_count"], 0, -1):
            def placement(count):
                return json.loads((run/"placements"/f"criticality_{seed}_{count}.json").read_text())["positions"]
            current, chosen = placement(k), placement(k-1)
            if len(set(current)-set(chosen)) != 1 or not set(chosen) < set(current):
                raise ValueError("Greedy step did not remove exactly one installed valve")
            best = math.inf
            for removed in current:
                trial = [p for p in current if p != removed]
                key = json_hash({"context":manifest["context_sha256"], "layout":trial})
                data = cache.get(key)
                if data is None: raise ValueError('Missing greedy trial in evaluation store')
                if data.get("status") == "ok":
                    best = min(best, data["gamma"])
            if not math.isclose(float(members[k-1]["gamma"]), best, rel_tol=1e-12, abs_tol=1e-14):
                raise ValueError("Greedy choice is not the least-vulnerability next layout")
            validated += 1
    return validated


def analyze(run):
    status = json.loads((run/"run_status.json").read_text())
    if status["status"] != "complete" or not status["figure_valid"]:
        raise ValueError("Only completed, valid runs can be analyzed")
    manifest = json.loads((run/"manifest.json").read_text())
    catalog = json.loads((run/"catalog.json").read_text())
    rows = read_csv(run/"results.csv")
    summary = read_csv(run/"summary.csv")
    searches=json.loads((run/"searches.json").read_text())
    progress, optimizer_status, archive_counts, final_volumes = {}, {}, {}, {}
    progress_details={}
    full_cost = math.fsum(sorted((unit_cost(c["diameter_mm"]) for c in catalog["candidates"]),reverse=True)[:max(manifest["resolved_budgets"])])
    pool = sqlite3.connect(run/"analysis_pool.sqlite3")
    pool.execute("PRAGMA cache_size=-2048")
    pool.executescript("""DROP TABLE IF EXISTS fronts;
        CREATE TABLE fronts(seed INTEGER, k INTEGER, gamma REAL, cost REAL,
                            PRIMARY KEY(seed,k,gamma,cost));
        CREATE INDEX front_order ON fronts(cost,gamma);
    """)
    try:
        for path in sorted((run/"searches"/"nsga2").glob("*/archive.sqlite3")):
            seed = int(path.parent.name)
            optimizer_status[seed] = json.loads(path.with_name("optimizer_status.json").read_text())
            search=searches[f"nsga2:{seed}"]
            if not search.get("replayed_completed_search",False):
                optimizer_status[seed]["evaluations"]=search["workflow_proposals"]+search.get('historical_evaluations',0)
            if optimizer_status[seed]["investment_objective"] != "valve_cost_eur":
                raise ValueError("This report requires genuine cost/gamma optimization")
            with closing(readonly(path)) as db:
                archive_counts[seed] = db.execute("SELECT COUNT(*) FROM layouts").fetchone()[0]
                # Reconstruct the exact front independently of the optimizer's
                # best-per-K table, then compare every exported front record.
                with path.with_name("pareto_front.jsonl").open() as source:
                    best_gamma = math.inf
                    volume, previous_gamma = 0., 1.05
                    for k,gamma,cost in db.execute("SELECT k,gamma,valve_cost_eur FROM layouts ORDER BY valve_cost_eur,gamma,positions"):
                        if gamma < best_gamma:
                            line = source.readline()
                            if not line:
                                raise ValueError("Exported cost front is truncated")
                            row = json.loads(line)
                            if (k,gamma,cost) != (row["n_valves"],row["gamma"],row["valve_cost_eur"]):
                                raise ValueError("Exported cost front disagrees with all archived evaluations")
                            pool.execute("INSERT OR IGNORE INTO fronts VALUES (?,?,?,?)", (seed,k,gamma,cost))
                            volume += (1.05-cost/full_cost)*(previous_gamma-gamma)
                            previous_gamma=gamma
                            best_gamma = gamma
                    if source.readline():
                        raise ValueError("Exported front contains dominated or duplicate records")
                    final_volumes[seed]=volume
                for row in rows:
                    if row["method"] == "nsga2" and int(row["seed"]) == seed:
                        k = int(row["n_valves"])
                        minimum = db.execute("SELECT MIN(gamma) FROM layouts WHERE k=?", (k,)).fetchone()[0]
                        if float(row["gamma"]) != minimum:
                            raise ValueError("Count summary is not the archive's best gamma for that K")
            progress[seed],progress_details[seed]=read_generation_progress(path.with_name('progress.jsonl'))
        pool.commit()
        if not progress:
            raise ValueError("No native NSGA-II cost optimization archive found")
        best_gamma, front_count, pooled_hv, previous_gamma = math.inf, 0, 0., 1.05
        with (run/"pooled_cost_front.csv").open("w", newline="") as target:
            writer = csv.DictWriter(target, fieldnames=["seed","n_valves","gamma","valve_cost_eur"])
            writer.writeheader()
            for seed,k,gamma,cost in pool.execute("SELECT seed,k,gamma,cost FROM fronts ORDER BY cost,gamma,k,seed"):
                if gamma < best_gamma:
                    writer.writerow(dict(seed=seed,n_valves=k,gamma=gamma,valve_cost_eur=cost))
                    pooled_hv += (1.05-cost/full_cost)*(previous_gamma-gamma)
                    previous_gamma = gamma; best_gamma = gamma; front_count += 1
        benchmarks = []
        greedy_points=[dict(seed=int(r["seed"]),n_valves=int(r["n_valves"]),
                            gamma=float(r["gamma"]),valve_cost_eur=float(r["valve_cost_eur"]))
                       for r in rows if r["method"]=="criticality"]
        for reference in (r for r in rows if r["kind"] == "reference"):
            cost, gamma = float(reference["valve_cost_eur"]), float(reference["gamma"])
            best_at_budget = pool.execute("SELECT seed,k,gamma,cost FROM fronts WHERE cost<=? ORDER BY gamma,cost LIMIT 1", (cost,)).fetchone()
            cheapest_at_gamma = pool.execute("SELECT seed,k,gamma,cost FROM fronts WHERE gamma<=? ORDER BY cost,gamma LIMIT 1", (gamma+1e-12,)).fetchone()
            def point(values):
                return None if values is None else dict(seed=values[0],n_valves=values[1],gamma=values[2],valve_cost_eur=values[3])
            benchmarks.append(dict(reference=reference["method"], seed=int(reference["seed"]),
                                   reference_gamma=gamma, reference_cost_eur=cost,
                                   best_nsga2_within_cost=point(best_at_budget),
                                   cheapest_nsga2_no_worse_gamma=point(cheapest_at_gamma),
                                   best_greedy_within_cost=min((r for r in greedy_points if r["valve_cost_eur"]<=cost),
                                                              key=lambda r:(r["gamma"],r["valve_cost_eur"]),default=None),
                                   cheapest_greedy_no_worse_gamma=min((r for r in greedy_points if r["gamma"]<=gamma+1e-12),
                                                                      key=lambda r:(r["valve_cost_eur"],r["gamma"]),default=None)))
        dominated_greedy = 0
        for r in greedy_points:
            better=pool.execute("SELECT gamma,cost FROM fronts WHERE cost<=? ORDER BY gamma,cost LIMIT 1",
                                (r["valve_cost_eur"],)).fetchone()
            if better and better[0]<=r["gamma"]+1e-12 and (better[0]<r["gamma"]-1e-12 or better[1]<r["valve_cost_eur"]-1e-8):
                dominated_greedy += 1
    finally:
        pool.close()
    greedy_steps = validate_greedy(run, manifest, rows)
    convergence = {}
    for seed, entries in progress.items():
        volumes = progress_details[seed]['tail']
        convergence[seed] = dict(generations=progress_details[seed]['generations'], archive_layouts=archive_counts[seed],
                                final_hypervolume=final_volumes[seed],
                                last_completed_generation_hypervolume=volumes[-1],
                                pooled_hypervolume_gap=pooled_hv-final_volumes[seed],
                                last_50_generation_relative_gain=(final_volumes[seed]-volumes[0])/max(final_volumes[seed],1e-15),
                                peak_generation_rss_bytes=progress_details[seed]['peak_rss'],
                                optimizer_status=optimizer_status[seed])
    comparisons = []
    for k in manifest["resolved_budgets"]:
        record = {"n_valves":k}
        for method in ("nsga2","criticality"):
            member = next(r for r in summary if r["method"] == method and int(r["n_valves"]) == k)
            for key in ("gamma_mean","gamma_min","gamma_max","valve_cost_eur_mean"):
                record[method+"_"+key] = float(member[key])
        comparisons.append(record)
    with (run/"comparison_by_count.csv").open("w", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=list(comparisons[0])); writer.writeheader(); writer.writerows(comparisons)
    report = dict(analysis_source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                  source_revision=manifest["git_revision"], context_sha256=manifest["context_sha256"],
                  candidate_policy=manifest["config"]["candidate_policy"],
                  hydraulic_nodes=catalog["node_count"], physical_pipes=catalog["pipe_count"],
                  candidate_positions=len(catalog["candidates"]), original_valves=catalog["original_iso_count"],
                  n_rule_count=manifest["n_rule_count"], seeds=manifest["config"]["seeds"],
                  physics=manifest["config"]["physics"], cost_model=manifest["valve_cost_model"],
                  counts=status["counts"], pooled_front_points=front_count, pooled_normalized_hypervolume=pooled_hv,
                  hypervolume_investment_scale=full_cost,
                  greedy_validated_steps=greedy_steps, convergence=convergence, reference_benchmarks=benchmarks,
                  greedy_selected_points=len(greedy_points), greedy_points_dominated_by_nsga2=dominated_greedy,
                  reference_summary=[r for r in summary if r["kind"] == "reference"],
                  max_cost_extrapolated_valves=max(int(r["cost_extrapolated_valves"]) for r in rows),
                  limitations=["Heuristic front; no proof of global optimality",
                               "Candidate universe is declared; original design may use other positions",
                               "Equipment prices only; installation and maintenance excluded",
                               "Shared-cache elapsed times are operational, not cold-cache rankings"])
    write_json(run/"analysis_summary.json", report)
    plot_convergence(run, progress, pooled_hv, final_volumes, optimizer_status)
    return report


def plot_convergence(run, progress, pooled_hv, final_volumes, optimizer_status):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1,2,figsize=(11,4.5))
    for seed, entries in progress.items():
        x = [r["generation"] for r in entries]
        y = [r["normalized_hypervolume"] for r in entries]
        if optimizer_status[seed]["evaluations"] > entries[-1]["evaluations"]:
            fraction=(optimizer_status[seed]["evaluations"]-entries[-1]["evaluations"])/entries[-1]["population_size"]
            x.append(x[-1]+min(1.,fraction)); y.append(final_volumes[seed])
        axes[0].plot(x,y,linewidth=1,label=str(seed))
        axes[1].plot(x,[max(0.,pooled_hv-v) for v in y],linewidth=1)
    axes[0].set(xlabel="Generation (final partial batch included)",ylabel="Normalized archive hypervolume",title="NSGA-II cost–vulnerability convergence")
    axes[1].set(xlabel="Generation (final partial batch included)",ylabel="Hypervolume gap to pooled evaluated front",title="Remaining observed gap (not global error)")
    axes[0].legend(title="Seed",fontsize=7,ncol=2)
    for axis in axes:
        axis.set_xlim(left=0); axis.set_ylim(bottom=0); axis.grid(alpha=.25)
    fig.tight_layout()
    for extension in ("png","svg"):
        fig.savefig(run/("nsga2_convergence."+extension),dpi=300)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", required=True)
    args = parser.parse_args()
    run = external_output(args.run)
    write_json(run/"analysis_status.json", {"status":"running", "report_valid":False})
    try:
        report = analyze(run)
        write_json(run/"analysis_status.json", {"status":"complete", "report_valid":True})
    except Exception as error:
        write_json(run/"analysis_status.json", {"status":"failed", "report_valid":False, "error":str(error)})
        raise
    print(json.dumps({key:report[key] for key in ("candidate_positions","n_rule_count","pooled_front_points","greedy_validated_steps","counts")}))
