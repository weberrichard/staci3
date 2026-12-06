"""Placement generators. Every generator returns exact-cardinality canonical IDs.

Generators never draw the final figure or choose the final evaluation fidelity.
Legacy optimizer exports can still enter via External.
"""
import json
import math
from collections import defaultdict
from pathlib import Path
from nsga2 import nsga2_placements

OBJECTIVES = {"gamma": "full", "sigma_gamma": "full",
              "gamma_approx": "approx", "sigma_gamma_approx": "approx"}


def canonical(positions, count, candidate_count):
    if not isinstance(positions, list) or any(type(x) is not int for x in positions):
        raise ValueError("positions must be a list of integer candidate IDs")
    if len(positions) != count or len(set(positions)) != count:
        raise ValueError("Requested and unique actual valve counts differ")
    if any(x < 0 or x >= candidate_count for x in positions):
        raise ValueError("Unknown candidate ID")
    return sorted(positions)


def n_rule(catalog):
    return [c["id"] for c in catalog["candidates"] if c["junction"]]


def n_minus_one(catalog, rng):
    groups = defaultdict(list)
    for candidate in catalog["candidates"]:
        if candidate["junction"]:
            groups[candidate["node"]].append(candidate["id"])
    return _omit(groups, rng)


def _omit(groups, rng):
    selected = []
    for node in sorted(groups):
        omit = rng.choice(groups[node])
        selected.extend(i for i in groups[node] if i != omit)
    return sorted(selected)


def random_placements(context, options):
    for k in context.budgets:
        yield k, sorted(context.rng.sample(range(len(context.catalog["candidates"])), k))


def greedy_removal(context, options):
    """Legacy criticality: remove the valve giving the smallest next objective."""
    objective = options.get("objective", "gamma")
    if objective not in OBJECTIVES:
        raise ValueError(f"Unknown objective: {objective}")
    current = n_rule(context.catalog)
    if max(context.budgets) > len(current):
        raise ValueError("Greedy-removal budgets cannot exceed its N-rule initial layout")
    current_score = context.fitness(current, objective)
    progress = None
    if hasattr(context, "search_directory"):
        progress = Path(context.search_directory)/"greedy_progress.jsonl"
        progress.parent.mkdir(parents=True, exist_ok=True)
        progress.write_text("", encoding="utf-8")
    def checkpoint(removed=None):
        if progress is not None:
            with progress.open("a", encoding="utf-8") as target:
                target.write(json.dumps({"n_valves":len(current), "positions":current,
                                         "objective":objective, "score":current_score,
                                         "removed":removed}, allow_nan=False)+"\n")
    checkpoint()
    if len(current) in context.budgets:
        yield len(current), current.copy()
    while len(current) > min(context.budgets):
        layouts = [[i for i in current if i != removed] for removed in current]
        scores = (context.fitness_many(layouts, objective) if hasattr(context, "fitness_many")
                  else [context.fitness(layout, objective) for layout in layouts])
        trials = list(zip(scores, current))
        best = min(score for score, _ in trials)
        if not math.isfinite(best):
            raise RuntimeError("All candidate removals failed; inspect evaluation logs")
        tied = [removed for score, removed in trials
                if math.isclose(score, best, rel_tol=1e-12, abs_tol=1e-14)]
        removed = context.rng.choice(sorted(tied))
        current_score = next(score for score, candidate in trials if candidate == removed)
        current = [i for i in current if i != removed]
        checkpoint(removed)
        if len(current) in context.budgets:
            yield len(current), current.copy()


def external_placements(context, options):
    with open(options["placements"], encoding="utf-8") as source:
        data = json.load(source)
    if data.get("schema_version") != 1 or data.get("catalog_sha256") != context.catalog_hash:
        raise ValueError("External placement catalog hash/version mismatch")
    if data.get("input_sha256") != context.input_hash:
        raise ValueError("External placement input hash mismatch")
    found = {}
    for row in data["placements"]:
        if type(row.get("seed")) is not int or type(row.get("n_valves")) is not int:
            raise ValueError("External seed and n_valves must be integers")
        if row.get("seed") != context.seed:
            continue
        k = row["n_valves"]
        if k not in context.budgets:
            continue
        if k in found:
            raise ValueError("Duplicate external seed/budget record")
        found[k] = canonical(row["positions"], k, len(context.catalog["candidates"]))
    if set(found) != set(context.budgets):
        raise ValueError("External method must provide every requested seed/budget")
    yield from sorted(found.items())


STRATEGIES = {"random": random_placements, "greedy_removal": greedy_removal,
              "external": external_placements, "nsga2": nsga2_placements}
