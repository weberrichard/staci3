"""Bounded binary NSGA-II with typed hydraulic or graph-only caller objectives.

Only the current population/offspring live in RAM. The complete finite archive
and best-per-count records live in SQLite, never in pymoo's generation history.
"""
import json
import math
import os
from pathlib import Path
import sqlite3
import time
import gzip
from collections import deque
from contextlib import closing


DEFAULTS = {"population_size": 24, "generations": 10,
            "crossover_probability": 0.9, "mutation_probability": None,
            "investment_objective": "n_valves", "max_time_s": None,
            "relocation_probability": 0.0, "convergence": None, "resume_from": None}

CONVERGENCE_DEFAULTS = {"window_generations": 50, "min_generations": 200,
                        "change_atol": 1e-5, "change_rtol": 1e-3,
                        "monotonic_atol": 1e-5, "monotonic_rtol": 5e-3}


def settings(options, budgets=None, candidate_count=None, cap=None, score_objective='gamma'):
    values = {key: options.get(key, default) for key, default in DEFAULTS.items()}
    for key in ("population_size", "generations"):
        if type(values[key]) is not int or values[key] < (4 if key == "population_size" else 1):
            raise ValueError(f"NSGA-II {key} must be an integer >= {4 if key == 'population_size' else 1}")
    for key in ("crossover_probability", "mutation_probability", "relocation_probability"):
        value = values[key]
        if value is None and key == "mutation_probability":
            continue
        if type(value) not in (int, float) or not math.isfinite(value) or not 0 <= value <= 1:
            raise ValueError(f"NSGA-II {key} must be between zero and one")
    if score_objective not in ('gamma','graph_length_score','graph_demand_score') or options.get('objective','gamma')!=score_objective:
        raise ValueError('NSGA-II score objective must match its evaluator contract')
    if values["investment_objective"] not in ("n_valves", "valve_cost_eur"):
        raise ValueError("NSGA-II investment_objective must be n_valves or valve_cost_eur")
    if values["max_time_s"] is not None and (type(values["max_time_s"]) not in (int, float)
            or not math.isfinite(values["max_time_s"]) or values["max_time_s"] <= 0):
        raise ValueError("NSGA-II max_time_s must be finite and positive")
    convergence=values["convergence"]
    if values['resume_from'] is not None and not isinstance(values['resume_from'],str):
        raise ValueError('resume_from must be a search-root path')
    if convergence is not None:
        if not isinstance(convergence,dict) or set(convergence)-set(CONVERGENCE_DEFAULTS):
            raise ValueError("Unknown convergence settings")
        convergence={**CONVERGENCE_DEFAULTS,**convergence}
        for key in ("window_generations","min_generations"):
            if type(convergence[key]) is not int or convergence[key]<1:
                raise ValueError(f"convergence {key} must be a positive integer")
        if convergence["window_generations"]>1000:
            raise ValueError("Convergence history is bounded to 1000 generations")
        for key in ("change_atol","change_rtol","monotonic_atol","monotonic_rtol"):
            value=convergence[key]
            if type(value) not in (int,float) or not math.isfinite(value) or value<0:
                raise ValueError(f"convergence {key} must be finite and nonnegative")
        if budgets is not None and budgets!=list(range(min(budgets),max(budgets)+1)):
            raise ValueError("Count convergence requires every integer count in the configured range")
        values["convergence"]=convergence
    population = values["population_size"]
    if population > 1000:
        raise ValueError("NSGA-II population_size exceeds the bounded-memory limit of 1000")
    if budgets is not None:
        if len(budgets) < 2:
            raise ValueError("NSGA-II needs at least two distinct valve counts")
        if population < len(budgets):
            raise ValueError("NSGA-II population_size must cover every requested valve count")
    if candidate_count is not None:
        if not candidate_count or population * candidate_count > 2_000_000:
            raise ValueError("NSGA-II population x candidate count exceeds the bounded-memory limit")
    upper = population * values["generations"]
    if cap is not None and upper > cap:
        raise ValueError(f"NSGA-II needs at most {upper} proposals per seed; increase the explicit cap or reduce the search")
    return values


class CountConvergence:
    """Bounded history of actual archive minima; never smooths the count curve."""
    def __init__(self,budgets,options,score_name='gamma'):
        self.budgets=list(budgets)
        self.options=options
        self.score_name=score_name
        self.history=deque(maxlen=options["window_generations"]+1)

    def update(self,generation,scores):
        values=[scores.get(k) for k in self.budgets]
        covered=all(v is not None and math.isfinite(v) for v in values)
        if not covered:
            self.history.clear()
            return dict(complete_count_coverage=False,stable=False,monotonic=False,converged=False)
        self.history.append(tuple(values))
        options=self.options
        jumps=[max(0.,b-a) for a,b in zip(values,values[1:])]
        bad=[self.budgets[i+1] for i,(a,b) in enumerate(zip(values,values[1:]))
             if b-a>options["monotonic_atol"]+options["monotonic_rtol"]*max(abs(a),abs(b))]
        full=len(self.history)==self.history.maxlen
        ratios=[]; changes=[]
        if full:
            for old,new in zip(self.history[0],values):
                delta=abs(old-new)
                tolerance=options["change_atol"]+options["change_rtol"]*max(abs(old),abs(new))
                changes.append(delta)
                ratios.append(delta/tolerance if tolerance else (0. if delta==0 else None))
        stable=full and all(r is not None and r<=1. for r in ratios)
        return dict(complete_count_coverage=True,stable=stable,monotonic=not bad,
                    converged=stable and not bad and generation>=options["min_generations"],
                    history_generations=len(self.history),window_generations=options["window_generations"],
                    **{f'max_count_{self.score_name}_change':max(changes,default=None)},
                    max_change_tolerance_ratio=(max(ratios) if ratios and None not in ratios else None),
                    max_upward_gamma_step=max(jumps,default=0.),nonmonotonic_counts=bad)


class Archive:
    """Streaming, disk-backed archive with a small SQLite page cache.

    Fresh searches reset it; explicit resume preserves the evaluated archive and
    structured population checkpoint. No optimizer/solver pickle is loaded.
"""
    def __init__(self, path, resume=False, score_name='gamma'):
        if score_name not in ('gamma','graph_length_score','graph_demand_score'):raise ValueError('Unknown archive score')
        self.score_name=score_name
        self.db = sqlite3.connect(path)
        self.db.execute("PRAGMA cache_size=-2048")
        self.db.execute("PRAGMA temp_store=FILE")
        if not resume: self.db.executescript("""
            DROP TABLE IF EXISTS layouts;
            DROP TABLE IF EXISTS best;
            DROP TABLE IF EXISTS checkpoint;
            DROP TABLE IF EXISTS objective_metadata;
            DROP TABLE IF EXISTS graph_cost_front;
        """)
        self.db.executescript("""
            CREATE TABLE IF NOT EXISTS layouts (positions TEXT PRIMARY KEY, k INTEGER, gamma REAL, valve_cost_eur REAL);
            CREATE TABLE IF NOT EXISTS best (k INTEGER PRIMARY KEY, gamma REAL, positions TEXT, valve_cost_eur REAL);
            CREATE INDEX IF NOT EXISTS cost_gamma ON layouts(valve_cost_eur, gamma, positions);
            CREATE TABLE IF NOT EXISTS checkpoint(id INTEGER PRIMARY KEY,payload BLOB);
        """)
        self.db.commit()
        self.db.execute('CREATE TABLE IF NOT EXISTS objective_metadata(name TEXT PRIMARY KEY,value TEXT)')
        previous=self.db.execute("SELECT value FROM objective_metadata WHERE name='score_objective'").fetchone()
        if (previous and previous[0]!=score_name) or (resume and previous is None and score_name!='gamma'):
            self.db.close();raise ValueError('Archive score objective mismatch')
        self.db.execute("INSERT OR REPLACE INTO objective_metadata VALUES('score_objective',?)",(score_name,));self.db.commit()
        if score_name in ('graph_length_score','graph_demand_score'):
            exists=self.db.execute("SELECT 1 FROM sqlite_master WHERE type='table' AND name='graph_cost_front'").fetchone()
            self.db.execute('CREATE TABLE IF NOT EXISTS graph_cost_front(positions TEXT PRIMARY KEY,k INTEGER,score REAL,cost REAL UNIQUE)')
            if not exists:
                for positions,k,score,cost in self.db.execute('SELECT positions,k,gamma,valve_cost_eur FROM layouts ORDER BY valve_cost_eur,gamma,positions'):
                    self._graph_front_add(positions,k,score,cost)
            self.db.commit()

    def _graph_front_add(self,positions,k,score,cost):
        previous=self.db.execute('SELECT score,cost,positions FROM graph_cost_front WHERE cost<=? ORDER BY cost DESC LIMIT 1',(cost,)).fetchone()
        if previous and previous[0]<=score:
            if previous[0]==score and previous[1]==cost and positions<previous[2]:
                self.db.execute('UPDATE graph_cost_front SET positions=?,k=? WHERE cost=?',(positions,k,cost))
            return
        self.db.execute('DELETE FROM graph_cost_front WHERE cost>=? AND score>=?',(cost,score))
        self.db.execute('INSERT INTO graph_cost_front VALUES(?,?,?,?)',(positions,k,score,cost))

    def add(self, positions, gamma, cost=0.):
        if not math.isfinite(gamma):
            return
        encoded = json.dumps(positions, separators=(",", ":"))
        k = len(positions)
        self.db.execute("INSERT OR IGNORE INTO layouts VALUES (?, ?, ?, ?)", (encoded, k, gamma, cost))
        self.db.execute("""INSERT INTO best VALUES (?, ?, ?, ?) ON CONFLICT(k) DO UPDATE
            SET gamma=excluded.gamma, positions=excluded.positions, valve_cost_eur=excluded.valve_cost_eur
            WHERE excluded.gamma < best.gamma
               OR (excluded.gamma = best.gamma AND excluded.positions < best.positions)""", (k, gamma, encoded, cost))
        if self.score_name in ('graph_length_score','graph_demand_score'):self._graph_front_add(encoded,k,gamma,cost)

    def finish_generation(self):
        self.db.commit()

    def selected(self, budgets):
        for k in budgets:
            row = self.db.execute("SELECT positions FROM best WHERE k=?", (k,)).fetchone()
            if row is None:
                description='full hydraulic' if self.score_name=='gamma' else self.score_name
                raise RuntimeError(f"NSGA-II has no successful {description} evaluation for K={k}")
            yield k, json.loads(row[0])

    def front(self, objective="n_valves"):
        if objective=='valve_cost_eur' and self.score_name in ('graph_length_score','graph_demand_score'):
            for k,score,positions,cost in self.db.execute('SELECT k,score,positions,cost FROM graph_cost_front ORDER BY cost'):
                yield dict(n_valves=k,valve_cost_eur=cost,positions=json.loads(positions),**{self.score_name:score})
            return
        if objective == "valve_cost_eur":
            query = "SELECT k,gamma,positions,valve_cost_eur FROM layouts ORDER BY valve_cost_eur,gamma,positions"
        elif objective == "n_valves":
            query = "SELECT k,gamma,positions,valve_cost_eur FROM best ORDER BY k"
        else:
            raise ValueError("Unknown Pareto investment objective")
        best_gamma = math.inf
        for k, gamma, positions, cost in self.db.execute(query):
            if gamma < best_gamma:
                yield {"n_valves": k, self.score_name: gamma, "valve_cost_eur": cost,
                       "positions": json.loads(positions)}
                best_gamma = gamma

    def hypervolume(self, objective, scale):
        # Exact two-dimensional dominated area, with normalized investment and
        # gamma in [0,1], relative to the fixed (1.05, 1.05) reference point.
        area, previous_gamma = 0., 1.05
        for row in self.front(objective):
            x = row[objective] / scale
            gamma = min(1., max(0., row[self.score_name]))
            area += max(0., 1.05-x) * (previous_gamma-gamma)
            previous_gamma = gamma
        return area

    def export_front(self, path, objective="n_valves"):
        with Path(path).open("w", encoding="utf-8") as target:
            for row in self.front(objective):
                target.write(json.dumps(row) + "\n")

    def close(self):
        self.db.close()

    def checkpoint(self,state):
        payload=gzip.compress(json.dumps(state,allow_nan=False).encode())
        self.db.execute('INSERT OR REPLACE INTO checkpoint VALUES(1,?)',(payload,))

    def saved_state(self):
        row=self.db.execute('SELECT payload FROM checkpoint WHERE id=1').fetchone()
        return json.loads(gzip.decompress(row[0])) if row else None


def nsga2_placements(context, options):
    # Lazy imports leave older methods usable without the optional optimizer.
    import numpy as np
    from pymoo.algorithms.moo.nsga2 import NSGA2
    from pymoo.core.callback import Callback
    from pymoo.core.duplicate import DuplicateElimination
    from pymoo.core.problem import Problem
    from pymoo.core.repair import Repair
    from pymoo.core.sampling import Sampling
    from pymoo.operators.crossover.pntx import TwoPointCrossover
    from pymoo.operators.mutation.bitflip import BitflipMutation
    from pymoo.optimize import minimize
    from pymoo.core.population import Population

    budgets = context.budgets
    size = len(context.catalog["candidates"])
    score_objective=getattr(context,'score_objective','gamma')
    values = settings(options, budgets, size, context.max_objective_evaluations,score_objective)
    # Optional evaluated warm archive and diverse population supplied by a caller
    # that has checked the physical provenance. Never interpret graph scores as gamma.
    initial_population=getattr(context,'initial_population',[])
    initial_evaluations=getattr(context,'initial_evaluations',[])
    if not isinstance(initial_population,list) or len(initial_population)>values['population_size']:
        raise ValueError('Bounded initial population required')
    if not isinstance(initial_evaluations,list) or len(initial_evaluations)>10000:
        raise ValueError('Bounded evaluated warm archive required')
    if sum(len(r.get('positions',[])) for r in initial_evaluations)>2000000:
        raise ValueError('Warm archive exceeds bounded candidate storage')
    def checked_positions(p):
        if (not isinstance(p,list) or p!=sorted(set(p)) or len(p) not in budgets
                or any(type(i) is not int or not 0<=i<size for i in p)):
            raise ValueError('Invalid warm-start chromosome')
    for p in initial_population:checked_positions(p)
    if len({tuple(p) for p in initial_population})!=len(initial_population):
        raise ValueError('Duplicate initial population chromosome')
    for row in initial_evaluations:
        if row.get('score_objective')!=score_objective:raise ValueError('Warm archive objective mismatch')
        checked_positions(row['positions']);g=row['score'];c=row['valve_cost_eur']
        if (type(g) not in (int,float) or not math.isfinite(g) or not 0<=g<=1
                or type(c) not in (int,float) or not math.isfinite(c)
                or not math.isclose(c,math.fsum(context.valve_unit_costs[i] for i in row['positions']),rel_tol=1e-12,abs_tol=1e-5)):
            raise ValueError('Invalid warm archive score/cost')
    investment = values["investment_objective"]
    scale = (math.fsum(sorted(context.valve_unit_costs, reverse=True)[:max(budgets)])
             if investment == "valve_cost_eur" else max(budgets))
    directory = Path(context.search_directory)
    directory.mkdir(parents=True, exist_ok=True)
    status_path=directory/"optimizer_status.json"
    if getattr(context,"reuse_completed_search",False) and status_path.exists():
        status=json.loads(status_path.read_text())
        if status["investment_objective"] != investment or status.get('score_objective','gamma')!=score_objective:
            raise ValueError("Completed optimizer objective changed")
        db=sqlite3.connect((directory/"archive.sqlite3").resolve().as_uri()+"?mode=ro",uri=True)
        try:
            selected=[]
            for k in budgets:
                row=db.execute("SELECT gamma,positions FROM best WHERE k=?",(k,)).fetchone()
                if row is None or not math.isfinite(row[0]):
                    raise ValueError("Completed optimizer archive is incomplete")
                positions=json.loads(row[1])
                if (len(positions)!=k or positions!=sorted(set(positions))
                        or any(type(i) is not int or not 0<=i<size for i in positions)):
                    raise ValueError("Completed optimizer archive has invalid candidate IDs")
                selected.append((k,positions))
        finally:
            db.close()
        context.search_replayed=True
        context.original_optimizer_wall_s=status["wall_s"]
        yield from selected
        return
    source=Path(values['resume_from'])/str(context.seed) if values['resume_from'] else None
    if source and (source/'archive.sqlite3').exists():
        manifest_path=source.parents[2]/'manifest.json'
        old=json.loads(manifest_path.read_text())
        if (old['input_sha256']!=getattr(context,'input_hash',None)
            or old['catalog_sha256']!=getattr(context,'catalog_hash',None)
            or old['evaluator_sha256']!=getattr(context,'evaluator_hash',None)
            or old['valve_cost_model']!=getattr(context,'valve_cost_model',None)
            or old['config']['physics']!=getattr(context,'physics',None)):
            raise ValueError('Resume physics/input/catalog contract mismatch')
    if source and (source/'archive.sqlite3').exists() and not (directory/'archive.sqlite3').exists():
        with closing(sqlite3.connect((source/'archive.sqlite3').resolve().as_uri()+'?mode=ro',uri=True)) as original:
            target=sqlite3.connect(directory/'archive.sqlite3')
            try: original.backup(target)
            finally: target.close()
    resuming=source is not None and (directory/'archive.sqlite3').exists()
    archive = Archive(directory / "archive.sqlite3",resume=resuming,score_name=score_objective)
    if not resuming:
        for row in initial_evaluations:archive.add(row['positions'],row['score'],row['valve_cost_eur'])
        archive.finish_generation()
    if resuming and archive.db.execute('SELECT COUNT(*) FROM best').fetchone()[0]<len(budgets):
        resuming=False  # retain partial scores, but initialize missing counts safely
    fallback_rng = np.random.default_rng(context.seed)
    warm = dict(getattr(context, "initial_layouts", []))
    started = time.monotonic()
    reason = "generation_limit"
    fitness_calls = 0
    historical_evaluations=0; historical_wall_s=0.; resume_kind=None
    resumed_from_generation=0

    monitor=CountConvergence(budgets,values["convergence"],score_objective) if values["convergence"] is not None else None
    last_diagnostics=None
    completed_generations=0

    def scalar(value):
        if value is None: return None
        value=value.item() if hasattr(value,'item') else value
        if isinstance(value,float) and math.isnan(value): raise ValueError('NaN in optimizer checkpoint')
        if isinstance(value,float) and not math.isfinite(value): return 'inf' if value>0 else '-inf'
        return value

    def unscalar(value):
        return math.inf if value=='inf' else -math.inf if value=='-inf' else value

    def save_state(algorithm,elapsed):
        pop=algorithm.pop
        archive.checkpoint(dict(schema_version=1,size=size,budgets=budgets,seed=context.seed,
            generation=algorithm.n_gen,evaluations=fitness_calls,elapsed_s=elapsed,
            rng=algorithm.random_state.bit_generator.state,fallback_rng=fallback_rng.bit_generator.state,
            positions=[np.flatnonzero(ind.X).tolist() for ind in pop],
            F=pop.get('F').tolist(),G=pop.get('G').tolist(),
            rank=[scalar(ind.get('rank')) for ind in pop],crowding=[scalar(ind.get('crowding')) for ind in pop],
            convergence_history=list(monitor.history) if monitor else [],convergence_settings=values['convergence']))

    class CountSampling(Sampling):
        def _do(self, problem, n_samples, random_state=None, **kwargs):
            rng = random_state if random_state is not None else fallback_rng
            population = np.zeros((n_samples, size), dtype=bool)
            for i, row in enumerate(population):
                if initial_population:
                    if i<len(initial_population):row[initial_population[i]]=True
                    else:row[rng.choice(size,size=int(rng.choice(budgets)),replace=False)]=True
                    continue
                # Guarantee that even a one-generation smoke covers every K.
                k = budgets[i] if i < len(budgets) else int(rng.choice(budgets))
                if i < len(budgets) and k in warm:
                    row[warm[k]] = True
                else:
                    row[rng.choice(size, size=k, replace=False)] = True
            return population

    class ValveMutation(BitflipMutation):
        def _do(self, problem, X, random_state=None, **kwargs):
            rng = random_state if random_state is not None else fallback_rng
            X = super()._do(problem, X, random_state=rng, **kwargs)
            # A relocation explores same-K alternatives in a sparse chromosome;
            # relying on two independent rare bit flips would be inefficient.
            if values["relocation_probability"] > 0:
                for row in X:
                    if rng.random() < values["relocation_probability"]:
                        on, off = np.flatnonzero(row), np.flatnonzero(~row)
                        if len(on) and len(off):
                            row[rng.choice(on)] = False
                            row[rng.choice(off)] = True
            return X

    class CountRepair(Repair):
        def _do(self, problem, X, random_state=None, **kwargs):
            rng = random_state if random_state is not None else fallback_rng
            X = np.asarray(X, dtype=bool).copy()
            for row in X:
                count = int(row.sum())
                distance = min(abs(k - count) for k in budgets)
                choices = [k for k in budgets if abs(k - count) == distance]
                target = int(rng.choice(choices))
                if target < count:
                    row[rng.choice(np.flatnonzero(row), size=count-target, replace=False)] = False
                elif target > count:
                    row[rng.choice(np.flatnonzero(~row), size=target-count, replace=False)] = True
            return X

    class BinaryDuplicates(DuplicateElimination):
        # pymoo's default distance-based elimination allocates quadratic distance
        # matrices. Packed bit keys need only linear space in the current batch.
        def _do(self, pop, other, is_duplicate):
            seen = set()
            if other is not None:
                seen.update(np.packbits(ind.X).tobytes() for ind in other)
            for i, ind in enumerate(pop):
                key = np.packbits(ind.X).tobytes()
                if key in seen:
                    is_duplicate[i] = True
                seen.add(key)
            return is_duplicate

    class PlacementProblem(Problem):
        def __init__(self):
            super().__init__(n_var=size, n_obj=2, n_ieq_constr=1, xl=0, xu=1, vtype=bool)

        def _evaluate(self, X, out, **kwargs):
            nonlocal fitness_calls
            scores = np.empty((len(X), 2), dtype=float)
            failed = np.zeros((len(X), 1))
            workers = getattr(context, "evaluation_workers", 1)
            batch_size=getattr(context,'evaluation_batch_size',workers)
            for start in range(0, len(X), batch_size):
                layouts = [np.flatnonzero(row).tolist() for row in X[start:start+batch_size]]
                gammas = (context.fitness_many(layouts, score_objective) if hasattr(context, "fitness_many")
                          else [context.fitness(p, score_objective) for p in layouts])
                for offset, (positions, gamma) in enumerate(zip(layouts, gammas)):
                    i = start+offset
                    # Failed solves are infeasible, never a zero/better gamma.
                    failed[i, 0] = 0. if math.isfinite(gamma) else 1.
                    cost = math.fsum(context.valve_unit_costs[j] for j in positions)
                    scores[i] = (gamma if math.isfinite(gamma) else 2.,
                                 cost if investment == "valve_cost_eur" else len(positions))
                    archive.add(positions, gamma, cost)
                    fitness_calls += 1
            out["F"], out["G"] = scores, failed

    class Progress(Callback):
        def notify(self, algorithm):
            nonlocal reason,last_diagnostics,completed_generations
            completed_generations=algorithm.n_gen
            session_elapsed=time.monotonic()-started
            elapsed=historical_wall_s+session_elapsed
            if monitor is not None:
                scores=dict(archive.db.execute("SELECT k,gamma FROM best"))
                last_diagnostics=monitor.update(algorithm.n_gen,scores)
            timed_out=values["max_time_s"] is not None and session_elapsed>=values["max_time_s"]
            converged=last_diagnostics is not None and last_diagnostics["converged"]
            import shutil
            storage_low=(shutil.disk_usage(directory).free<1024**3 or os.statvfs(directory).f_favail<2048)
            if timed_out or converged or storage_low:
                reason="storage_limit" if storage_low else "time_limit" if timed_out else "count_convergence"
                # Callback follows pymoo's termination update. Update again now,
                # otherwise force_termination alone would allow an extra generation.
                algorithm.termination.terminate()
                algorithm.termination.update(algorithm)
            # Population/RNG/history and archive minima commit in ONE transaction.
            save_state(algorithm,elapsed)
            archive.finish_generation()
            rss = None
            if Path("/proc/self/statm").exists():
                rss = int(Path("/proc/self/statm").read_text().split()[1]) * os.sysconf("SC_PAGE_SIZE")
            with (directory / "progress.jsonl").open("a", encoding="utf-8") as target:
                target.write(json.dumps({"generation": algorithm.n_gen,
                                         "evaluations": algorithm.evaluator.n_eval,
                                         "rss_bytes": rss, "history_snapshots": len(algorithm.history),
                                         "population_size": len(algorithm.pop),
                                         "investment_objective": investment,
                                         "score_objective":score_objective,
                                         "elapsed_s":elapsed,
                                         "session_elapsed_s":session_elapsed,
                                         "count_convergence":last_diagnostics,
                                         "normalized_hypervolume": archive.hypervolume(investment, scale)}) + "\n")

    try:
        if resuming and source and (source/'progress.jsonl').exists() and not (directory/'progress.jsonl').exists():
            import shutil
            shutil.copyfile(source/'progress.jsonl',directory/'progress.jsonl')
        if not resuming: (directory / "progress.jsonl").write_text("", encoding="utf-8")
        mutation = values["mutation_probability"]
        algorithm = NSGA2(pop_size=values["population_size"], sampling=CountSampling(),
                          crossover=TwoPointCrossover(prob=values["crossover_probability"]),
                          mutation=ValveMutation(prob=1., prob_var=1./size if mutation is None else mutation),
                          repair=CountRepair(), eliminate_duplicates=BinaryDuplicates())
        # Disable snapshots and deepcopy: copying the problem would also copy its
        # live evaluator/archive. Current populations have bounded size.
        if resuming:
            saved=archive.saved_state()
            if saved is not None:
                if saved['size']!=size or saved['budgets']!=budgets or saved['seed']!=context.seed:
                    raise ValueError('Optimizer checkpoint contract differs')
                resume_kind='exact_population_and_rng'
            else:
                # Legacy versions saved the archive but no live population/RNG.
                # Reconstruct a diverse evaluated population; label this honestly.
                resume_kind='legacy_archive_recovery'
                chosen={}
                for positions,gamma,cost in archive.db.execute('SELECT positions,gamma,valve_cost_eur FROM best ORDER BY k'):
                    chosen[positions]=(gamma,cost)
                for row in archive.front(investment):
                    if len(chosen)>=values['population_size']: break
                    chosen[json.dumps(row['positions'],separators=(',',':'))]=(row[score_objective],row['valve_cost_eur'])
                for positions,gamma,cost in archive.db.execute('SELECT positions,gamma,valve_cost_eur FROM layouts ORDER BY rowid DESC LIMIT ?',(values['population_size'],)):
                    if len(chosen)>=values['population_size']: break
                    chosen.setdefault(positions,(gamma,cost))
                latest={}
                if (directory/'progress.jsonl').exists():
                    with (directory/'progress.jsonl').open() as progress:
                        for line in progress:
                            try: latest=json.loads(line)
                            except json.JSONDecodeError: pass
                saved=dict(size=size,budgets=budgets,seed=context.seed,
                    generation=latest.get('generation',0),evaluations=latest.get('evaluations',0),
                    elapsed_s=latest.get('elapsed_s',0.),positions=[json.loads(p) for p in chosen],
                    F=[[g,c if investment=='valve_cost_eur' else len(json.loads(p))] for p,(g,c) in chosen.items()],
                    G=[[0.] for _ in chosen],rng=np.random.default_rng(context.seed).bit_generator.state,
                    fallback_rng=fallback_rng.bit_generator.state,convergence_history=[])
            historical_evaluations=saved['evaluations']; fitness_calls=historical_evaluations
            historical_wall_s=saved['elapsed_s']; completed_generations=saved['generation']
            resumed_from_generation=completed_generations
            context.historical_evaluations=historical_evaluations
            X=np.zeros((len(saved['positions']),size),dtype=bool)
            for row,positions in zip(X,saved['positions']):
                if positions!=sorted(set(positions)) or any(type(i) is not int or not 0<=i<size for i in positions):
                    raise ValueError('Invalid checkpoint chromosome')
                row[positions]=True
            algorithm.setup(PlacementProblem(),termination=('n_gen',values['generations']),seed=context.seed,callback=Progress(),save_history=False)
            F=np.asarray(saved['F']); G=np.asarray(saved['G'])
            if F.shape!=(len(X),2) or G.shape!=(len(X),1) or not np.isfinite(F).all() or not np.isfinite(G).all():
                raise ValueError('Invalid checkpoint fitness matrix')
            pop=Population.new(X=X,F=F,G=G)
            for ind in pop: ind.evaluated.update(('F','G','H'))
            if 'rank' in saved:
                pop.set('rank',np.asarray([unscalar(v) for v in saved['rank']],dtype=object))
                pop.set('crowding',np.asarray([unscalar(v) for v in saved['crowding']],dtype=object))
            else:
                pop=algorithm.survival.do(algorithm.problem,pop,n_survive=len(pop),random_state=algorithm.random_state)
            algorithm.pop=pop; algorithm.is_initialized=True; algorithm.n_iter=completed_generations+1
            algorithm.start_time=time.time(); algorithm.evaluator.n_eval=historical_evaluations
            algorithm.random_state.bit_generator.state=saved['rng']; fallback_rng.bit_generator.state=saved['fallback_rng']
            algorithm._set_optimum()
            if monitor and saved.get('convergence_settings')==values['convergence']:
                monitor.history.extend(tuple(row) for row in saved['convergence_history'])
            if completed_generations<values['generations']: algorithm.run()
        else:
            minimize(PlacementProblem(), algorithm, ("n_gen", values["generations"]),
                     seed=context.seed, callback=Progress(), save_history=False,
                     copy_algorithm=False, copy_termination=False, verbose=False)
        if reason=="generation_limit" and completed_generations<values["generations"]:
            reason = "search_space_exhausted"
        archive.finish_generation()
        archive.export_front(directory / "pareto_front.jsonl", investment)
        (directory / "optimizer_status.json").write_text(json.dumps({
            "investment_objective": investment, "evaluations": fitness_calls,
            "score_objective":score_objective,
            "historical_evaluations":historical_evaluations,"resume_kind":resume_kind,
            "resumed_from_generation":resumed_from_generation,
            "historical_wall_s":historical_wall_s,
            "pymoo_completed_generation_evaluations": algorithm.evaluator.n_eval,
            "generations_completed": completed_generations,
            "wall_s": time.monotonic()-started, "history_snapshots": len(algorithm.history),
            "warm_start_count": len(warm), "relocation_probability": values["relocation_probability"],
            "warm_population_count":len(initial_population),"initial_archive_layouts":len(initial_evaluations),
            "hypervolume_investment_scale": scale,
            "final_normalized_hypervolume": archive.hypervolume(investment, scale),
            "time_limit_policy":"finish_current_generation",
            "time_limit_overrun_s":max(0.,time.monotonic()-started-values["max_time_s"]) if values["max_time_s"] is not None else 0.,
            "convergence_settings":values["convergence"],
            "count_convergence":last_diagnostics,
            "termination": reason
        }, indent=2), encoding="utf-8")
        yield from archive.selected(budgets)
    finally:
        archive.close()
