# Isolation-valve placement comparison workflow

Geometry/source-only valve metrics, layout assessment, and cached NSGA-II
validation are documented in [GRAPH_METRICS.md](GRAPH_METRICS.md). The graph
commands do not run hydraulics or read calibration attributes for prediction.

`graph_nsga2.py` provides a separate geometry-only NSGA-II search for G_L and
equipment cost, with OpenMP layout scoring and exact checkpoints. See
[GRAPH_METRICS.md](GRAPH_METRICS.md#geometry-only-nsga-ii). Its graph front is
not a full-hydraulic vulnerability front; final hydraulic evaluation is separate.

This is the experiment workflow, with a binary NSGA-II optimizer and bounded smoke-test methods. It is not a completed optimizer comparison or a reproduction of every old method. Real network inputs, catalogs, placements, caches, logs, and raw results must remain outside Git on whserver. Completed aggregate PNG/SVG figures may also be copied to the owner's laptop `iso_valves/figures` directory; never copy an entire private run directory into a publication checkout. Both the Python coordinator and C++ evaluator reject output paths inside a Git worktree, including symlinks into one.

```mermaid
flowchart LR
    A[Private original INP] --> B[Lossless redesign model and canonical pipe-end catalog]
    B --> C[Budget and seed plan]
    C --> D[Placement strategy or external optimizer output]
    D --> E[Cached common evaluator]
    E --> D
    D --> F[Selected layout at each exact valve count]
    F --> G[Full PDA vulnerability evaluation]
    G --> H[Results and seed summaries]
    H --> I[Vulnerability versus actual valve count]
```

## Build and smoke test

The core solver requires Eigen and a C++17 compiler. Use one consistent set of compiler/Eigen flags for all translation units and a separate build directory when changing flags.

```sh
cd ProjectsWeber/placementWorkflow
make -j3 BUILD=/external/build/placement
python3 -m venv /external/venvs/placement
/external/venvs/placement/bin/python -m pip install -r requirements.txt
/external/venvs/placement/bin/python workflow.py smoke \
  --input /external/private/network.inp \
  --evaluator /external/build/placement/valveEvaluator \
  --output /external/runs/placement-smoke
```

The Python environment uses Matplotlib and the tested `pymoo==0.6.2`; transitive dependencies are resolved by pip and package versions enter the run identity. NSGA-II imports are lazy, so existing strategies remain usable without pymoo. On a host lacking ensurepip, create the environment with `--without-pip` and bootstrap pip in that external environment. Do not put an environment or a real input in this repository.

The smoke preset uses two seeds, only three nearby budgets (`N-2`, `N-1`, `N`), and an explicit cap of 100 objective proposals per method/seed. It checks the complete pipeline without launching a full scientific campaign. Here `N` means the number of eligible pipe-end positions prescribed by the N rule; `N-1` in the *budget grid* means one valve less than that total. The separate `N_minus_one` *reference rule* omits one position per design junction, which is a different count.

## Configuration and stages

Copy `config.example.json` to an external directory and replace the input/evaluator paths. No private configuration belongs in Git.

```sh
python workflow.py plan --config /external/experiment.json --output /external/runs/experiment
python workflow.py run  --config /external/experiment.json --output /external/runs/experiment
```

`plan` validates the model, builds the canonical catalog, resolves exact budgets, checks external placement contracts, and estimates the greedy proposal count before running a search. It rejects a cap too small to reach the requested budgets. Integer budgets are also accepted, including zero. `all_pipe_ends` is an alternative candidate policy; a removal-only search still starts from the N-rule subset and cannot return more valves than that initial layout.

Every method uses the same input, eligible candidate universe, physical parameters, and final evaluator. A candidate is a unique **pipe name + start/end** position, given a deterministic integer ID in `catalog.json`. IDs are tied to the catalog hash. They are never transient hydraulic edge indices. Graph adapters must preserve pipe identities and parallel pipes rather than assuming that a graph library's edge enumeration equals the solver's edge ordering.

### Model preparation

The original design is evaluated separately as a reference. Redesign requires existing ISO elements to be open and lossless. Existing closed ISO barriers cause a preflight failure; they are not silently reopened or deleted.

For redesign, the old ISO elements become passive, lossless connections implemented using the solver's existing FlowMeter equations, which match ValveISO's open and closed equations. These are mathematical connectors, not newly installed physical flow meters and not counted as ISO valves. Every hydraulic node, demand, elevation, boundary, and original input record remains in memory. This avoids destructive contraction when valve endpoints have different elevations or carry demand. No intermediate INP is exported and reloaded.

A separate disjoint-set grouping across these passive connections defines logical design junctions for graph methods and N/N−1 rules. It does not merge hydraulic unknowns or pressure-dependent demand functions. The legacy junction-degree convention counts incident source elements when identifying degree-at-least-three junctions; candidate positions themselves are pipe ends only. In `N_minus_one`, the omitted position is chosen from eligible pipe ends, avoiding the old source-edge omission ambiguity.

### Strategies included now

| ID / strategy | Meaning |
| --- | --- |
| `original` reference | Existing design, with its actual original ISO count. |
| `N` reference | One valve at every eligible pipe end of each N-rule junction. |
| `N_minus_one` reference | One eligible pipe-end position omitted per design junction, with a reproducible seed. |
| `random` | One uniform, unique, exact-cardinality placement per budget/seed; this is not best-of-random search. |
| `greedy_removal`, objective `gamma` | Legacy criticality idea: start at N, evaluate each single-valve removal, retain the removal with the smallest next full gamma, and repeat. |
| `greedy_removal`, objective `sigma_gamma_approx` | The old sigma/approximation objective used in a bounded deletion search. This is **not** the old genetic algorithm or NSGA-II. |
| `nsga2` | Binary NSGA-II minimizes full hydraulic gamma and configurable investment: actual valve count or diameter-based equipment cost, over the requested count grid. |
| `external` | Common evaluation of placements exported by modularity, legacy optimizers, Katz, or another program. |

`methods.py` is the generator boundary. A generator receives the catalog, exact budgets, seeded RNG, and capped fitness callback and returns `(count, candidate_ids)` pairs. It does not choose the final metric or draw its own curve. The registry rejects unknown strategies instead of drawing placeholder results under their names.

Supported search objectives are `gamma`, `sigma_gamma`, `gamma_approx`, and `sigma_gamma_approx`. Sigma uses the old sample-standard-deviation convention, with a defined zero for a single segment. A surrogate objective is kept explicitly separate from the full gamma shown on the final figure.

### Native NSGA-II

Copy `nsga2.example.json` outside Git and set the input/evaluator paths. Run it with the same `plan` and `run` commands above. This example is intentionally short: 8 individuals, 3 generations, 2 seeds, and at most 24 objective proposals per seed. The older `smoke` preset remains unchanged; it does not select NSGA-II.

Each bit represents one canonical candidate position, so duplicate valves cannot be encoded. Count-stratified sampling includes every requested K initially. Two-point crossover, per-bit mutation (default probability `1 / candidate_count`), and a repair operator keep offspring on the configured exact-count grid. This is genuine two-objective NSGA-II across multiple K values, not a population-wide repeated score or a fixed-K optimization with a constant second objective. Gaps in the configured grid are excluded search counts, not interpolated solutions. At least two distinct counts are required. For detailed resolution use every integer from zero through N; that remains a junction-end candidate universe unless `all_pipe_ends` is explicitly selected.

Options are `population_size` (default 24), `generations` (10, including the initial generation), `crossover_probability` (0.9), `mutation_probability` (null means `1/M`; otherwise a per-bit probability), `relocation_probability` (0 by default), `investment_objective` (`n_valves` by default, or `valve_cost_eur`), and optional `max_time_s`. A relocation switches one selected and one unselected bit, efficiently exploring same-K layouts in a large, sparse candidate universe; ordinary bit mutation and crossover still explore different counts. The short example explicitly optimizes cost. The cap must cover `population_size * generations`. Population size must be at least four and at least the number of requested counts. Initial duplicate elimination may shrink a population, and a finite exhausted universe can terminate early; actual proposal counts are recorded. The search time limit is checked after each completed generation. Once the time expires, the active generation is finished and no next generation starts; wall time may therefore exceed the limit by the unfinished part of one generation plus final export. An individual hydraulic call remains bounded by its evaluation timeout. Missing successful requested counts still fail explicitly.

Each individual is evaluated separately with the common **full** hydraulic gamma. Failed hydraulics are infeasible with a finite penalty and never enter the successful archive. A missing successful requested K fails the run. The complete finite archive is disk-backed SQLite; the final count curve selects the best gamma among all evaluated layouts for each K, including layouts no longer in the surviving population. With `investment_objective=valve_cost_eur`, the optimizer receives the actual summed equipment cost as its second objective. The exact cost/gamma front is streamed from **all** archived layouts, not just the best gamma at each count: two layouts with the same K can both be nondominated because their diameters/costs differ. `pareto_front.jsonl` uses the declared investment objective; `optimizer_status.json` records actual generations, evaluations and termination reason. Generation progress includes exact archive hypervolume normalized by the maximum feasible investment under the declared count grid (the sum of the most expensive `max(K)` candidates), against fixed reference (1.05, 1.05). For an unrestricted count grid this equals full-candidate investment. This is a convergence diagnostic, not proof of a global optimum; compare hypervolumes only with the same scale/candidate universe.

Optional NSGA-II `placements` uses the same hashed input/catalog/seed/count JSON contract as the external adapter. It supplies one evaluated or proposed warm-start layout for every requested K and seed; the rest of the population remains seeded random sampling. Warm layouts are always re-evaluated by the common physics cache/evaluator, never trusted as supplied fitness. Record the warm-start source and account for its earlier search effort when interpreting method comparisons. The placements file enters the manifest hash and is checked unchanged before each seed. `all_pipe_ends` permits interior degree-two locations as well as junction ends; choose a count grid up to N if comparing with N-start greedy deletion. Greedy still searches only removals from its declared initial N layout, while NSGA-II can search the full declared candidate universe. Original layouts may contain positions outside a junction-only universe, so that restriction is scientifically material.

Memory is independent of generation count: `save_history=False`, no optimizer deepcopy, no retained generation snapshots, bounded current populations, packed-bit duplicate keys instead of pairwise distance matrices, and a 2 MiB SQLite page cache. Population is capped at 1000 and population times candidate count at 2,000,000 bits. These are allocation guards, not a universal bound on total RSS. Each hydraulic call runs in a separate process with a timeout, redirected logs, and no captured stdout accumulation; process exit releases its solver memory. File hashing streams 1 MiB blocks. Generation progress records RSS on Linux, population size, and history length. The cache/archive grows **on disk**, so provision disk space and an explicit evaluation cap for a long campaign.

Resume is deterministic replay using the physical disk cache, not unpickling or keeping the entire optimizer history in memory. The per-search SQLite archive and progress file are rebuilt; identical completed evaluations do not launch new hydraulic processes. One coordinator holds the run lock. `evaluation_workers` defaults to 1 and can be set to 2–8: only independent, isolated C++ subprocesses run concurrently. The coordinator canonicalizes/deduplicates each batch before submission, joins it before starting another, and protects cache accounting/trace writes with a lock. RNG use and SQLite archive writes remain on the coordinator thread. No mutable solver object is shared. Greedy removal evaluates the independent single-removal alternatives in a batch; NSGA-II uses chunks no larger than the worker count. Its soft time limit finishes the active generation, with only one bounded chunk of native subprocesses active at a time. Existing calls still have their configured evaluation timeout. Worker pools close at every joined batch, retaining no growing future/task list. Set native BLAS/OpenMP thread counts to one when benchmarking multiple workers.

For a **completed** run, NSGA-II replay instead reads its frozen successful archive and original optimizer status. It does not rerun a wall-clock-limited optimizer against a faster warm cache, which would otherwise silently change the experiment. `first_completion.json` preserves the first run's accounting; replay is explicitly flagged in `searches.json` and preserves original optimizer wall time. An unfinished run still rebuilds/replays its incomplete search through the physical cache. Actual fitness calls, including a final partial generation, are counted separately from pymoo's completed-generation counter. Convergence analysis includes those final archived evaluations. Re-running the physical workflow invalidates any prior post-analysis status until it is validated again.

### Valve equipment cost

Every selected and original design records `valve_cost_eur = sum(C(d))`, using the actual installed valve diameter in **mm**:

`C(d) = 0.10710644*d*d - 10.236461*d + 638.37628` EUR/valve.

These are the coefficients fitted in the owner's Literature chat to Table 1 of [Mottahedin et al. (2024)](https://doi.org/10.3390/engproc2024069085), not coefficients quoted as an equation from the paper. New valve diameters equal their physical pipe diameter. The C++ worker exports diameters in mm from SI cross-sections, including existing ISO valves for the original design; Python applies the one common cost function. Two installed ends of a pipe are two charged valves. Empty placements cost zero. Cost-model coefficients/source/range and source hashes enter the manifest.

The fit range is 50–800 mm. Extrapolation is not clipped and is counted per layout in `cost_extrapolated_valves`; invalid/nonpositive diameters fail instead of silently assigning zero cost. At 50 mm the fit gives about EUR 394 versus the table's EUR 153, so small-diameter accuracy is limited. This is valve equipment cost only, without installation, maintenance, inflation adjustment, or present-day price claims. `vulnerability_vs_cost` displays the pooled nondominated cost/gamma front when cost optimization is selected, with individual-seed fronts faintly drawn. The count curve remains a separate best-per-K archive summary; it is not the cost front. Rendering is bounded by thinning exceptionally large fronts; complete fronts remain on disk. Both final plot axes start at zero.

### External optimizer contract

An external placements JSON has this structure:

```json
{
  "schema_version": 1,
  "catalog_sha256": "exact hash from the run manifest",
  "input_sha256": "exact input-content hash from the run manifest",
  "placements": [
    {"seed": 11, "n_valves": 2, "positions": [0, 3]},
    {"seed": 11, "n_valves": 3, "positions": [0, 2, 3]}
  ]
}
```

Provide exactly one valid placement for every requested seed/budget. This is a schema illustration, not positions for any real network. Configure it as:

```json
{"id": "modularity", "strategy": "external", "placements": "/external/modularity.json"}
```

The same contract works for NSGA-II or other legacy outputs after explicit conversion to canonical candidate IDs. Input and catalog hashes must both match: a graph with unchanged names/lengths but different demands is a different experiment. A native-count method such as a modularity-resolution sweep may produce a different set of counts; choose those exact counts in its experiment config and compare only overlapping counts. Do not round or relabel valve counts to manufacture overlap.

## Common evaluation and cache

The steady-state hydraulic model uses uniform configurable pressure-demand parameters, leakage disabled, and relative pipe-length failure weights. The initial isolation segmentation follows the declared installed layout. The topology-only surrogate is evaluated before nominal hydraulic status updates in both fidelities, so its value is independent of whether the same layout was requested first as a full or approximate evaluation. Full evaluation then solves nominal PDA hydraulics and every isolation-segment failure through the current Vulnerability class. Actual installed ISO count is checked against the requested cardinality.

The final figure **always** uses full hydraulic gamma, never the surrogate or sigma used during search. Nominal shortfall is recorded separately. Solver failures are saved as failures and cannot become a zero objective or a plotted valid point. A search may reject a failed candidate, but a failed final selection stops the run and invalidates the figure status.

Each unique layout/fidelity is stored in the compressed SQLite evaluation store; native calls use bounded temporary scratch files. There is no shared `input.csv` or `results.txt` between fitness calls. Cache keys include input content, evaluator binary, physical/configuration context, and canonical positions. Seeds and source hashes are recorded. Changes to input, binary, physics, or configuration require a new output directory. External placement content is hashed as part of the context. A process lock prevents concurrent writers to one run directory.

Re-running the same command reproduces the selected layouts and reuses cached evaluations. Search proposal counts, real evaluator executions, cache hits, hydraulic solves, and final evaluation costs are kept distinct. `searches.json` contains one accounting record per method/seed path, avoiding repeated charging of a greedy path at each plotted budget. Shared-cache wall times are operational run times, not fair cold-cache algorithm timing comparisons. For external methods, generation time means JSON import only; actual optimizer time is explicitly unknown/null and must not be reported as zero-cost optimization.

## Outputs (private run directory)

- `config.json` for the smoke preset; `manifest.json`: provenance, hashes, resolved budgets, and package versions.
- `catalog.json`: canonical candidate and physical-pipe graph data; confidential for real inputs.
- `placements/`: selected exact-cardinality layouts and catalog hashes.
- `evaluations.sqlite3`: compressed requests, full/approx results, and retained logs; legacy `evaluations/` or verified TAR backups remain readable/importable.
- `evaluation_trace.jsonl`, `searches.json`: search/cache accounting.
- `searches/<method>/<seed>/archive.sqlite3`, `progress.jsonl`, `pareto_front.jsonl`: NSGA-II finite evaluated layouts, generation/resource progress, and the gamma/count Pareto subset; private for real networks.
- `results.csv`: one explicit method/seed/count record; `summary.csv`: means, sample standard deviation, min/max, and number of unique layouts.
- `vulnerability_vs_valves.png` and `.svg`: full gamma versus **actual** valve count. Lines show seed means; bands/error bars show observed min/max, not confidence intervals. Original/N/N−1 are reference markers, not interpolated method curves.
- `vulnerability_vs_cost.png` and `.svg`: full gamma versus diameter-based equipment cost, with individual seed/reference points and an extrapolation note.
- `run_status.json`: use a figure only when `status` is `complete` and `figure_valid` is true. Failed retries may leave a previous image file, which is not a valid new result.

## Full analysis and independent validation

For a complete comparison use IDs `criticality` (`greedy_removal`, `gamma`) and `nsga2` (`investment_objective=valve_cost_eur`), a common candidate universe, and every integer K from zero through N. Repeated seeds account for optimizer variability and greedy tie breaks. The reference rules are always recorded separately. Greedy removal minimizes the next full gamma; subtracting the same current gamma from each candidate gives the identical least-increase choice.

`searches/<method>/<seed>/greedy_progress.jsonl` persists every selected removal immediately, including its canonical placement and score. This is a private topology-bearing checkpoint, not a public result. A host deadline therefore does not lose a partially completed long removal path. A partial checkpoint must never be labelled a completed full curve.

After the run completes:

```sh
python analyze.py --run /external/runs/experiment
```

This does not launch hydraulics. It independently reconstructs each exact cost/gamma front from the full SQLite archive, checks the plotted best-per-K values against archive minima, verifies every greedy step is a one-valve removal with the minimum next gamma among all tested alternatives, and verifies monotone archive hypervolume and zero saved generation snapshots. It produces `analysis_summary.json`, aggregate `pooled_cost_front.csv`, `comparison_by_count.csv`, and `nsga2_convergence.png/.svg`. Reference comparisons use actual evaluated points within a cost budget or with no worse gamma, without inventing interpolation points. `analysis_status.json` must be complete with `report_valid=true`. Raw layouts/databases remain private. Report convergence diagnostics and actual termination reasons; a stable heuristic front is not proof of global optimality. Use a host-level total deadline and retain time for final validation and figure collection.

`python compare.py --run /external/runs/a --run /external/runs/b --output /external/figures` creates consistent multi-panel cost and count plots from validated aggregate results only. Each panel starts at (0,0), uses the same gamma scale, shows both methods and all three reference rules, and states its seed count and candidate count. Very large complete fronts are thinned only for rendering; aggregate CSVs retain all supported points.

The original design can lie outside the new-layout candidate universe and budget grid. It remains a reference point, not evidence of equal-budget algorithm performance. The smoke preset's few points and seeds must not be used to rank methods scientifically.

## Verification

```sh
PLACEMENT_EVALUATOR=/external/build/placement/valveEvaluator \
  /external/venvs/placement/bin/python -m unittest -v test_workflow test_nsga2
```

Tests generate only small synthetic inputs in temporary external directories. They check exact cardinality, analytical vulnerability on a branch network, complete plot generation, cache-only resume, external adapter agreement, changed-context rejection, duplicate IDs, N−1 grouping, preservation of unequal-elevation consumers, and Git/symlink output exclusion. A sanitizer build can use a separate `BUILD` and `CXX=g++ EXTRA='-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer'`.

Optimizer tests also check individual-dependent fitness, all exact count outputs, disk archive selection/front, deterministic replay, a saturated tiny universe, failed fitness, cost units/extrapolation, and invalid resource/evaluation caps. The synthetic C++/NSGA-II integration is repeated with zero new hydraulic calls on replay. Before long campaigns, choose the scientific candidate universe, count grid and search budget, then perform repeated convergence studies. Full real-network EPS and multi-failure studies are separate protocols, not part of this steady smoke workflow. Modularity integration remains future work.


## Count-based stopping and detached refinement

`max_time_s` is a soft per-seed optimizer deadline: finish the active generation,
then stop before another generation starts. This includes the initial population
if its evaluation already exceeds the limit. Per-individual evaluator timeouts
remain active. The status records the completed-generation count, time overrun
and `time_limit_policy=finish_current_generation`.

An optional `convergence` object enables a second, independent stopping route:

```json
{
  "max_time_s": 21600,
  "convergence": {
    "min_generations": 200,
    "window_generations": 50,
    "change_atol": 0.00001,
    "change_rtol": 0.001,
    "monotonic_atol": 0.00001,
    "monotonic_rtol": 0.005
  }
}
```

Let `b_g(K)` be the smallest successful, actually evaluated gamma archived at
count K by completed generation g. All configured counts must have finite scores,
and the grid must include every integer in its range. Once the minimum generation
count is reached, count convergence requires BOTH:

- Stability at EVERY K over the last W generations:
  `abs(b_g(K)-b_(g-W)(K)) <= change_atol + change_rtol*max(abs(b_g(K)),abs(b_(g-W)(K)))`.
  This is a window test, stronger than a single pair of consecutive generations.
- Tolerant non-increasing count curve at the current generation:
  `b_g(K+1)-b_g(K) <= monotonic_atol + monotonic_rtol*max(abs(b_g(K)),abs(b_g(K+1)))`.

Defaults allow about 0.1% change over 50 generations and about 0.5% upward jumps,
plus an absolute gamma tolerance of 1e-5 in both cases. These are configurable
engineering criteria, not a proof of global optimality. No lower envelope,
interpolated layout or artificial gamma is introduced. History retains only
W+1 vectors of scalar count minima (W<=1000), not optimizer/solver snapshots.
Generation progress and optimizer status include stability, the maximum upward
jump and counts that fail the monotonicity check. Exit reasons distinguish
`count_convergence`, `time_limit`, `generation_limit` and `search_space_exhausted`.
A completed job means its computations finished; inspect the per-seed reasons
before calling its optimizer converged. Hypervolume remains a diagnostic only.

`campaign.py launch` detaches a sequential campaign with its own Linux session and
closed standard input, so it survives SSH/terminal closure. For example:

```sh
python campaign.py launch --baseline /private/network6-baseline \
  --baseline /private/network50-baseline \
  --accepted-baseline /private/network4-baseline \
  --accepted-baseline /private/network36-baseline \
  --output /private/new-campaign --seeds 11 23 37 \
  --max-hours-per-seed 6 --workers 8
python campaign.py status --output /private/new-campaign
python campaign.py stop --output /private/new-campaign
```

The time allowance is PER SEED: two networks times three seeds times six hours
means at most roughly 36 optimizer hours, plus completion of active generations,
preparation and postprocessing. Networks run sequentially. The 100000-generation
cap is an additional safety bound. Status and logs are under the campaign root.
Manual `stop` is immediate and may interrupt a generation; it checks process-group
identity before signalling. It is separate from the soft optimizer deadline.

Accepted baselines are only read for final comparison, never rerun or relabelled
inside their original analysis. Each new network starts from the best evaluated
per-K gamma among its validated baseline NSGA-II and greedy designs. Earlier
search effort is additional. The earlier greedy seed's complete path is imported
as a FROZEN reference for all new NSGA seeds, not recomputed and not counted as
independent repeated greedy searches. Cache reuse requires identical input,
evaluator binary, physical catalog and physics, verifies source layout hashes,
and only reuses successful full native results. New config/source hashes still
receive their own cache namespace. Real artifacts remain outside Git.

The launch freezes the public Python sources into the private campaign directory;
updates to dev do not change a running campaign. A revision receipt and source
hashes accompany the snapshot. It writes validated per-network PNG/SVG plots and
an aggregate `report.txt`, then linear/log-y/log-log comparison panels including
the accepted baselines. Its status exposes only a whitelist of plot/text artifacts
for laptop collection; no topology, placements, CSV or database is exported.

The owner's laptop wrappers `Start-Nsga2.ps1` and `Collect-Nsga2.ps1` additionally
start a hidden Windows collector. The server runs while the laptop sleeps; figure
collection resumes when it is awake and connected. After laptop shutdown, restart
collection from the saved receipt; this does not launch another server campaign.

Verification also includes `python -m unittest -v test_campaign`: synthetic
end-to-end detached launch, physical cache reuse, frozen greedy validation, soft
generation deadlines, source snapshots and aggregate-only artifacts.

Post-analysis streams the generation log, retaining bounded plot samples and an exact
51-value hypervolume tail. Large per-count diagnostics are not retained for every
past generation, so reporting does not reload the full optimizer history into RAM.

## Compact cache and true generation checkpoints (storage v2)

New evaluations use `evaluations.sqlite3`, with compressed payloads and SHA-256
checksums. Only a bounded number of worker scratch files exist concurrently; they
are deleted after the native result is committed. Old directory caches remain
readable. Verified `evaluations.tar[.gz]` backups can be streamed into SQLite
without extracting per-layout files; backups are retained. Historical cache
maintenance must verify an archive against originals before unlinking sources.
The streaming importer itself does not delete legacy data or backups.

A generation checkpoint lives in the optimizer's own SQLite archive and commits
atomically with that generation's archived scores. It contains current population,
F/G, ranks, crowding, algorithm and fallback RNG states, completed generation,
evaluation count and bounded convergence history. Resume rebuilds the current
algorithm objects from these data, not from an untrusted pickle. Input, binary,
physical catalog and cost-model contracts must match. A new per-launch time budget
is applied; old work remains in historical accounting.

Legacy archives have no saved live population/RNG. They are explicitly labelled
`legacy_archive_recovery`: count minima, nondominated points and additional actual
archive points form a recovery population; previous archive evaluations and the
generation counter are retained. The old stochastic trajectory cannot be recovered
exactly from those older files. New checkpoints use `exact_population_and_rng`.

`campaign.py launch` accepts `--resume-run /private/previous/runs/network6`, or
`--resume-latest-root /private/campaigns` to select the most advanced compatible
stopped run automatically. `--max-hours-per-network` divides an independent network
time allowance among the selected seeds. One baseline per launch provides separately
controllable network jobs. Set worker counts appropriately when running two jobs
concurrently. The Windows wrapper accepts `-Network 6 -MaxHours 8 -Workers 4` or
`-Network 50 -MaxHours 12 -Workers 4`, defaulting to seed 11. The older
`-MaxHoursPerSeed` override remains available, but network-wide `-MaxHours` is the
recommended parameter. Both commands detach and retain laptop figure collection.

## Hydraulic warm start from evaluated graph designs

`hydraulic_seeded.py` starts a fresh hydraulic NSGA-II search from the union of
the previous hydraulic archive's best-per-count solutions and cost front, and
the independently hydraulically assessed length/demand graph designs. Selection
uses actual full hydraulic gamma, never either graph score. The complete finite
imported archive is preserved even if some points do not fit in the population.
The initial population spans the combined cost front and count minima, reserving
10% of slots for random exploration. This is a new search, not continuation of
a graph objective's generation counter or RNG state.

All reused full evaluations are checked against input, evaluator, catalog,
physics and equipment costs, plus cached selection identities, checksums and
frozen graph-cohort hashes. Only matching cached results are reused. The import
is bounded to 10000 layouts / 2000000 selected candidate entries. Populations
and solver subprocess batches remain bounded; no generation history is kept.

```bash
python hydraulic_seeded.py plan --output /private/check \
  --baseline /private/previous_hydraulic_run \
  --graph-run /private/length_graph_run --graph-run /private/demand_graph_run
python hydraulic_seeded.py launch --output /private/new_hydraulic_run \
  --baseline /private/previous_hydraulic_run \
  --graph-run /private/length_graph_run --graph-run /private/demand_graph_run \
  --max-hours 8 --workers 4 --seed 11
python hydraulic_seeded.py status --output /private/new_hydraulic_run
```

`plan` imports and checks the start without running the optimization or any
hydraulic solves. `launch` freezes its code and detaches the server process from
SSH. The configured time allowance applies to optimization, after preparation;
the active generation is finished before stopping. The existing per-count
stability / tolerant monotonicity stop remains enabled; `--no-convergence`
disables it for a time/generation-limited run. None proves global optimality.
The seed, population and generation limits default to 11, 512 and 100000.

Use the same source arguments and `--resume-root /private/stopped_hydraulic_run`
with a new output directory to continue a seeded hydraulic population and RNG
checkpoint exactly. The generation target is cumulative, while `--max-hours`
grants a fresh session allowance. A stopped time-limited run is resumable.
Code/seed/population contracts must match. Additional legacy hydraulic runs may
be supplied with repeated `--hydraulic-run` arguments for a fresh warm start.

Run outputs and topology-bearing caches remain outside Git on the private
server. Only whitelisted scalar CSV reports and PNG/SVG/PDF figures are eligible
for laptop collection. Test with `python -m unittest test_hydraulic_seeded`,
setting `PLACEMENT_EVALUATOR` for the short synthetic hydraulic integration test.

The graph-only optimizer also accepts an optional private base-demand sidecar:
`graph_nsga2.py --demands /private/network_demands.json`. This minimizes
length-weighted disconnected demand and equipment cost, with no hydraulic
solves during search. Export it with `graph_demands.py`; see `GRAPH_METRICS.md`
for the objective, schema and full commands. Omitting the sidecar preserves
the length-only objective. Demand data and layouts remain private. Compare
graph methods using the same search settings and assess fixed selections
hydraulically afterwards; do not compare hypervolume across different scores.

`storage_limit` is a distinct exit reason when fewer than 1 GiB or 2048 available
inodes remain at a generation boundary. This reserve is separate from the soft
optimizer time limit and does not indicate convergence.

`snapshot.py --run /private/interrupted/run --baseline /private/validated/baseline
--output /private/snapshot` reads an archive without evaluating a single layout.
It produces count, cost and convergence plots, including logarithmic variants,
explicitly labelled as interrupted/non-converged. Only scalar aggregate results and
plots should leave the server for real models. `test_cache_store.py` contains
synthetic cache, TAR, checksum, inode-count and atomic-checkpoint regression tests.
