# Graph-only assessment of valve layouts

`graph_metrics.py` uses only **pipe topology, pipe lengths, pipe diameters, and
source locations**. A valve layout is an additional design decision, represented
by the existing canonical pipe-end IDs. No demand, elevation, roughness, pressure,
flow, or fitted hydraulic state is accepted by the graph JSON contract.

`graph_analysis.py` compares these scores with the **already evaluated** layouts
in a validated NSGA-II archive. It never calls a hydraulic evaluator. Labels are
used for analysis, not construction of graph features. Independent `features`
and `rank` commands do not require any NSGA-II or hydraulic results.

## Use

Install the optional `requirements-graph.txt` in the analysis environment.
Build the native evaluator in a separate external directory if an INP adapter
is needed:

```bash
make BUILD=/tmp/staci-graph-build
/tmp/staci-graph-build/valveEvaluator --action graph \
  --input /private/network.inp --policy all_pipe_ends \
  --output /private/network_graph.json

python graph_analysis.py features --graph /private/network_graph.json \
  --output /private/feature_results

python graph_analysis.py rank --graph /private/network_graph.json \
  --selection /private/layout.ids --output /private/valve_ranking

python graph_analysis.py study --graph /private/network_graph.json \
  --run /private/completed_run --output /private/graph_study

# Restrict every parent layout to NSGA-II best-per-count and cost-front results:
python graph_analysis.py study --graph /private/network_graph.json \
  --run /private/completed_run --output /private/nsga_only_study --optimized-only
```

The new `graph` action returns before nominal or failure hydraulics, reporting
`hydraulic_solves: 0`. Existing native actions are unchanged. Existing simulation
binaries and frozen runs can be retained. Alternatively provide the graph JSON
from an asset database; an INP file or calibrated model is not required for the
Python commands. Tests change demands, elevations, roughness, and source head
and verify that native graph exports remain identical.

Outputs must be outside Git worktrees. Node/pipe identities, candidate IDs,
positions, per-layout records, and rankings remain in the private directory.
Only **aggregate/** contains plots and statistics intended for transfer to the
researcher's laptop. Real topology must never be published with this code.

## Definitions

The model is an undirected multigraph; parallel pipes retain separate identities.
Open lossless connectors may be contracted. Closed pipes, self-loop pipes, zero
or invalid geometry, and unsupported non-pipe devices fail explicitly rather
than receiving undocumented hydraulic assumptions. Sources are not demand
targets; other nodes have equal proxy weight.

Static pipe/end features:

* Source-to-target edge betweenness using hop count, length, and relative
  resistance `R = L / D^4.87`. Sources and nonsource targets receive equal weight.
  Scores are fractions of ordered source-target paths; equal shortest paths split
  their contributions, including equal parallel pipes.
* Bridge indicator, source-disconnected target fraction, and additional pipe
  length after deleting one physical pipe, respecting every source.
* Alternate endpoint path/pipe weight ratio for the same three path weights.
  Missing detours are unavailable, not an arbitrary large number.
* Endpoint degree, diameter relative to other incident pipes, source flag,
  supply distance, and whether two edge-disjoint supply paths exist.
* Endpoint Katz centrality for unweighted and inverse-resistance adjacency:
  `alpha = 0.85 / spectral_radius`, declared rather than fitted to labels.
* Summed source betweenness of the **other** pipes incident at that end, to
  distinguish a trunk from its branch-end positions.

Resistance has a common median-log normalization for numerical stability; this
does not change shortest paths. It assumes common roughness and is a structural
surrogate, not a pressure/flow calculation. Unit cost is derived from diameter
with the existing equipment-cost function, for matching and adjustment.

For each layout, selected valves delimit connected isolation segments. Remove
each positive-length segment and every additional component without a source.
Failure weight is segment length / total length. Record weighted means and
worst scenarios for directly isolated, additional disconnected, and total lost
pipe length; lost nonsource node fraction; lost pipe `L D²` volume proxy;
number of boundary valves; and source-distance increases among **surviving**
targets, for length and resistance weights. When no targets survive, conditional
path deterioration is zero; supply loss is recorded separately.

Also measure loss of a second edge-disjoint supply path among surviving targets
that had two paths nominally. Bridge-free super-source components compute this
binary indicator. When no target initially has two paths, the score is constant
zero and unnecessary recomputation is skipped.

`rank` computes each installed valve's **deletion-induced change** in expected
disconnected pipe length. Larger increases mean more important valves **in that
layout**. Node and volume changes are recorded too; `--ranking-metric` can select
one explicitly. No weighted combination is fitted.

## Comparison protocol and interpretation

Include each seed's best full gamma at every archived count, its evaluated cost
Pareto front, and (by default) three nearest-cost archived comparators at the
same count. Deduplicate identical layouts for whole-layout correlations. This
is a declared evaluated comparison cohort, not an unbiased sample of all layouts
or a new random-placement run. No arbitrary matching tolerance or demand cutoff
is introduced.

Candidate preference uses inclusion frequency and count-balanced enrichment:
each layout contributes total weight one across installed valves. Report raw and
unit-cost-adjusted rank associations. Leave-one-seed-out validation selects a
static metric and direction on the other seeds; held-out membership AUC is
compared with a unit-cost-only baseline whose direction is also learned on
training seeds. This checks optimizer-seed stability on the **same network**,
not unseen-network generalization.

ROC AUC is accompanied by average precision and top-K overlap, because selected
positions are rare. Exact score ties share the top-K cutoff proportionally;
candidate-ID tie breaking cannot artificially improve overlap. Cross-validation
selects only features available at every candidate position.

Layout statistics include partial rank correlations controlling valve count
and cost, plus within-count correlations. Correlation is not an accuracy bound
for gamma. Constants and undefined correlations are explicitly reported.

Cached single-valve deletions provide more direct importance labels. Missing
deletions are not run or imputed. Coverage and an NSGA-only analysis accompany
the pooled NSGA/greedy analysis. Effects depend on the parent layout; effects of
the same valve in different layouts are not independent experimental replicates.

With `--optimized-only`, no nearest-cost controls or greedy parent layouts are
included. Deletion parents include both best-per-count and cost-front layouts.
The deleted child is a counterfactual, not required to be optimal. Inclusion
frequency and seed validation still use the best-per-count cohort, giving every
seed/count pair the same influence. Correlations remain conditional on this
selected optimized cohort and cached-deletion coverage is reported explicitly.

SQLite is read-only with a 2 MiB page cache; graph scenarios run one at a time.
`--max-layouts` (3000) and `--max-cached-deletions` (5000) are explicit memory
guards. Exceeding them raises an error rather than silently subsampling.
Runtime, RSS, versions, source hashes and input identities are recorded.

## Graph-only placement by agglomerative removal

`topology_design.py` and the standalone C++17 `topologyGreedy` program generate
new placements without hydraulic labels. Start with a valve at every physical
pipe end. An installed valve separates two isolation segments; removing it
contracts those segments. At each step choose the removal with the smallest
next `weighted_lost_length_fraction`. Exact score ties use canonical candidate
order; changes within absolute 1e-14 of the current score are numerical zero.
No demands or fitted centrality coefficients enter selection. Diameter is not
used to select placements; it is used only for the existing equipment cost.

The objective is `sum_s (L_s/L_total)*(L_lost_after_s/L_total)`. All pipe
lengths and source locations are retained, and no small-demand threshold is
introduced. Zero-length junction vertices are mathematical connectors, not an
assumption that a physical junction has zero demand. Multiple sources and
parallel pipes remain distinct. A weighted articulation traversal of the
contracted segment multigraph computes the same score as explicit graph
failure scenarios, in O(V+E) per candidate trial. RAM is O(V+E); no sequence of
full graph snapshots is retained. The initial candidate space is all pipe ends;
this is a greedy heuristic, not a proof of global optimality at each count.

```bash
make BUILD=/external/build /external/build/topologyGreedy
python topology_design.py --graph /private/network_graph.json \
  --binary /external/build/topologyGreedy --budgets 0 5 10 15 20 \
  --output /private/graph_design

TOPOLOGY_GREEDY=/external/build/topologyGreedy python -m unittest test_topology_design
```

The wrapper independently checks selected scores with the original Python graph
scenarios. Freeze selected placements before evaluating them with the common
full hydraulic evaluator; hydraulic results do not feed back into selection.
Keep raw graph text, placements and deletion traces on the private server.
`compare.py --topology-run /private/network_design` accepts a validated aggregate
report and table, checks input/catalog/evaluator/cost identity, and overlays the
new method. In cost plots only nondominated evaluated new-method points are
joined; count plots show every evaluated requested count.

## Geometry-only NSGA-II

`graph_nsga2.py` uses the same sampling, crossover, relocation/mutation, repair,
duplicate removal and generation-boundary checkpoints as the hydraulic NSGA-II.
It minimizes `graph_length_score` (G_L) and the existing equipment-cost function.
Only the strict graph JSON is accepted; no INP, demand, pressure, roughness,
hydraulic solver, hydraulic labels or N-rule warm start is loaded. Supply the
same candidate universe, count range, seeds, initial population policy and search
parameters when comparing information requirements. Existing historical hydraulic
runs with a different warm-start policy are not controlled matched experiments.

```bash
make BUILD=/external/build /external/build/libtopologyScore.so
python graph_nsga2.py --graph /private/network_graph.json \
  --library /external/build/libtopologyScore.so --output /private/graph_nsga_smoke \
  --max-valves 314 --population 512 --generations 8 --max-seconds 5 \
  --workers 4 --seeds 11
```

This example is a bounded engineering smoke test, not a convergence run. The
count range is every integer from 0 to `max-valves`; it is a budget constraint,
not an N-layout starting configuration. Population must cover every requested
count; the existing population × candidate-count memory guard remains active.

The OpenMP library `topologyScore.cpp` evaluates independent complete layouts
in parallel. `ctypes.CDLL` releases Python's GIL; all native worker scratch is
private. Score batches contain at most 4096 layouts and two million selected
candidate entries. The immutable input graph is loaded once. SQLite/cache,
NSGA-II selection and checkpoint writes stay in the controlling thread.
The complete archive and score cache live on disk with bounded SQLite page
caches. A separate exact two-objective front is maintained incrementally for
graph searches so each hypervolume calculation need not rescan all history.

Exported fronts contain **`graph_length_score`, not `gamma`**. For backwards
compatibility the shared SQLite schema retains its internal `gamma` column as
the generic first-objective slot; `objective_metadata` identifies its meaning
and refuses graph/hydraulic archive mixing. Never treat this internal graph
column as a full hydraulic vulnerability. A final full hydraulic assessment
must be a separate stage after freezing the chosen placements.

Use `--resume-run /private/earlier_graph_run` with a **new output directory**
and a larger total generation limit to continue population and RNG state exactly.
Input, candidates, library, objective, costs, algorithm parameters, source hashes
and software versions are checked. Workers and time limits may change. The
generation target is cumulative; `--max-seconds` is a fresh per-seed session
limit and the active generation is finished before stopping. Seeds execute
sequentially within one command; layout evaluation uses `--workers` threads.
Changed code/model contracts require a separately reviewed migration or a fresh
search. Runs do not retain all populations, and they stop at low disk space.

```bash
TOPOLOGY_SCORE_LIBRARY=/external/build/libtopologyScore.so \
  python -m unittest test_graph_nsga2
python benchmark_graph_score.py --graph /private/network_graph.json \
  --library /external/build/libtopologyScore.so --output /private/graph_benchmark \
  --max-valves 314 --samples 2048 --repeats 3 --workers 1 2 4 8
```

The benchmark excludes NSGA-II, archive and checkpoint costs. Measure short
complete optimizer runs too; once graph scoring is fast, parallel objective
speedup need not translate to end-to-end search speedup. Runtime extrapolations
do not establish convergence.

## Demand-weighted graph NSGA-II

The optional `--demands` input changes the first objective to
`graph_demand_score`:

\[
G_D(S)=\sum_s \frac{L_s}{L_{\mathrm{tot}}}
                   \frac{Q_{\mathrm{lost},s}}{Q_{\mathrm{tot}}}.
\]

The segment failure weights remain pipe-length fractions. Consequences are
the fraction of stationary base nodal demand disconnected from all sources
after isolating a failed segment. This includes demand on the failed segment
and demand disconnected elsewhere. All nonnegative demands, including explicit
zeros, are retained; no small-demand threshold or fitted mixing coefficient is
used. Source-node demands are included. Negative demands (injections), missing
nodes, nonfinite values and zero total demand are rejected rather than silently
reinterpreted. Costs still use diameters and the existing valve cost function.

The predictor requires connectivity, lengths, source locations and demands,
plus diameters for equipment costs. It uses no calibrated head, flow, pressure,
roughness or elevation data. Base demands are not pressure-delivered demands.
The score represents demand connectivity, not full hydraulic vulnerability.
Freeze graph-selected placements before performing an independent hydraulic
assessment; hydraulic labels must never feed back into this graph-only search.

Export base demands separately on the private server; the geometry export
remains demand-free. The exporter performs no hydraulic solves and binds the
sidecar to the exact geometry hash. The demand JSON contains schema version 1,
`kind: graph_base_demands`, `hydraulic_solves: 0`, `graph_sha256`,
`total_demand_m3_s`, and `nodes` with `id` and `base_demand_m3_s`. Every raw graph
node must occur exactly once. Contraction sums their demands consistently.

```bash
python graph_demands.py --input /private/network.inp \
  --graph /private/network_graph.json --evaluator /external/build/valveEvaluator \
  --output /private/network_demands.json
python graph_nsga2.py --graph /private/network_graph.json \
  --demands /private/network_demands.json --library /external/build/libtopologyScore.so \
  --output /private/demand_search --max-valves 314 --population 512 \
  --generations 1000 --max-seconds 1200 --workers 4 --seeds 11
```

Without `--demands`, the previous length-only objective is unchanged. Demand
hashes, objective names and source/library contracts isolate caches, archives
and checkpoint resumes between modes. The native C ABI adds
`topology_graph_open_with_demands` while retaining the original entry point.
Immutable graph handles and per-layout scratch storage support threaded batch
scoring without retaining a history of populations. Demand vectors, placements
and real-network geometry must remain on the private server.

Synthetic demand tests check hand-calculated scores, random multigraphs,
multiple sources, zero-demand junctions, demand scaling, parallel determinism,
input validation, calibration independence and exact checkpoint continuation.
Run with `TOPOLOGY_SCORE_LIBRARY` and `PLACEMENT_EVALUATOR` pointing to freshly
built binaries: `python -m unittest test_graph_demands`.

## Scientific starting points

The definitions above follow the Literature discussion. Related sources:

* Giustolisi et al. (2019): <https://doi.org/10.1029/2018WR023966>.
* Yazdani and Jeffrey (2012): <https://doi.org/10.1029/2012WR011897>.
* Abdel-Mottaleb and Walski (2021): <https://doi.org/10.1061/(ASCE)WR.1943-5452.0001366>.
* Wéber et al. (2023): <https://doi.org/10.1007/s11269-023-03488-y>.
* Liu et al. (2024): <https://doi.org/10.1016/j.ress.2024.110423>.

The code does not claim to reproduce each paper's complete method. It implements
the explicitly documented metrics, with synthetic tests for source weighting,
parallel pipes, multiple sources, segment failures and calibration independence.
