# Isolation-valve placement comparison workflow

This is the experiment workflow, with bounded smoke-test methods. It is not a completed optimizer comparison or a reproduction of every old method. Real network inputs, catalogs, placements, caches, logs, results, and figures must remain outside Git on whserver. Both the Python coordinator and C++ evaluator reject output paths inside a Git worktree, including symlinks into one.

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

The Python environment needs Matplotlib only; its transitive dependencies are resolved by pip. On a host lacking ensurepip, create the environment with `--without-pip` and bootstrap pip in that external environment. Do not put an environment or a real input in this repository.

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
| `external` | Common evaluation of placements generated by modularity, NSGA-II, Katz, or another program. Those optimizers are not reimplemented here. |

`methods.py` is the generator boundary. A generator receives the catalog, exact budgets, seeded RNG, and capped fitness callback and returns `(count, candidate_ids)` pairs. It does not choose the final metric or draw its own curve. The registry rejects unknown strategies instead of drawing placeholder results under their names.

Supported search objectives are `gamma`, `sigma_gamma`, `gamma_approx`, and `sigma_gamma_approx`. Sigma uses the old sample-standard-deviation convention, with a defined zero for a single segment. A surrogate objective is kept explicitly separate from the full gamma shown on the final figure.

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

Each unique layout/fidelity has its own files. There is no shared `input.csv` or `results.txt` between fitness calls. Cache keys include input content, evaluator binary, physical/configuration context, and canonical positions. Seeds and source hashes are recorded. Changes to input, binary, physics, or configuration require a new output directory. External placement content is hashed as part of the context. A process lock prevents concurrent writers to one run directory.

Re-running the same command reproduces the selected layouts and reuses cached evaluations. Search proposal counts, real evaluator executions, cache hits, hydraulic solves, and final evaluation costs are kept distinct. `searches.json` contains one accounting record per method/seed path, avoiding repeated charging of a greedy path at each plotted budget. Shared-cache wall times are operational run times, not fair cold-cache algorithm timing comparisons. For external methods, generation time means JSON import only; actual optimizer time is explicitly unknown/null and must not be reported as zero-cost optimization.

## Outputs (private run directory)

- `config.json` for the smoke preset; `manifest.json`: provenance, hashes, resolved budgets, and package versions.
- `catalog.json`: canonical candidate and physical-pipe graph data; confidential for real inputs.
- `placements/`: selected exact-cardinality layouts and catalog hashes.
- `evaluations/`: per-layout requests, full/approx results, and logs.
- `evaluation_trace.jsonl`, `searches.json`: search/cache accounting.
- `results.csv`: one explicit method/seed/count record; `summary.csv`: means, sample standard deviation, min/max, and number of unique layouts.
- `vulnerability_vs_valves.png` and `.svg`: full gamma versus **actual** valve count. Lines show seed means; bands/error bars show observed min/max, not confidence intervals. Original/N/N−1 are reference markers, not interpolated method curves.
- `run_status.json`: use a figure only when `status` is `complete` and `figure_valid` is true. Failed retries may leave a previous image file, which is not a valid new result.

The original design can lie outside the new-layout candidate universe and budget grid. It remains a reference point, not evidence of equal-budget algorithm performance. The smoke preset's few points and seeds must not be used to rank methods scientifically.

## Verification

```sh
PLACEMENT_EVALUATOR=/external/build/placement/valveEvaluator \
  /external/venvs/placement/bin/python -m unittest -v test_workflow
```

Tests generate only small synthetic inputs in temporary external directories. They check exact cardinality, analytical vulnerability on a branch network, complete plot generation, cache-only resume, external adapter agreement, changed-context rejection, duplicate IDs, N−1 grouping, preservation of unequal-elevation consumers, and Git/symlink output exclusion. A sanitizer build can use a separate `BUILD` and `CXX=g++ EXTRA='-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer'`.

Next experiment work is to connect/validate the actual modularity and NSGA-II generators through this interface, choose the scientific budget grid and search budgets, and only then run repeated method comparisons. Full real-network EPS and multi-failure studies are separate protocols, not part of this steady smoke workflow.
