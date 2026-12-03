# Solver correctness checks and timings

This program exercises the hydraulic solver and the isolation-segment vulnerability calculation. Network inputs and generated outputs must be kept outside this repository.

```sh
cd ProjectsWeber/solverAudit
make -f Makefile.audit BUILD=/tmp/staci-audit-release
/tmp/staci-audit-release/solverAudit --test /tmp/staci-audit-fixture.inp
taskset -c 2 /tmp/staci-audit-release/solverAudit /external/path/network.inp 7 /tmp/network-timings.csv
```

The regression mode writes small synthetic INP fixtures beside its requested fixture path. It checks deletion of chained/duplicate valve indices, rejection of destructive contractions, hydraulic convergence, failure reporting, scenario restoration, manual closures, backup vulnerability, Darcy flow symmetry and derivatives, an active FCV, and extended-period demand-volume integration with a shortened final step.

For address, undefined-behavior and leak checks, use a separate build directory and a compiler with the corresponding runtime libraries:

```sh
make -f Makefile.audit CXX=g++ BUILD=/tmp/staci-audit-san \
  EXTRA='-O1 -g -fsanitize=address,undefined -fno-omit-frame-pointer'
ASAN_OPTIONS=detect_leaks=1 /tmp/staci-audit-san/solverAudit --test /tmp/staci-audit-san.inp
```

Each benchmark repetition constructs a fresh `Vulnerability` object, runs one steady demand-driven hydraulic solve, the topological approximation, and the complete steady pressure-driven vulnerability calculation. The default failure weights are relative pipe lengths. `presRef` is set to 20 m explicitly. Model time-series settings do not turn this steady benchmark into an extended-period run.

The CSV records wall-clock and process CPU times for the four complete phases. Internal `*_s` fields use wall-clock seconds. `hyd_*` fields refer to the standalone hydraulic solve; `vul_*` fields refer only to the full vulnerability phase. `vul_hydraulic_s` contains the hydraulic subphases, so it must not be added to factorization, assembly and backsolve again. State-copy timing spans both the solver's rollback snapshots and the scenario-level snapshots. The unprefixed diagnostic fields are cumulative across construction and all benchmark phases. Symbolic analysis and segment construction belong to the loading/preparation phase. Counters report hydraulic calls, Newton updates, and failed solves.

The 2026-12-03 comparison used unmodified master `10feb12e4a2c263ca0e1a77df3fa2dc2ea4b08ce` in a separate archive with `EXTRA=-DAUDIT_BASELINE`. That option excludes new diagnostic APIs and regression tests from the driver. Compile the reference and development versions with identical release flags. Run them sequentially without concurrent compilation or sanitizer work; report medians and keep the raw repetitions.

Solver changes restore hydraulic fields, source levels/heads and temporary check-valve restrictions between scenarios. Time-series output vectors are outputs, rather than part of a hydraulic rollback snapshot. Failed steady vulnerability returns `false` with invalid (`NaN`) objectives; invalid arguments throw exceptions. `seriesSolve` and `calculateVulnerabilitySeries` now return success flags, which callers should check. Rebuild dependent executables after updating the library. Owning solver objects cannot be implicitly copied.

Valve contraction deliberately rejects a removed node with nonzero demand (including patterned demand) or endpoints at different elevations. Retain such a node explicitly instead of dropping its consumption. The FCV equation retains its existing penalty formulation, so the imposed flow has a small pressure-dependent approximation error.
