# Same-UFF optimizer checkpoint — 14 December 2026

This is a diagnostic prototype under `.scratch/`; production code and defaults
are unchanged. It extends `../benchmark_strand.py`'s production-replay approach,
intercepting `_optimize_structure` only inside a diagnostic process.

## Protocol

Six exact inputs are captured from seed-0 native replay: beta-ether growth at
10 and 14 units, global/local; and the first mixed-family 15-unit resinol trial,
global/local. Beta uses full placement; mixed uses staged placement. Intermediate
cap 500, staged screen 100, usual full final budget 1500. Captures contain graph
IDs/bonds/attributes, coordinates, actual movable IDs, stage/step/phase, noise seed
and iteration budget. Each source and snapshot has a SHA-256 digest. These are
reachable pipeline intermediates, including strained trial products, not accepted
structures. Global/local growth histories differ; solver comparisons are paired
within a snapshot, not between those histories.

Each method starts with independently constructed UFF, identical 0.001-Angstrom
noise and fixed points, all original atoms/interactions and RDKit defaults.
Native `Minimize` is compared with SciPy `minimize(method='L-BFGS-B', jac=True)`
using only free coordinates, maxcor 10, maxiter equal to that snapshot's native
budget, maxfun 20000, maxls 40, gtol 1e-4 and ftol 1e-12. These stopping definitions
are different; matching iteration ceilings do not mean matching work or accuracy.
The first pass is isolated: neither first-pass method uses production's optional
strained-bond retry. The subsequent final check uses actual unrestricted native
`_optimize_structure(..., 1500, noise_seed=1000)`, including the existing retry,
and `validate_geometry`. This common final seed is a diagnostic control, not a
claim that a whole production replay would consume that noise stream.

Three timing repeats per method reuse the same snapshot. They measure timing
variation, not independent geometry success rates. Runs are serial, with one
OpenBLAS/OMP thread and 90-second process deadlines. A fresh process records
pre/post-solver peak RSS and final peak RSS (KiB on Linux); high-water marks and
the substantial Python/RDKit baseline limit memory interpretation. Setup, explicit
energy/gradient pairs, solver, Python callbacks and final pass are timed separately.
Full cost tables include initial field setup; preliminary derivative checks,
validation, imports and diagnostic writes are excluded from those solver totals.
These are snapshot costs, never complete strand construction times.

Correctness assertions cover initial energy equality, central finite differences
on 24 coordinates and four random directions, exact frozen coordinates, finite
outputs, unchanged input graph and preserved topology/atom order. The derivative
threshold is 1e-4 scaled by max(1, |analytic|, |numerical|). The 14-unit beta case
requires 1e-6-A steps to avoid truncation near linear angles. Mixed starting
energies exceed 1e9 kcal/mol: subtracting such numbers makes tiny low-gradient
differences inaccurate. Small derivatives there use five-point stencils at both
0.01 and 0.02 A; large derivatives and directions retain 1e-6-A steps. Both wider
checks must pass the same threshold. `gradient-diagnostics-*.json` preserves the
failed small-step investigation; no force-field term or acceptance rule changed.

## Native component measurement

`perf record` was attempted and refused (`perf_event_paranoid=4`). The optional
Linux `uff_counts.cpp` interposer instead delegates the installed library's exact
energy/gradient symbols and accumulates their call counts and wall time only
inside the intermediate solve. No RDKit layout, parameters or coordinates are
changed. All instrumented initial/intermediate/final coordinates must be bitwise
identical to their uninstrumented counterparts before analysis succeeds.

Native counts cover all position-taking energy/gradient calls in `Minimize`;
the 500-iteration controls show 501 gradients as expected. Remaining solver time
includes BFGS bookkeeping, line-search control and instrumentation overhead; it
is not a separately measured Hessian-update timer. Instrumented runs provide
component attribution; uninstrumented three-repeat medians provide speed ratios.
SciPy callback counters measure analytic energy/gradient pairs explicitly.

## Reproduce

Use the existing editable Python 3.12 builder/test environment, installed from
`polymer_analysis/` with `python -m pip install -e '.[test,builder]'`. All commands
below run from `polymer_analysis/`; never overlap timing with tests/builds.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /tmp/makrolyzer-progress312/bin/python \
  ../.scratch/lignin-builder/performance/optimizer-profiling/run.py

g++ -O2 -shared -fPIC \
  ../.scratch/lignin-builder/performance/optimizer-profiling/uff_counts.cpp \
  -ldl -o ../.scratch/lignin-builder/performance/optimizer-profiling/uff_counts.so

OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  /tmp/makrolyzer-progress312/bin/python \
  ../.scratch/lignin-builder/performance/optimizer-profiling/run.py --profile --repeats 1

OPENBLAS_NUM_THREADS=1 MPLCONFIGDIR=/tmp/makro-optimizer-mpl \
  /tmp/makrolyzer-progress312/bin/python \
  ../.scratch/lignin-builder/performance/optimizer-profiling/analyze.py
```

The runner preserves completed outputs and requires a fresh folder for a new
experiment; copy the scripts into one if changing the protocol. Logs retain
early derivative-check failures and pilot measurements; only named paired
`*-r{0,1,2}.json` outputs enter the summary. Load only the diagnostic pickle
snapshots produced by this script locally, never untrusted downloaded pickles.

`summary.csv`, `components.json`, `comparison.png`/`.svg`, and `provenance.json`
contain numeric results, component counts/times, figures and source checksums.
`results.md` records interpretation and the proceed/stop decision. `.npz` files
retain exact initial/intermediate/final coordinate arrays for conformation checks;
no diagnostic geometry is exported as a successful XYZ structure.

## References

- [RDKit force-field source](https://raw.githubusercontent.com/rdkit/rdkit/master/Code/ForceField/ForceField.cpp):
  native optimizer entry and fixed-gradient handling.
- [RDKit BFGS source](https://raw.githubusercontent.com/rdkit/rdkit/master/Code/Numerics/Optimizer/BFGSOpt.h):
  dense optimizer bookkeeping motivating the hypothesis. These are upstream
  source context, not a pinned reconstruction of the installed binary.
- [SciPy L-BFGS-B documentation](https://docs.scipy.org/doc/scipy/reference/optimize.minimize-lbfgsb.html):
  limited-memory method and distinct energy/gradient stopping definitions.
- [Rappé et al., UFF](https://doi.org/10.1021/ja00051a040): the unchanged force field.
