# Lignin optimization research checkpoint — 14 December 2026

This selected research bundle is intentionally tracked under `.scratch/` to
preserve the relative imports, source hashes and input paths used in the studies.
Other scratch files remain ignored. This is diagnostic code, not an installed
optimizer backend or a supported CLI option.

## Start here

- [Latest results](final-stage/results.md): 37.2% less total process time on the
  declared synthetic 8–16-unit workload; 18/18 first-attempt successes.
- [Protocol and reproduction](final-stage/README.md).
- [Winning intermediate backend](whole-plan/backend.py) and
  [uninterrupted-final wrapper](final-stage/single_backend.py).
- [Continuation plan](../../local-geometry-plan.md) and
  [automatic-builder plan](../../automatic-builder-plan.md).

The earlier opt-in local relaxation, staged placement and intermediate iteration
caps are implemented in the package. The guarded L-BFGS-B intermediate solver
and first native final ceiling of 3000 are experimental wrappers only. Native
force/energy tolerances and final acceptance checks remain unchanged. Measured
conformations differ; sampling equivalence has not been established.

## Preserved and omitted material

Tracked files include research Python sources, immutable source snapshots,
reports, summary tables, relevant plans, final-stage JSON/NPZ results and the
small captured fixtures needed by the diagnostic regression tests. Pickles are
trusted project-generated fixtures; only load fixtures from trusted revisions.
Compiler outputs, caches, most logs and earlier raw timing/coordinate artifacts
remain local and ignored. Earlier reports may link to omitted artifacts; the
latest final-stage whole-build data and plots are retained. Historical analysis
scripts requiring omitted raw artifacts need those artifacts regenerated first.
Matrix runners protect existing outputs: use a fresh output directory and update
the protocol deliberately when repeating a study. Do not overwrite evidence.
The original temporary environment path in protocols is machine-specific; install
from `polymer_analysis/` with `python -m pip install -e ".[test,builder]"` and match
the recorded numerical-library versions before attempting exact reproduction.

## Verification and next task

Before checkpointing, 143 unique regression tests passed across two invocations.
The checkpoint also reruns the combined 143-test selection; its result is recorded
in `SESSION_SUMMARY.md`. Run tests from `polymer_analysis/`, as required by the
project. The research tests live beside their corresponding scripts.

Next: bounded serial 20/40-unit validation, equal first-final ceiling of 3000
for native and guarded controls, and comparison of all costs, acceptance, energies
and conformations. Then expose a documented experimental package option if the
larger tests support it. Production defaults stay unchanged during validation.
