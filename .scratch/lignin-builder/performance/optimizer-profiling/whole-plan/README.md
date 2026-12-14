# Complete-strand solver validation — 14 December 2026

Standalone research harness; no production optimizer implementation/defaults are
changed. This follows the [successful conditional snapshot recovery](../guarded/results.md)
and tests whether its benefits survive actual growth, placement choices, native
final relaxation, failures and fresh-strand retries. See `results.md` for outcomes.

## Declared comparison

Three fixed, reachable plans produced by public `LigninStrand` operations:

- Branched 8-unit H/G/S structure: main and side-branch extension, including an
  older target and reverse beta ethers. Branch continuation uses its genuinely
  free beta provider site; consumed O4 sites cannot be reused.
- G-only 14-unit beta-ether strand from the preceding scaling family.
- G-only mixed-linkage 16-unit prefix containing resinol and dibenzodioxocin,
  including the difficult resinol addition at 15 units from the captured study.

Both native and guarded methods, seeds 0/1/2, global/local relaxation: **36 jobs**.
Mixed placement is staged in both methods; the other families use full placement.
Intermediate cap 500 per minimization, final native limit 1500 per minimization.
Each job has two fresh-strand attempts, matching the ensemble retry path: trace
seed is base seed + attempt index, incoming torsions vary only on later attempts.
The saved topology stays fixed; no topology search or candidate substitution.

Each job has a uniform **90-second process wall deadline across both attempts**.
Timeouts are censored failures, not construction times. They retain the last
stage/unit count and completed/active optimizer work; the current trial is not
an accepted final molecule. Job timing includes imports and diagnostic I/O;
`elapsed_seconds` separately measures replay, retries and final validation.

Jobs run serially without overlapping tests/builds, with one OpenBLAS/OMP thread.
Method order alternates by seed. The manifest declares all cases/settings, source
hashes, Python/package versions and exact plan hashes. The library/source hashes
from [the parent provenance](../provenance.json) remain the production baseline.
These are synthetic families and small representative branches, not the user's
missing failing large-strand archive or exhaustive linkage/branch coverage.

## How the diagnostic backend fits actual replay

`backend.py` temporarily intercepts only `globalHelpers._optimize_structure` in
one process, restoring it even on exceptions. Existing `LigninBuilder` recipe
validation, explicit head/chemistry replay, native atom mapping, local-region
selection, placement candidates and final acceptance remain in use. All internal
connector optimizations pass through the same stage-aware hook. Seed and final
relaxation delegate to the original native implementation.

At placement/growth calls the real wrapper has already resolved graph IDs,
movable region, stage/step/phase, intermediate budget and actual noise seed. The
guarded method uses all original atoms, UFF interactions and analytic gradients,
packing only free coordinates. It tries the original speculative SciPy solve,
then one native-prepared retry only for rejected/nonfinite/failed endpoints or
claimed convergence without the requested gradient tolerance. Preparation uses
up to 20 iterations from that retry's budget; speculative/recovery work is counted.

Whole-plan adaptation preserves the native 15% UFF bond-strain trigger: retry
from the original coordinates with the same noise seed and 0.01-A noise rather
than 0.001 A, retaining the lower-energy finite result. Fixed coordinates never
receive noise. If no eligible endpoint survives, or normal intermediate bond/
clash checks fail, the original-input **full native optimizer**, including its
strain retry, supplies a bounded fallback. All speculative attempts still count.

Intermediate results are explicitly uncertified warm starts (`converged=False`),
even after a native intermediate fallback. This prevents a warm-start certificate
from replacing native final convergence in the builder's return selection. It
can also cause an additional conditional resinol refinement pass. This is a
conservative whole-replay policy difference, and its cost is included; the
experiment measures the full policy rather than an isolated solver substitution.

At final relaxation the original native optimizer is run first with the actual
production final noise seed and budget. If it raises/fails normal acceptance,
one native growth+final recovery replays the last complete pre-growth product,
with that call's original seed/budget/movable region. This is not a native rebuild
of the entire strand: earlier conformations can differ and final recovery can
still fail. The normal fresh-strand retry loop then applies. Every final/recovery
pass remains inside timed work; no acceptance tolerance is loosened.

The original snapshot's unrestricted final pass is **not repeated after every
intermediate call**. Only complete-strand finalization gets unrestricted native
final certification. Geometry failure remains an explicit result, with no XYZ
export. Successful NPZ files preserve exact atom IDs and final positions for
matched conformation/energy comparisons.

## Interpretation and checks

Report complete/failed/timed-out jobs, attempts started, and total wall effort
including failures. Compare speed ratios only on matched successful pairs, and
give energies, radius of gyration and atom-matched aligned RMSD. A fast failure
is never a speedup. Three seeds do not establish population success rates or
conformational equivalence. Small structures do not justify large-N projections.

All accepted guarded outputs must have a converged, unrestricted native final
record and pass normal bond/clash validation plus exact topology matching. Input
files/dictionaries are preserved; the backend asserts input isolation and exact
frozen coordinates during every intermediate solver/noise/fallback path. Outer
optimizer call counts are distinguished from the sidecar's nested speculative,
prepared, noise-retry and native fallback work. Do not treat the outer trace's
selected warm-start record as an exhaustive list of numerical minimizations.

The adapter's five focused tests cover real staged placement/growth/final replay
in global/local modes, malformed user-plan rejection before UFF, scope cleanup,
and bounded final recovery. The recovery test injects documented nonconvergence
at the actual native optimizer boundary, retaining real UFF coordinates/energies
and valid chemistry. No arbitrary internal molecular state is fabricated.

## Reproduce from `polymer_analysis/`

Use the existing editable Python 3.12 builder/test environment, installed with
`python -m pip install -e '.[test,builder]'`. Set `OPENBLAS_NUM_THREADS=1
OMP_NUM_THREADS=1 MPLCONFIGDIR=/tmp/makro-optimizer-mpl
XDG_CACHE_HOME=/tmp/makro-optimizer-cache` for timing commands.

```bash
/tmp/makrolyzer-progress312/bin/python \
  ../.scratch/lignin-builder/performance/optimizer-profiling/whole-plan/run.py

# Only after every job completes:
/tmp/makrolyzer-progress312/bin/python \
  ../.scratch/lignin-builder/performance/optimizer-profiling/whole-plan/analyze.py

# Run tests separately from timing:
/tmp/makrolyzer-progress312/bin/python -m pytest \
  ../.scratch/lignin-builder/performance/optimizer-profiling/whole-plan/test_replay_backend.py
```

The runner preserves completed outputs. Use a fresh directory/protocol for changed
source or settings. `manifest.json`, per-job JSON/log/progress/NPZ, `runs.csv`,
`groups.csv`, `pairs.csv`, `verdict.json` and PNG/SVG figures preserve evidence.
Preparation errors and smoke checks are kept separately from declared jobs.
No synthetic large plan, production backend setting or persistent resume engine
is introduced by these diagnostic tools.

Prior [UFF/SciPy references and component profiling](../README.md) and
[conditional-recovery reasoning](../guarded/README.md) remain applicable.
