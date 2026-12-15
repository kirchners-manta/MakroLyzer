# Same-UFF optimizer experiment — 14 December 2026

Follow-up: the [conditional recovery experiment](guarded/results.md) resolves
the captured regression in the diagnostic prototype. The original measurements
below remain unchanged; multi-seed whole-plan validation is now the next gate.

**Decision: continue investigating the numerical solver, but do not integrate
this prototype into production yet.** Optimizer overhead is material and the
prototype reduces intermediate costs. It also introduces a final-convergence
failure on an input the native control handles, so a production switch has not
passed the reliability gate.

Production Python modules, force-field parameters, defaults and acceptance rules
are unchanged. The new implementation is standalone diagnostic tooling under
this folder. The module responsibility guide links it as research only.

## What was measured

Six exact snapshots from actual native-plan replay, seed 0: global/local
beta-ether growth at 10 and 14 units, and global/local first resinol placement
screen at 15 units in the mixed family. They preserve resolved movable graph IDs,
coordinates before noise, exact noise seed and effective iteration budget.
Each snapshot is compared with native minimization and SciPy L-BFGS-B using the
same RDKit UFF field and analytic gradients, with only movable coordinates packed
into SciPy. Every endpoint then receives actual unrestricted native UFF, up to
1500 iterations per pass with the existing strain retry, followed by the normal
geometry validator. Stopping rules differ; see [the protocol](README.md).

There are **36 uninstrumented measurements** (six snapshots, two methods, three
timing repeats) and **12 additional instrumented measurements**. Repeats use the
same snapshot and do not represent independent seeds or geometry success rates.
All jobs ran serially without overlapping tests/builds; none hit a deadline.
The snapshots come from synthetic plan families, not the user's missing failing
large-strand archive. Whole strands were not constructed by the prototype.

## Measured component costs

Native CPU sampling was refused by the host (`perf_event_paranoid=4`). An optional
shared-library interposer measured actual native energy/gradient calls instead.
All instrumented initial, intermediate and final coordinates were verified
**bitwise identical** to the corresponding uninstrumented outputs.

| Snapshot | Native energy calls | Native gradient calls | UFF share of native solve | Remaining minimizer work |
|---|---:|---:|---:|---:|
| Beta global, 10 units | 1495 | 501 | 47.0% | 53.0% |
| Beta global, 14 units | 1632 | 501 | 44.3% | 55.7% |
| Beta local, 10 units | 1177 | 501 | 42.5% | 57.5% |
| Beta local, 14 units | 1528 | 501 | 43.5% | 56.5% |
| Mixed global, 15 units | 164 | 36 | 55.1% | 44.9% |
| Mixed local, 15 units | 227 | 52 | 53.0% | 47.0% |

Thus timing the native minimizer as a single block had hidden substantial work
outside force-field evaluation. The remaining interval includes BFGS bookkeeping,
line-search control and instrumentation overhead; it is not a measurement of one
particular matrix operation. Molecule/field setup took only milliseconds.

The limited-memory solver also evaluates energy fewer times in these comparisons:
for example, beta-global-10 uses 517 energy/gradient pairs instead of native's
1495 energies and 501 gradients. Benefits therefore include changed line-search
work as well as cheaper numerical bookkeeping. No interaction terms were omitted.

Native intermediate solver high-water RSS increased by approximately 4.6–9.4 MiB;
the prototype increased it by 0.6–0.9 MiB. These are small-snapshot increments over
a large interpreter/RDKit baseline, not a memory-scaling model for 140 units.

## Timings and actual acceptance

Medians of three uninstrumented repeats, seconds. Total includes initial setup,
the isolated first minimization and the full native final check; it excludes
imports, derivative checks, geometry validation and diagnostic writes.

| Snapshot | Atoms / movable | Intermediate native / alternative | With final pass native / alternative | Final valid native / alternative |
|---|---:|---:|---:|---|
| Beta global, 10 units | 259 / 259 | 1.266 / 0.409 | 3.253 / 2.574 | yes / yes |
| Beta global, 14 units | 363 / 363 | 2.854 / 0.339 | 8.015 / 7.956 | yes / **no** |
| Beta local, 10 units | 259 / 131 | 1.217 / 0.396 | 3.159 / 2.331 | yes / yes |
| Beta local, 14 units | 363 / 261 | 2.725 / 0.743 | 8.634 / 6.629 | yes / yes |
| Mixed global, 15 units | 368 / 368 | 0.210 / 0.160 | 8.069 / 7.323 | yes / yes |
| Mixed local, 15 units | 368 / 218 | 0.310 / 0.156 | 0.639 / 6.810 | **no** / yes |

On the four pairs where both endpoints pass, the intermediate solve is about
1.3–3.7 times faster, but the measured cost including native final UFF improves
only about **9–26%**. The unchanged final pass often dominates. The 8.4-fold
intermediate reduction at beta-global-14 is **not a successful speedup**: SciPy
stops on relative energy reduction after 89 iterations with raw maximum gradient
about 1.56e6 kcal/mol/A. Native final UFF then exhausts its 1500-iteration budget.
The native-first control passes. Solver success flags alone are insufficient.

Conversely, the native-first mixed-local trial ends with a bond outside tolerance
and a severe clash; the alternative-first trial passes. The native failure's short
time is not a successful speedup. This is the first resinol candidate screen, not
the winning placement or a full mixed-strand replay; production can evaluate
other candidates and refine before final acceptance.

![Snapshot costs and instrumented native components](comparison.png)

## Scientific checks and limits

- Every snapshot passes analytic-gradient checks on 24 coordinates and four
  directions, with maximum scaled error below 1e-4. The mixed snapshots start
  above 1e9 kcal/mol, so wider five-point stencils were needed for small
  derivatives to avoid cancellation. Both 0.01- and 0.02-A stencils pass the same
  threshold; details and failed tiny-step diagnostics are retained in this folder.
- All fixed coordinates remain exact. Inputs remain unchanged; atom IDs, order,
  elements, bonds and graph topology are preserved. Instrumentation does not
  change coordinates. These are executable assertions in the diagnostic tools.
- Final energies, raw gradients, radius of gyration and aligned RMSD are recorded
  in [summary.csv](summary.csv). Among the four pairs passing both final checks,
  aligned RMSD ranges from 0.00025 to 2.76 A. The local 14-unit pair differs by
  4.37 kcal/mol in final UFF energy and 3.3% in Rg. Same force field and final
  checks do not imply identical minima or experimentally established accuracy.
- A different intermediate solver changes the starting point of later growth.
  Snapshot savings cannot be added up into a complete large-strand speedup.
  No large-N exponent, 20/40-unit successful prototype replay or 140-unit runtime
  has been measured. Final-check success here applies to diagnostic endpoints.

Verification after timing completed: **126 tests passed** in 32.68 s, running
`python -m pytest test/test_LigninRelaxation.py test/test_LigninPlacement.py
test/test_LigninPlan.py` from `polymer_analysis/`. The 12 warnings are expected
nonconvergence warnings from short placement screens. The earlier full-suite
1513-pass result remains historical; the full suite was not rerun for scratch
profiling tools. Source/snapshot hashes and software versions are in
[provenance.json](provenance.json) and capture manifests.

## Next checkpoint

Keep the production backend unchanged. The measured overhead supports a further
solver experiment, but the current prototype fails the no-degraded-acceptance
gate. Investigate the captured beta-global-14 early-energy-stop/high-gradient
case first. Test a guarded prototype (for example, a short native preparation
pass or explicit rejection/fallback for unacceptable solver residuals), counting
the preparation/fallback and final native UFF in total cost. Preserve all UFF
terms, frozen-coordinate guarantees, topology and current final checks.

Only after that comparison succeeds on the existing snapshots and additional
seeds should a diagnostic whole-plan replay compare accepted runtime, retries,
energies and conformations. Extend to actually reached 20/40-unit cases after
that gate, rather than requesting larger plans that stop at early prefixes.
GFN-FF, production deadlines and local step recovery remain separate deferred
or planned work.

See [README.md](README.md) for reproduction and upstream implementation references;
[components.json](components.json) holds actual native counts and component times.
