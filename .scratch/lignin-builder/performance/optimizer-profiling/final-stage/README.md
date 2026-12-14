# Final-stage convergence checkpoint — 14 December 2026

Standalone diagnostic research following the [whole-plan comparison](../whole-plan/results.md).
No production Python solver, defaults, input schema or final tolerances change.
See `results.md` for the outcome and decision.

## Actual inputs and diagnosis

Replay the first attempts of the five guarded jobs that failed native final
convergence, plus their five matched successful native controls. Preserve the
exact pre-final graph, original final noise seed/budget and first native endpoint.
Do not run the old final recovery or another strand attempt while capturing.

Every preceding optimizer record must match the original run after removing
only timings, and the original final validation must reproduce. Pickles retain
the full graph; NPZ files retain the gradient from the actual selected native
field, held alive briefly through a process-local field-constructor observer.
Only trusted locally created diagnostic pickles may be loaded.

Raw maximum endpoint gradients are about 0.151–1.011 kcal/mol/A for the five
failures, versus 0.00144–0.00429 for successful controls. They are not merely tiny
threshold misses, and they do not have the earlier extreme-gradient signature.
All 20 pre/post derivative checks pass using the original selected field.

Building a fresh UFF directly at an endpoint changes energy by up to 0.00433
kcal/mol and a gradient component by up to 0.000485 kcal/mol/A. Thus ordinary
field rebuilding is not assumed to be exact continuation. For controlled native
continuation, reconstruct UFF at the original selected noise trial's setup
coordinates, install the saved endpoint in its conformer and initialize its
distance cache without rebuilding contributions. This preserves the interaction
set: original energy and captured gradients must match within 1e-8. It adds no
new noise. A selected production 0.01-A strain retry is handled explicitly.
The BFGS optimizer history is not persisted; the coordinates and potential are.

## Controlled comparison

Forty serial, single-thread, fresh-process measurements: all ten inputs × four
methods, one timing each, 60-second subprocess deadlines:

1. Original native final from the exact pre-final graph/noise, 1500 iterations.
   Endpoints must reproduce the captures bitwise.
2. One extra native pass of at most 500 iterations from the rejected endpoint,
   preserving its original field and applying no new noise.
3. The same continuation with a 1500-iteration ceiling.
4. All-atom L-BFGS-B preparation (1500 iterations), then the original native
   1500-iteration final and existing geometry validator. The alternative uses
   the original noisy final input and the previous gtol/ftol settings, with at
   most one conditional prepared retry. Quality-first selection precedes native
   certification. Native's normal initialization/noise remains unchanged here.

Continuation times are **additional** costs: the first native final has already
been spent. They are not directly comparable to a whole final procedure without
adding that cost. On controls that already converged, the whole policy will skip
continuation; the microbenchmark still applies it as a numerical control.

The 500 extension rescues 0/5 failed inputs. The 1500 extension rescues 3/5 (all
three mixed cases); both beta cases remain failed. This polishing setup rescues
0/5. All successful native controls remain valid under every method. A longer
polishing budget or a different numerical parameterization was not tested.

## Whole-plan validation

The first whole-plan experiment below tests restarted continuation. After its
two unresolved beta cases, an equal-budget control tests **one uninterrupted
3000-iteration native call** against 1500+1500 restarted calls on all ten inputs.
It rescues all five failures and preserves successful native control coordinates
bitwise. This keeps the original noisy input, UFF interactions and stopping
tolerances, while avoiding a numerical optimizer reset halfway through.

The best policy is then checked with 18 additional guarded whole-plan jobs,
sharing the same 18 freshly measured native controls explicitly. Thus this
checkpoint executes 54 distinct timed complete-build jobs, not 72 independent
jobs. The native controls already converge in one final pass within 1500; the
candidate's first native final may run to 3000, stopping normally when converged.
Recovery retains its old 500-growth/1500-final limits. All 18 candidate jobs
succeed on their first attempt, with no final recovery. Total process time is
371.376s native versus 233.157s candidate in the declared 8–16-unit workload.
No production setting/default is changed; larger-strand validation remains open.

Select the 1500 continuation for a complete-build experiment because its three
observed rescues may avoid expensive strand restarts. Its extra cost on the two
unresolved inputs must also count. No molecule-family-specific selection rule.

Reuse the existing whole-plan supervisor/worker and guarded growth backend.
Only final handling changes: after a finite native endpoint fails convergence
while passing bond/clash checks, try **one** original-field native continuation
of up to 1500 iterations. Accept only native convergence plus the unchanged
geometry validator. If it fails, run the old bounded growth/final recovery and
then the same fresh-strand retry loop. Every extra pass contributes to time.

Repeat all 36 jobs, including fresh native controls: branched8, beta 14, mixed 16;
seeds 0/1/2; global/local; two methods. Same cap 500, initial final 1500, two attempts
and uniform90s deadline across the complete job. Mixed placement remains staged;
others use full placement. Plans are exact copies of the previous inputs.
Native controls must retain previous coordinates bitwise. No topology search,
candidate substitution or production backend integration occurs.

`replay_final.py` redirects the old supervisor to its wrapper only within the
diagnostic process; it never edits the reused script. Matrix-level process time
includes wrapper imports as well as worker/startup/diagnostic writes. The old
supervisor's narrower timer is retained separately. Compare against the fresh
controls, rather than treating small cross-study timing differences as speedups.

All jobs run serially with one OpenBLAS/OMP thread and no overlapping tests/builds.
Source/plan hashes and package versions are pinned before timing. JSON sidecars
record first final diagnostics, continuation cost/acceptance and old recovery.
NPZ outputs contain only accepted final coordinates. No failed XYZ is exported.

## Reproduce from `polymer_analysis/`

Use the existing editable Python 3.12 builder/test environment. Set
`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR=/tmp/makro-optimizer-mpl
XDG_CACHE_HOME=/tmp/makro-optimizer-cache` for timing commands.

```bash
/tmp/makrolyzer-progress312/bin/python \
  ../.scratch/lignin-builder/performance/optimizer-profiling/final-stage/run_capture.py
/tmp/makrolyzer-progress312/bin/python \
  ../.scratch/lignin-builder/performance/optimizer-profiling/final-stage/diagnose.py
/tmp/makrolyzer-progress312/bin/python \
  ../.scratch/lignin-builder/performance/optimizer-profiling/final-stage/run_micro.py
/tmp/makrolyzer-progress312/bin/python \
  ../.scratch/lignin-builder/performance/optimizer-profiling/final-stage/run_whole.py
/tmp/makrolyzer-progress312/bin/python \
  ../.scratch/lignin-builder/performance/optimizer-profiling/final-stage/analyze_whole.py

# Run separately from timing:
/tmp/makrolyzer-progress312/bin/python -m pytest \
  ../.scratch/lignin-builder/performance/optimizer-profiling/final-stage/test_final_methods.py
```

Existing measurements are preserved. Changed protocols require fresh output
names/directories. Capture pickles, native gradients, derivative diagnostics,
micro JSON/NPZ/logs and the full `whole-results/` bundle retain the evidence.
The initial failed fresh-field equality assertion is retained as a diagnostic
finding, not suppressed or counted as a measured solver failure.

`run_history.py` reproduces the ten equal-budget controls. `run_single.py` and
`analyze_single.py` handle the 18 additional uninterrupted-final jobs and their
shared controls in `single-results/`. Uninterrupted-policy source snapshots are
saved by SHA-256; the earlier four-test version is also preserved for the
continuation study. Analysis can verify those immutable snapshots after later
tests are added. Initial `.source_sha256` pins still describe the code used for
the corresponding timed study, not whatever test file exists afterward.

## References

- [RDKit force-field API](https://www.rdkit.org/docs/source/rdkit.ForceField.rdForceField.html):
  native minimization/gradient methods; forceTol 1e-4 and energyTol 1e-6 remain
  unchanged. Raw gradient maxima are not assumed equal to that stopping metric.
- [SciPy L-BFGS-B](https://docs.scipy.org/doc/scipy-1.17.0/reference/optimize.minimize-lbfgsb.html):
  distinct stopping rules; its success flag cannot certify native final acceptance.
- [Previous protocols and UFF literature](../README.md): original model and
  optimizer context, version/source pinning and fidelity limits.
