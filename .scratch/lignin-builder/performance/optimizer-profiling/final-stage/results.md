# Final-stage experiment — 14 December 2026

**A useful improvement is now measured on the declared small-strand workload.**
The best diagnostic variant combines the existing guarded intermediate solver
with one uninterrupted native final pass allowing up to 3000 iterations. All 18
candidate jobs pass on their first attempt. Total process time is **233.157 s
versus 371.376 s for native controls: 37.2% less time, approximately 1.59× faster**.
Force/energy tolerances, UFF parameters and chemistry/geometry acceptance are
unchanged. The final iteration ceiling increases; the pass still stops when it
converges. Production optimizer code/defaults are unchanged.

This is evidence for further validation at actually reached 20/40-unit states,
not a 140-unit runtime claim or production rollout. The workload covers synthetic
8–16-unit plans, three seeds and two relaxation modes in one environment.

## Capturing the actual failures

Replay all five failed first attempts from the preceding guarded whole-plan
study and their five matched native successes. Capture the pre-final input and
the first native endpoint before old recovery/retry work. Every preceding
optimizer record reproduces numerically after stripping only timings; the
original final validation also reproduces. The selected live native field is
retained briefly to save its actual endpoint gradient.

The five rejected endpoints pass bond/clash checks but have maximum raw gradients
of about **0.151–1.011 kcal/mol/A**, compared with **0.00144–0.00429** for native
successes. These are not just tiny tolerance misses. All 20 pre/post derivative
checks pass; worst scaled error is 5.22e-6. The earlier extreme-gradient,
nearly-linear snapshot problem is not reproduced at these captured endpoints.

An important control: simply rebuilding UFF at an endpoint changes energy by up
to 0.00433 kcal/mol and a gradient component by up to 0.000485 kcal/mol/A. For
controlled continuation, reconstruct the field at its original selected noise
trial's setup coordinates and then install endpoint coordinates without
rebuilding contributions or adding noise. Original energy/gradient match within
1e-8. BFGS optimizer history is not retained by this reconstruction.

## Fifty controlled final-state measurements

All ten inputs are tested with four initially declared methods, then one
equal-budget control. Each is a fresh, serial, single-thread measurement with a
60-second subprocess deadline; all finish. These are targeted inputs and timing
measurements, not independent samples of a success probability.

| Method | Rescued guarded failures | Successful native controls retained |
|---|---:|---:|
| Original native final, ceiling 1500 | 0/5 | 5/5 |
| Additional restarted native pass, ceiling 500 | 0/5 | 5/5 |
| Additional restarted native pass, ceiling 1500 | 3/5 | 5/5 |
| L-BFGS-B preparation 1500 + original native final 1500 | 0/5 | 5/5 |
| One uninterrupted native final, ceiling 3000 | **5/5** | **5/5** |

Continuation costs are incremental to the native final already spent. The tested
polishing setup adds work without rescuing the failures; longer polishing or
another numerical parameterization was not tested.

The uninterrupted control is important: it uses the same 3000-iteration ceiling
as two 1500 passes, with the original noisy input, potential and tolerances.
It succeeds where restarted continuation fails, including both beta cases.
Successful captured native controls retain coordinates bitwise under the higher
ceiling. This supports preserving useful numerical optimizer state across the
later iterations; it does not isolate a particular internal BFGS operation.
See [micro-summary.csv](micro-summary.csv) and [diagnostics.json](diagnostics.json).

## Complete builds: restarted continuation

First repeat the declared 36-job protocol with the 1500 restarted continuation:
three plans (branched H/G/S 8, G-only beta 14 and mixed 16), seeds 0/1/2, global/local,
native/guarded. Cap 500, first native final 1500, one conditional continuation 1500,
then old growth/final recovery if needed; two fresh-strand attempts, 90-second
supervised worker deadline. All jobs pass with no timeouts.

Fresh native controls use **371.376 s and 18 attempts**. The guarded continuation
variant uses **291.330 s and 20 attempts**: 21.6% lower wall time. It rescues the
mixed failures but leaves the two beta failures/retries. This is better than the
previous approximately 1% result, but remains uneven by family. Its detailed
tables and plots are retained in [whole-results/](whole-results/table.md).

## Complete builds: uninterrupted native final

Run 18 further guarded jobs with a single native final ceiling of 3000, sharing
the just-measured 18 native controls explicitly. This checkpoint therefore runs
**54 distinct timed complete-build jobs**, not 72 independent jobs. All source,
plan and software hashes are recorded. Each candidate retains exactly the old
guarded placement/growth path, cap 500, seed stream and native acceptance. Only
the first native final ceiling changes. Old recovery limits remain 500/1500;
a focused regression verifies they are not silently doubled.

All 18 candidate structures pass on their **first attempt**, without final
growth/recovery or another strand attempt. Each final is a single converged
unrestricted native minimization. Controls also converge in one final native
pass within 1500. No geometry failure or timeout is omitted from the totals.
All fresh native control coordinates match the previous study bitwise.

| Family | Relaxation | Native total process (s) | Candidate total process (s) | Time reduction |
|---|---|---:|---:|---:|
| Branched 8 | global | 12.477 | 10.073 | 19.3% |
| Branched 8 | local | 11.875 | 10.123 | 14.8% |
| Beta 14 | global | 56.406 | 35.693 | 36.7% |
| Beta 14 | local | 54.199 | 40.657 | 25.0% |
| Mixed 16 | global | 115.251 | 68.809 | 40.3% |
| Mixed 16 | local | 121.169 | 67.804 | 44.0% |
| **All declared cases** | | **371.376** | **233.157** | **37.2%** |

Each family/mode total contains three seeds and all attempted work. Worker,
wrapper import and diagnostic I/O costs are included. Replay/validation alone
totals 351.849 s native and 213.690 s candidate. Stage totals are:

| Stage | Native (s) | Candidate (s) |
|---|---:|---:|
| Placement | 97.937 | 46.281 |
| Growth relaxation | 163.458 | 59.976 |
| Final relaxation | 78.936 | 96.404 |

The larger final ceiling costs some additional final work but avoids the failed
final recovery and complete-strand retries that previously erased intermediate
savings. The candidate still makes 33 prepared intermediate trials and 23 native
intermediate fallbacks; those costs are included. It is not simply a larger
final budget applied to an otherwise unchanged native growth solver.

![All attempted work and first-attempt completion](single-results/comparison.png)

Use the fresh/shared controls for the percentages above. Their total differs
from the earlier 419.566 s study; cross-study clock differences are not solver
speedups. Three seeds and one timing per seed do not give a statistical confidence
interval or a guarantee for other topologies, lengths or software versions.

## Scientific checks and verification

All accepted results retain exact topology/atom mapping and pass unchanged
finite-coordinate, UFF-relative bond and severe-clash validation. Native final
forceTol 1e-4/energyTol 1e-6 and the standard force-field parameters are unchanged.
Intermediate frozen coordinates, input isolation and both noise paths remain
checked by the existing guarded backend. Field reconstruction and original
gradients, a real failed continuation, uninterrupted recovery of the captured
beta failure, scope restoration and actual builder budgets have dedicated tests.

**142 combined regression tests pass in 98.28 s** after the timing work. One
additional targeted recovery-budget test passes in 1.42 s: **143 unique tests
passed across the two invocations**. Expected warnings come from deliberately
failed convergence and short intermediate caps. Logs:
[verification.log](verification.log), [budget-verification.log](budget-verification.log).
Syntax compilation and `git diff --check` pass. The historical full 1513-test
suite was not rerun because production solver source is unchanged.

Same chemistry and native acceptance do not establish conformation equivalence.
Across the uninterrupted-policy pairs, maximum Rg difference is **53.3%**,
aligned RMSD **10.17 A**, and candidate-minus-native energy spans **-64.19 to
+41.44 kcal/mol**. These compare generated conformations, not experimental
accuracy errors. Rg is unweighted over explicit atoms; all values are in
[single-results/pairs.csv](single-results/pairs.csv).

## Decision and next gate

The uninterrupted final policy is the promising candidate. Keep it as research
code while validating actually reached 20/40-unit states with bounded serial
replays, topology checks, conformation reporting and total accepted-build work.
For new larger cases, compare against native controls with the same 3000 final
ceiling so that a newly inadequate 1500 native ceiling cannot bias the comparison.
Retain the original native control where useful to show budget sensitivity.

No production solver setting/default changed. No guarded 20/40/140-unit success,
large-N crossover, target-case fix or absolute large-job runtime is measured here.
The user's actual failing archive remains unavailable. GFN-FF remains deferred.

[README.md](README.md) contains exact policies and reproduction commands.
[single-results/manifest.json](single-results/manifest.json) records reused
controls, versions, all jobs and source hashes; immutable source snapshots retain
the corresponding test versions after later tests are added.
