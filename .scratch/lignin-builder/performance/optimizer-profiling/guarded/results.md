# Conditional solver recovery — 14 December 2026

**The captured premature-stopping failure is resolved in the diagnostic
prototype.** Conditional recovery passes final acceptance on all six saved
inputs, including the original failing beta-global-14 case. On the five inputs
where the native control also passes, measured total time improves by about
**12–24%**, including all attempted solves and final native UFF/validation.

The next evidence gate is multi-seed whole-plan replay using a diagnostic backend.
Production optimizer code and defaults remain unchanged. These are endpoint
experiments on one capture seed, not a measured large-strand speedup or an
independent estimate of geometry success probability.

## Diagnosis

`experiment.py ... --policy plain --assert-valid` reproduces the original final
UFF nonconvergence with bitwise-identical initial/intermediate/final coordinates.
Only the UFF call and subsequent native final pass are replayed; the molecule is
not trimmed into a state that the actual builder never produces.

The alternative stops after 89 iterations on relative-energy reduction while
the maximum raw gradient is about 1.56e6 kcal/mol/A. The largest bonded angle
approaches 179.99985 degrees (initially 179.88529). Rebuilding the field gives
the same energy/gradient, ruling out stale Python adapter state. On the six
largest-gradient coordinates, numerical energy derivatives disagree with the
reported gradient at the failing endpoint. For example, an analytic derivative
of about +1.56e6 corresponds to numerical derivatives approaching -333 kcal/mol/A
at 1e-8/1e-10-A steps. This is different from the well-behaved initial gradient
checks: the solver has entered a numerically problematic nearly linear geometry.
The exact native contribution causing the inconsistency has not been isolated.

Changing only `ftol` to zero makes it continue to 500 iterations at the bad
geometry, and final UFF still fails. A 20-iteration native preparation followed
by 480 alternative iterations moves away from that state and passes final checks.
However, applying preparation unconditionally harms the mixed-local first resinol
trial; its fallback returns the same rejected native control. That variant is
retained as a failed experimental control, not selected for use.

See [endpoint-probes.json](endpoint-probes.json), the red reproduction and pilot
JSON/logs for the measurements. The parent's initial derivative checks remain
valid for their initial points; they did not establish smoothness everywhere
along the optimizer trajectory.

## Guarded policy tested

Run the inexpensive alternative first with unchanged UFF, analytic gradients and
movable coordinates. If it reports a failed/nonfinite result, or claims success
without satisfying its requested maximum-gradient tolerance, reject that endpoint
and retry from the original noisy input with native preparation plus the
remaining alternative iteration budget. Only the original beta-global-14 input
needs that prepared recovery in these six comparisons.

A rejected prepared attempt falls back to the original-input native first pass.
A failed final acceptance test also triggers that fallback if it has not already
been attempted. This is bounded recovery: at most one speculative solve, one
prepared solve and one native control, with the usual native final pass/checks.
Every attempted path contributes to total cost. No failed endpoint is accepted
because a solver's status says it converged.

Forcing direct native fallback on the original regression also succeeds, but
costs about 8.85 s in the traced pilot; conditional preparation avoids much of
that extra work. The native fallback is retained as a safety path rather than
being assumed free or universally faster. Unchanged final UFF includes its normal
1500-iteration ceiling per minimization and existing strained-bond retry.

## Controlled comparison

54 uninstrumented timing measurements: six inputs × three repeats × native,
unconditional preparation and conditional recovery. Native controls are reused
between the two candidate comparisons. Each policy's endpoints repeat bitwise;
native controls also match the preceding study bitwise. No timing overlaps
tests/builds; no worker hits its 90-second deadline. Trace callbacks are disabled
for these timing measurements. The four traced reproduction/pilot outcomes are
separate diagnostic runs.

Medians in seconds, including field setup, every policy attempt and native final
optimization/validation. Imports, derivative probes and artifact writes are
excluded. Timing repeats reuse the same input and do not add independent seeds.

| Snapshot | Native total | Conditional recovery total | Native/candidate final valid | Prepared recovery used |
|---|---:|---:|---|---|
| Beta global, 10 units | 3.286 | 2.579 | yes / yes | no |
| Beta global, 14 units | 8.218 | 6.405 | yes / yes | yes |
| Beta local, 10 units | 3.091 | 2.336 | yes / yes | no |
| Beta local, 14 units | 8.713 | 6.652 | yes / yes | no |
| Mixed global, 15 units | 8.117 | 7.156 | yes / yes | no |
| Mixed local, 15 units | 0.650 | 6.826 | **no** / yes | no |

The mixed-local native control's short time is failure, not a successful speedup.
It is the first resinol placement candidate, not the winning placement or a full
strand replay. The actual production placement stage can evaluate other trials.

![Total snapshot costs, including final UFF](recover-comparison.png)

## Verification and scientific limits

All six selected intermediate endpoints and the actual preparation point used
for recovery pass the derivative validator (24 coordinates and four directions
per point; worst scaled error 2.89e-6). Exact frozen coordinates, atom order,
topology, finite endpoints, input-copy semantics and repeatability are checked.
See [phase-gradient checks](recover-phase-gradient-checks.json).

Five dedicated regression tests cover the original failure, conditional prepared
recovery, direct original-input native fallback, local fixed coordinates and the
post-final-acceptance fallback. The last uses the real strict-stopping failure
path, not a mocked failure or invented molecular state. It confirms both the
native intermediate and final fallback coordinates match the original control
bitwise and that failed attempts/recovery are included in time. The combined
test result is recorded in [verification.log](verification.log).

Combined verification: **131 tests passed in 89.24 s**, run from
`polymer_analysis/`: the five diagnostic regression tests plus the 126 existing
local-relaxation, staged-placement and native-plan tests. The 13 warnings are
expected: one from the reproduced failed final pass and 12 from short placement
screens. Python syntax compilation and `git diff --check` pass. The full suite
was not rerun because production optimizer code did not change.

These tests do not establish conformational equivalence. Among the five paired
passing endpoints, aligned RMSD reaches 2.76 A; the local 14-unit pair differs by
4.37 kcal/mol in final UFF energy and 3.3% in radius of gyration. The recovered
global 14-unit pair differs by 0.73 A aligned RMSD and about -0.67 kcal/mol in
energy. Same chemistry and final checks do not prove experimental accuracy.

The single capture seed and six intermediates cannot establish behavior across
whole growth histories, retries, branching or other linkages. No conditional
prototype strand build, 20/40-unit successful replay, large-N crossover or
140-unit timing has been measured. Recovery may add cost on other inputs.

## Next checkpoint

Proceed to a bounded, serial, multi-seed whole-plan experiment in the diagnostic
harness, preserving production defaults and full native final acceptance.
Measure total accepted runtime and all failures/retries; include real internal
connector optimizations, exact topology checks, intermediate recovery, energies
and conformations. Carry over the captured regression and both fallback tests.
Only then consider an opt-in production backend and actually reached 20/40-unit
benchmarks. No production integration is justified by these snapshots alone.

[README.md](README.md) contains the detailed policy, reproduction commands and
upstream references. [CSV](recover-summary.csv) and [provenance](recover-provenance.json)
preserve the numeric outcomes, versions and script checksums. The parent's
source/version hashes remain the production-code provenance for these controls.
