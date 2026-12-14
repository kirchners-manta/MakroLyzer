# Guarded same-UFF solver follow-up — 14 December 2026

Standalone diagnostic research, authorized after the first snapshot experiment.
Production optimizer code, default settings, force-field terms and final
acceptance rules are unchanged. See `results.md` for measured outcomes and the
remaining validation gate.

## Reproduction and diagnosis

The original real beta-global-14 pre-UFF snapshot is the regression input. Its
upstream chemistry and growth are already captured; only one solve and the
normal native final pass are replayed. We do not trim the molecule into a state
that the actual pipeline never produces. The first unguarded reproduction had
bitwise-identical initial/intermediate/final coordinates to the previous failed
run and failed `--assert-valid` with final UFF nonconvergence.

Ranked hypotheses, declared before probes:

1. Relative-energy stopping can accept stalled progress with large forces.
   Setting `ftol=0` should make the solver continue.
2. Nearly straight bonded geometry makes energy/gradient evaluation problematic.
   Native preparation should move it away and avoid the failure.
3. The Python coordinate/gradient adapter or caches are wrong near the endpoint.
   Rebuilding the field and checking derivatives should distinguish this.

Observed: `ftol=0` reaches 500 iterations at the same problematic geometry and
still fails final UFF. The largest bonded angle approaches 179.99985 degrees.
A fresh force field gives the same energy and large gradient, ruling out stale
adapter state. Numerical energy derivatives on the six largest gradient
coordinates disagree with the analytic values even at 1e-8/1e-10-A steps; this
endpoint differs from the well-behaved initial gradient checks. The central atom
has raw analytic derivative about +1.56e6 kcal/mol/A on one axis, whereas the
small-step energy derivative tends toward about -333 kcal/mol/A. This diagnoses
a near-linearity-associated energy/gradient inconsistency in the installed UFF
evaluation. We have not isolated the individual native contribution responsible.
No force-field expression or gradient is changed by this experiment.

A 20-iteration native preparation, followed by 480 SciPy iterations, recovers
the 14-unit endpoint. Applying preparation to every input instead worsens the
mixed-local first resinol trial. Both findings motivate conditional recovery,
rather than an unconditional preparation policy.

## Candidate policy: `recover`

1. Run the existing free-coordinate L-BFGS-B prototype, with original budget,
   noise, parameters, interactions, and gtol/ftol settings.
2. Reject a nonfinite/failed solver endpoint or a claimed convergence whose
   free maximum gradient exceeds its requested `gtol=1e-4`. Iteration-capped
   intermediate endpoints remain eligible for the full native final check.
3. On rejection, retry from the original noisy input: up to 20 native iterations,
   then the remaining intermediate iteration budget with L-BFGS-B. Preparation
   never displaces a frozen atom. There is only one prepared recovery attempt.
4. If that recovery is rejected too, run the original-input native first-pass
   control. Apply the unchanged production unrestricted final UFF and validator.
5. If final acceptance fails before a native control has been tried, fall back
   once to that original-input native control and its final UFF/validation.
   Return failure honestly if that also fails. No failed geometry is exported.

The speculative attempt, preparation, recovery, native fallback and final
validation all contribute to recorded total time. Retries may exceed the original
single-attempt work budget, but are finite: at most one speculative solve, one
prepared solve and one original-input native control. Each final check retains
the production 1500-iteration limit per minimization and its existing strain
retry. This does not impose a production runtime deadline or guarantee speed.

Other policies are retained as scientific controls: `plain`, `strict`, `prep`,
`guarded` (direct native fallback), `hybrid` (unconditional preparation/guards),
and `strict-guarded` (a reachable final-failure path exercising the second guard).
They are diagnostic script options, not supported MakroLyzer input settings.

## Protocol and checks

Same six saved production snapshots and capture seed 0 as the parent study.
Native, unconditional hybrid and conditional recovery are each measured three
times per input, serially with one OpenBLAS/OMP thread and 90-second worker
deadlines. Timing repeats reuse the same input; they are not independent
success-rate samples. Native controls must match previous coordinates bitwise,
and each policy must reproduce its endpoint across timing repeats.

Total includes field setup, every policy attempt and normal final validation;
imports, derivative probes, geometry diagnostics and file writes are excluded.
Accepted-iterate tracing is off for measurements; `--trace` enables extra
diagnostic evaluations in the pilot runs. Preparation and selected intermediate
gradients are checked separately with the parent's derivative validator.

Executable checks retain exact frozen coordinates, topology, atom order and
input-copy semantics. The regression tests cover the original failure, prepared
recovery, original-input native fallback, local frozen coordinates and final
acceptance fallback through a real strict-stopping failure (no mocked optimizer
or invented graph). Failure/invalid geometry remains a recorded outcome.

## Reproduce from `polymer_analysis/`

Use the existing editable Python 3.12 builder/test environment. Set
`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLCONFIGDIR=/tmp/makro-optimizer-mpl
XDG_CACHE_HOME=/tmp/makro-optimizer-cache` for all timing jobs. Never overlap
timing jobs with tests/builds. Preserve existing outcomes; choose fresh output
names or copy scripts into another diagnostic directory for a changed protocol.

```bash
# This negative control must fail its assertion on the captured regression.
/tmp/makrolyzer-progress312/bin/python \
  ../.scratch/lignin-builder/performance/optimizer-profiling/guarded/experiment.py \
  ../.scratch/lignin-builder/performance/optimizer-profiling/beta-global/beta-global-n14-seed0.pkl \
  --policy plain --assert-valid --output /tmp/fresh-plain14.json

# Same input, guarded prepared recovery; this must pass final acceptance.
/tmp/makrolyzer-progress312/bin/python \
  ../.scratch/lignin-builder/performance/optimizer-profiling/guarded/experiment.py \
  ../.scratch/lignin-builder/performance/optimizer-profiling/beta-global/beta-global-n14-seed0.pkl \
  --policy recover --assert-valid --output /tmp/fresh-recovered14.json

/tmp/makrolyzer-progress312/bin/python \
  ../.scratch/lignin-builder/performance/optimizer-profiling/guarded/run.py --candidate recover
/tmp/makrolyzer-progress312/bin/python \
  ../.scratch/lignin-builder/performance/optimizer-profiling/guarded/summarize.py --candidate recover

# Run after timing, from polymer_analysis/ as required by the repository.
/tmp/makrolyzer-progress312/bin/python -m pytest \
  ../.scratch/lignin-builder/performance/optimizer-profiling/guarded/test_guarded_probe.py
```

Only load trusted pickles produced locally by `capture.py`. Native first-pass
controls here deliberately match the original isolated single minimization;
the full production strained-bond retry remains part of final UFF. These snapshot
experiments are not a production optimizer integration or full strand replay.

## References

- [SciPy 1.17 L-BFGS-B stopping rules](https://docs.scipy.org/doc/scipy-1.17.0/reference/optimize.minimize-lbfgsb.html):
  relative-energy and maximum projected-gradient criteria differ.
- [Upstream UFF torsion source](https://raw.githubusercontent.com/rdkit/rdkit/master/Code/ForceField/UFF/TorsionAngle.cpp):
  cross-product geometry explains why straight angles merit investigation, but
  this source is not proof of the exact native term responsible in this binary.
- [Parent measurement protocol](../README.md): original UFF/model references,
  captured chemistry, version hashes and initial derivative checks.
