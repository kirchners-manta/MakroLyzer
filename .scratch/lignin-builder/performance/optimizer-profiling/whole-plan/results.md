# Complete-strand validation — 14 December 2026

Follow-up: the [final-stage experiment](../final-stage/results.md) finds a better
native final policy. The original measurements below remain unchanged; current
next-gate planning is recorded in that report.

**Decision: retain the diagnostic prototype; do not integrate it into production
yet.** All 36 complete-plan jobs pass existing chemistry/geometry checks, but
total workload time improves only about **1.1%**. The guarded method speeds up
intermediate optimization and then spends much more time in final convergence
and recovery. The small aggregate difference is not a demonstrated reliable
overall speedup, especially with only three seeds and one timing per seed.

Production optimizer code, CLI/settings schemas and defaults are unchanged.
The next checkpoint should target final-stage convergence/recovery before
launching another larger-size sweep or introducing a supported solver backend.

## Protocol and implemented research adaptation

Three saved plans from public growth operations: branched H/G/S 8 units,
G-only beta-ether 14 units, and G-only mixed-linkage 16 units including the
difficult 15-unit resinol addition. Each plan is replayed with native/guarded
methods, global/local relaxation and seeds 0/1/2: **36 jobs, 18 matched pairs**.
Mixed placement is staged for both methods; the other families use full
placement. No topology search or candidate substitution is performed.

Every job permits two fresh-strand attempts, following production's seed stream
and later-attempt incoming torsion variation. Intermediate cap 500, native final
limit 1500 per minimization, with the original native strained-bond retry intact.
The parent enforces a uniform 90-second deadline across both attempts. Jobs run
serially with one OpenBLAS/OMP thread, without overlapping tests/builds. All jobs
complete before their deadlines; none is a censored timeout in this study.

The process-local backend hooks the actual resolved UFF boundary, including
internal placement trials. Seed and final optimization remain native. For
placement/growth, the existing SciPy free-coordinate prototype gets one
conditional native-prepared retry, a production-style 0.01-A noise retry after
15% bond strain, and a full original-input native fallback when needed. Native
final recovery uses the last complete pre-growth product and its actual
seed/budget/movable IDs. It can fail because earlier geometry already differs;
normal fresh-strand retry then applies.

Unlike the snapshot experiment, a full unrestricted final pass is not appended
to every intermediate call. Intermediate endpoints are deliberately uncertified
warm starts, including native intermediate fallbacks. This ensures accepted
guarded structures obtain convergence from an actual unrestricted native final
pass; it can also add a conditional resinol refinement pass. All of these costs
are included. This measures a conservative complete policy rather than an
isolated numerical-method swap. [README.md](README.md) records the exact policy.

## Complete outcomes, including failed attempts

All six native groups and all six guarded groups accept **3/3 jobs**. Native
needs **18 strand attempts** for 18 structures. Guarded needs **23 attempts**,
including five failed attempts before a later success:

- Beta-ether 14, seed 0, both global and local.
- Mixed 16, global seeds 1 and 2, local seed 2.

All five failed attempts report final native nonconvergence. The guarded method
also makes 43 prepared trials, 31 intermediate native fallbacks and seven final
growth/final recovery operations. These are nested work, not extra accepted
structures. Two guarded optimizer calls invoke the larger-noise strain retry.
Outer call counts are 497 native and 727 guarded; they are not exhaustive counts
of numerical minimizations. Full nested effort is in the per-job sidecars.

| Work measure across all declared jobs | Native | Guarded |
|---|---:|---:|
| Accepted complete structures | 18 | 18 |
| Strand attempts, including failed attempts | 18 | 23 |
| Total process wall time (s) | 419.566 | 414.821 |
| Total replay/validation time (s) | 405.609 | 400.700 |
| Placement stage time (s) | 112.256 | 75.689 |
| Growth relaxation stage time (s) | 190.358 | 92.048 |
| Final stage, including native recovery (s) | 89.520 | 216.231 |

Intermediate placement+growth work decreases from **302.615 to 167.736 s**,
about 45%. Final-stage work rises by a factor of **2.4**, offsetting almost all
that saving. Stage sums exclude Python work around optimizer calls, input/replay
validation, imports and artifact I/O; job totals retain those costs. Final stage
time includes native growth replay inside final recovery as well as native final
minimization. It is not a standalone BFGS-versus-gradient component profile.

The median matched guarded/native wall ratio is 0.805, but this hides expensive
retry outliers. Individual ratios range from 0.499 to 1.796: about half the native
time in one case and almost 80% slower in another. All-work totals are therefore
the primary practical comparison, rather than a favorable median alone.

## Breakdown by family and relaxation

Each value below is total process wall seconds across three seeds, including
every failed attempt and successful recovery. All rows accept all three jobs.

| Family | Relaxation | Native total | Guarded total | Observed time change |
|---|---|---:|---:|---:|
| Branched 8 | global | 12.678 | 10.125 | 20.1% lower |
| Branched 8 | local | 12.737 | 10.524 | 17.4% lower |
| Beta-ether 14 | global | 64.651 | 58.086 | 10.2% lower |
| Beta-ether 14 | local | 61.388 | 61.088 | 0.5% lower |
| Mixed 16 | global | 130.277 | 143.360 | 10.0% higher |
| Mixed 16 | local | 137.835 | 131.639 | 4.5% lower |

For example, beta-global seed 0 costs 34.88 s guarded versus 19.43 s native
after a failed guarded first attempt. Seeds 1 and 2 are much faster guarded, so
the three-seed total still improves. Mixed-global has two costly guarded retries
and becomes slower in aggregate. Passing final geometry does not itself establish
an efficient or reliable first-attempt construction strategy.

![All attempted work and strand attempts](comparison.png)

## Chemistry, coordinates and scientific limits

Every accepted result passes native-plan topology/atom mapping and the existing
finite-coordinate, UFF-relative bond and severe-clash checks. Guarded successes
retain converged unrestricted native final records with a 1500-iteration ceiling.
The backend asserts exact frozen coordinates through both noise amplitudes,
prepared attempts and native intermediate fallback, and preserves input graph
and file data. Native source and input hashes are verified during analysis.

Accepted conformations differ substantially on some pairs: maximum atom-matched
aligned RMSD is **11.42 A** and maximum relative radius-of-gyration difference is
**37.1%**. Guarded-minus-native final UFF energies span **-64.19 to +58.28
kcal/mol**. These compare generated conformations of identical topology and base
seed, sometimes after different numbers of attempts. They are not experimental
accuracy errors, and the same final acceptance criteria do not prove sampling
or conformation equivalence. Rg is unweighted over all explicit atoms.

The plans are synthetic, reach at most 16 units and cover selected motif/branch
workflows. Three seeds and one timing per seed do not establish population
success rates, statistical significance of a 1.1% difference, a large-N crossover,
or performance on the user's missing failing archive. No guarded 20/40/140-unit
successful build has been measured. No absolute large-job projection is made.

The adapter's five focused tests passed before timing, including normal staged
placement/local freezing, invalid-plan rejection and bounded final recovery.
After timing, **136 tests passed in 91.82 s**: 126 existing relaxation/placement/
native-plan tests, five snapshot-guard tests and five whole-replay adapter tests.
The 14 expected warnings cover short intermediate caps and the intentional
nonconvergence regressions. See [verification.log](verification.log). Production
Python source was not changed; the historical full 1513-test suite was not rerun.

## Next checkpoint, proposed

Follow-up assessment (2026-12-14): all five failed first attempts pass the
existing bond/clash checks at their first final endpoint (maximum relative bond
error 3.06–3.59%, no severe clashes). Their recorded failure is native
nonconvergence. This makes bounded continuation worth testing, but does not
establish that forces are small or that the optimizer is close to convergence.
Capture both pre-final and rejected final endpoints and check actual residual
forces/gradient consistency before choosing recovery.

Compare three controlled paths: the existing native final procedure; bounded
native continuation from the already relaxed endpoint without restarting from
growth or adding fresh noise; and unrestricted L-BFGS-B polishing followed by
the unchanged native final certificate. Preserve force-field terms and final
tolerances, count every extra evaluation/pass, then rerun the declared whole
plans. Native continuation and final polishing are proposals, not implemented
behavior. [RDKit controls](https://www.rdkit.org/docs/source/rdkit.ForceField.rdForceField.html)
and [SciPy stopping rules](https://docs.scipy.org/doc/scipy-1.17.0/reference/optimize.minimize-lbfgsb.html)
differ; a SciPy success flag alone cannot replace native final acceptance.

Capture exact pre-final states from the five failed first attempts, paired with
successful native controls. Separate native final minimization, strain retry and
the extra growth/final recovery work, checking gradients/near-linear geometry
at those actual inputs before attributing the cost to a particular native routine.

Then test whether an additional guarded final-stage preparation can reduce the
native final workload and whole-strand retry count while retaining the complete
native final certificate and unchanged acceptance. Count every preparation,
failed pass and fallback in total accepted-build cost. Repeat these same declared
cases before extending to actually reached 20/40-unit states. This final-stage
experiment and any production solver integration are **not implemented** here.

[Protocol/code](README.md), [job outcomes](runs.csv), [group totals](groups.csv),
[matched energies/conformations](pairs.csv), [manifest](manifest.json),
[analysis provenance](analysis-provenance.json) and [machine-readable verdict](verdict.json)
preserve the complete evidence. The smoke check and preparation error log are
separate from the 36 declared outcomes.
