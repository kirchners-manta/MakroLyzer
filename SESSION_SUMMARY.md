# Session summary

Updated: 2026-12-14. Final-stage experiment completed; all jobs ended.
Production optimizer source/defaults unchanged. A promising diagnostic policy
now shows a measured small-strand benefit; larger validation is next. Benchmarks paused for budget. Checkpoint branch: `checkpoint/lignin-optimization-2026-12-14`; selected research sources/results/fixtures intentionally tracked under `.scratch/` (see its optimizer-profiling/CHECKPOINT.md). Checkpoint recheck: 143 tests passed in 99.00 s (15 expected warnings).

## Current worktree and results

Earlier uncommitted local relaxation, staged placement and intermediate caps
remain implemented. Experimental solver remains outside the installed package.
[Final-stage report/data/plots](.scratch/lignin-builder/performance/optimizer-profiling/final-stage/results.md),
[exact protocol/tools](.scratch/lignin-builder/performance/optimizer-profiling/final-stage/README.md).

Ten exact pre/post pairs reproduce five failed guarded first attempts and matched
native successes. Original traces/outcomes reproduce. All 20 original-field
pre/post derivative checks pass (worst scaled error 5.22e-6). Rebuilding UFF at an
endpoint changes energy/gradients slightly; controlled continuation reconstructs
the field at original setup coordinates, then installs the endpoint. Captured
energy/gradient match within 1e-8; no new noise. Optimizer history is reset.

Fifty controlled measurements on those ten inputs: native 1500 rescues 0/5 failures;
extra restarted native 500 rescues 0/5; extra 1500 rescues 3/5; tested L-BFGS-B 1500
polishing+native rescues 0/5. Equal-budget control of ONE uninterrupted native 3000
rescues 5/5, retaining successful native-control coordinates bitwise. This supports
preserving numerical optimizer information rather than restarting halfway.
ForceTol 1e-4 / energyTol 1e-6 and UFF parameters are unchanged; the ceiling increases.

Whole builds: first 36 jobs test restarted continuation with fresh native controls,
then 18 further guarded jobs test uninterrupted 3000, explicitly sharing 18 controls.
54 distinct timed jobs total. Cases: branched H/G/S 8, G-only beta 14 and mixed 16;
seeds 0/1/2, global/local, cap 500, two attempts, 90 s supervised worker deadlines.
All complete. Continued variant uses 20 attempts and 291.330s versus 18 native
attempts / 371.376s. Best uninterrupted variant uses 18 first-attempt successes,
233.157 s: 37.2% less wall time, about 1.59x faster on this declared workload.
Replay totals 351.849→213.690s. No final recovery needed; fallback limits stay 500/1500.
All fresh native coordinates match earlier controls bitwise; source snapshots
preserve exact measured test/code versions. Compare fresh/shared controls, not
older 419.566s timings. Full source/plan/version hashes and nested work are saved.

Final shapes differ (up to 53.3% Rg, 10.17 A RMSD; energy differences -64.19 to +41.44
kcal/mol). These are conformation differences, not experimentally measured error.
No sampling/accuracy equivalence claim.

## Verification and next checkpoint

142 combined tests pass in 98.28 s, plus one targeted recovery-budget regression
in 1.42 s: 143 unique tests passed, expected warnings only. Syntax and diff checks
pass. Historical full 1513 suite was not rerun; production solver code unchanged.

Next: bounded serial validation of actually reached 20/40-unit states, using equal
3000 native final ceilings for native and guarded controls, tracking all work,
acceptance, energies and conformations before production integration. No guarded
20/40/140-unit success or large-N crossover measured. All old absolute large-job
projections remain withdrawn; user's failing archive missing; GFN-FF deferred.
[Local plan](.scratch/lignin-builder/local-geometry-plan.md),
[agreed plan](.scratch/lignin-builder/automatic-builder-plan.md),
[module guide](polymer_analysis/src/MakroLyzer/builder_modules/LIGNIN_MODULES.md)
updated. Environment: /tmp/makrolyzer-progress312; Python 3.12.13 / RDKit 2026.9.1 / SciPy 1.17.1.

## References retained

[RDKit API](https://www.rdkit.org/docs/source/rdkit.ForceField.rdForceField.html)
(native controls), [SciPy](https://docs.scipy.org/doc/scipy-1.17.0/reference/optimize.minimize-lbfgsb.html)
(stopping rules), [Rappé](https://doi.org/10.1021/ja00051a040) (UFF),
[Spicher/Grimme](https://doi.org/10.1002/anie.202004239) (deferred GFN-FF),
[Zinovyev2018](https://doi.org/10.3390/molecules23092223) (MWL masses),
[Ralph2019](https://doi.org/10.1016/j.copbio.2019.02.019) (motifs),
[Ralph Fig.5](https://research.fs.usda.gov/download/treesearch/22070.pdf#page=9)
(dibenzodioxocin). Linked protocols retain BFGS source and further references.
