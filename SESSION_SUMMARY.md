# Session summary

Updated: 2026-12-11. Goal: expose lignin builder progress and investigate long runs.

## Implemented live status (uncommitted)

CLI lignin builds now enable flushed stderr status automatically. Python opts in
with `LigninBuilder(..., progress=True).run()`; default library calls stay quiet.
New `lignin/progress.py` scopes a reporter and 30-second heartbeat to each run;
cleanup covers success and exceptions. Native code holding the GIL can delay
heartbeats. Updates describe validation, search proposals/budgets/best fit,
candidate/strand/size/retry, growth steps, placement/UFF stages, acceptance,
output and final status. Shared `globalHelpers.optimization_observer()` observes
UFF independently of retry traces, including explicit/legacy recipes.

After three measured growth steps, recent seconds per added unit extrapolate
remaining growth only. Display explicitly says later steps may be slower and
excludes final UFF/retries. This is uncalibrated, not a whole-run ETA. Samples
reset per strand attempt. No chemistry, seeds, budgets or archive fields change.
Legacy step generators are materialized before progress counting. Already
running jobs cannot acquire the updates.

Verification: 164 focused tests passed on Python 3.12.13/RDKit 2026.09.1;
new tests cover identical seeded results with/without status, normal search,
topology-only/archive paths, failure/retry reporting, heartbeat and context
cleanup. Full suite: 1454 passed in 502.37 s. Final five reporting tests also passed
after refining normal-search effort updates.
Installed editable `.[test,builder]` offline in `/tmp/makrolyzer-progress312`
(using existing Makro environment dependencies). Installed CLI smoke succeeded
with real search/UFF and run output under `/tmp/makrolyzer-progress-smoke-output`.
Final Sphinx build succeeds with only two unreachable external inventories. Updated user guide, English code overview and module guide.

## Previous performance findings and unresolved work

Prior 229-unit/8-strand G-only MWL request was reported running after 3.5 hours;
current process/stage unknown. Mn=5500/Mw=27000 g/mol, both ±5%, imply D=4.909:
do not assume balanced 29-unit strands. A target-matching candidate may contain
one dominant strand; actual candidate sizes remain unknown. All previous
absolute runtime projections are withdrawn. Avoid competing heavy builds.

Optional `geometry.intermediate_iterations=500` was implemented in ec169fd:
placement/growth UFF capped; seed-only/final retain full builder budget; old
archives/defaults unchanged. One 30-unit replay improved 133.935→35.343 s,
including fewer retries; this is case-specific. Cap100 failed. Original 78-unit
archive succeeded, new profiling replays failed; environment effects unresolved.
[Measurements](.scratch/lignin-builder/performance/README.txt).
Parallelism is proposed only; seed assignment and deterministic ordering need design.

## References and next task

Implementation and verification complete; changes await user review. Future work: obtain
actual large-run stage/timings before promising ETA accuracy or parallel speedup.
[Module guide](polymer_analysis/src/MakroLyzer/builder_modules/LIGNIN_MODULES.md),
[agreed plan](.scratch/lignin-builder/automatic-builder-plan.md),
[glossary](GLOSSARY.md), [interview](.scratch/lignin-builder/automatic-builder-interview.md),
[historical spec](.scratch/lignin-builder/spec.md),
[beta-1 notes](.scratch/lignin-builder/beta-1-nomenclature.md).
Literature: [Zinovyev 2018](https://doi.org/10.3390/molecules23092223) (MWL masses),
[Ralph 2019](https://doi.org/10.1016/j.copbio.2019.02.019) (motifs/model),
[Ralph Fig.5](https://research.fs.usda.gov/download/treesearch/22070.pdf#page=9)
(dibenzodioxocin), [Rappé](https://doi.org/10.1021/ja00051a040) (UFF),
[RDKit thread guidance](https://rdkit.org/docs/RDKit_Book.html#thread-safety-and-the-rdkit)
(parallelism).
