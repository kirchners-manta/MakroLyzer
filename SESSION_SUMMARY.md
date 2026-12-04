# Session summary

Updated: 2026-12-04. Automatic lignin builder steps 1–5 implemented; step 6 remains.

## Latest request and completed work

User authorized step 5 after agreeing on bounded randomized, target-guided
ensemble optimization. No further user decisions were needed; conditional
/grillme was not invoked.

Added `builder_modules/ligninSearch.py`, exposed through
`ligninGrowth.search_ensembles(targets, **settings)`. Uses an isolated seeded RNG,
variable strand lengths, random batches of transactional `LigninStrand.add()`
trials, bounded checkpoint backtracking and failed-attempt restarts. Every
chemical trial counts against the proposal budget, including invalid and
unselected trials. Composite additions respect actual remaining units.
Temporary beta ethers are permitted for allowed spirodienone, reserve completion
units, and cannot remain forbidden final motifs.

Search guidance uses shared descriptors/target checks; partial Mn/Mw are
extrapolated by final/current unit count solely for guidance. Final ranking
uses unmodified `LigninTargets.evaluate()`: complete hard-valid ensembles only,
all tolerances met first, then weighted normalized error. Undefined scores rank
last within their fit group. Deduplication uses WL hash prefilters plus exact
labeled graph isomorphism over chemistry, motif ownership, paths and heads;
allocation IDs, history and strand permutation do not create distinct results.

`SearchResult` exposes status, candidates, best, diagnostics, settings and request.
`EnsembleCandidate` exposes id, independent strand copies and final report
snapshots. Status is targets_met, targets_not_met, or search_exhausted when no
complete hard-valid ensemble was found; exhaustion is not proof of infeasibility.
Termination reason is separate from target-fit success. Existing native strand
save/load/3D replay works on returned plans. Search runs no geometry.

Defaults: seed=0, candidate_limit=20 completed attempts considered for retention
(including duplicates), keep=5, proposal_limit=5000, restart_limit=20 failed
attempts retried, backtrack_limit=50 returns per attempt, trials_per_step=6,
exploration=0.2, branch_depth_factor=0.5. Depth factor weights branch starts by
factor**attachment_path_depth; extensions have weight 1. This is a heuristic
search without global optimality/exhaustive-coverage claims. Each attempt keeps
its best sampled completion as fallback while exploring smaller additions;
composites do not win merely by finishing sooner.

Updated [module guide](polymer_analysis/src/MakroLyzer/builder_modules/LIGNIN_MODULES.md),
[user docs](docs/source/builders/01Lignin.rst) and
[agreed plan](.scratch/lignin-builder/automatic-builder-plan.md).

## Verification

Added 49 realistic search tests: reproducibility/local RNG, priorities and
ranking, H/G/S chemistry, exact/composite budgets, branches/depth preference,
precursor absorption, real dead ends/backtracking/restarts, deduplication,
isolation, native persistence, invalid inputs, extreme priorities and composite/
partial-path competition. Final search tests: **49 passed**. Full backend suite:
**1314 passed**, four existing placement warnings, in 99.33 seconds. Environment `/tmp/makrolyzer-warning-check/bin/python`; pytest cwd
`polymer_analysis/`. Docs build offline (one existing Installation warning),
search/save/reload example passes, module-guide links and whitespace checks pass.
No commit made; preserve unrelated untracked examples/test.py.

## Next task

Step 6: automatic CLI requests, structured ensemble result persistence,
selected-candidate replay, bounded geometry retries/fallback, and reports for the
ensemble actually realized. Target JSON remains Python-API input; native replay
uses `lignin-plan` version 1. Earlier four placement warnings passed final UFF/
chemical-identity tests; that does not exclude every residual geometric issue.

[Glossary](GLOSSARY.md); [interview](.scratch/lignin-builder/automatic-builder-interview.md);
[historical proposal](.scratch/lignin-builder/spec.md) (partly superseded);
[beta-1 sources](.scratch/lignin-builder/beta-1-nomenclature.md);
[linker references](docs/source/builders/linker-references.rst);
[drawing instructions](docs/source/builders/linkerVisualization/README.rst);
[Ralph et al., Figure 5](https://research.fs.usda.gov/download/treesearch/22070.pdf#page=9)
(dibenzodioxocin connectivity).
