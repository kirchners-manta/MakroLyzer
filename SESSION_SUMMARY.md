# Session summary

Updated: 2026-12-04. All six agreed automatic lignin builder steps are implemented.

## Latest request and completed work

User authorized step 6: automatic 3D construction, retries/fallback, CLI and
ensemble persistence. Added `ligninEnsemble.py` and `ligninGeometry.py`.
`LigninBuilder` accepts file paths or dictionaries: legacy/native recipes still
return one graph; automatic inputs return `LigninEnsembleResult`.

Input: plain `lignin-targets` version 1 uses defaults. Configurable envelope
`lignin-automatic` version 1 contains `request` (the target object), optional
`search` and `geometry`. All settings validate before generation. Search settings
reuse `normalize_search_settings()` without running search. Geometry defaults:
enabled=true, attempts_per_strand=3, max_candidates=5, seed=0. Existing constructor/
CLI max_iterations (default 1500) bounds each minimization, including placement
trials. No new dependencies.

Shared `replay_plan()` preserves native atom IDs/chemistry. Automatic retries use
fresh templates, seeded optimizer noise and rotations of new components around
interunit bridge bonds; existing units stay fixed before UFF and intrinsic
closures are preserved. `globalHelpers.optimization_trace()/optimization_stage()`
collect all calls, individual minimizations, discarded internal trials and errors.
Ordinary optimizer calls retain prior deterministic behavior.

Final acceptance checks convergence, finite coordinates/energies, bond lengths
within 25% of UFF equilibrium values and severe contacts below 60% of summed
van der Waals radii, excluding 1–2 and 1–3 pairs. These checks do not establish
experimental accuracy. Identical successful native strand plans are cached.
The driver selects only whole successful ensembles and recomputes their target
reports after fallback. All-candidates-failed runs retain plans/diagnostics and
export no XYZ; topology-only skips UFF.

Result `lignin-ensemble` version 1 stores request/budgets, provenance/search effort,
all retained native plans/fit reports, selection, geometry attempts, verified
selected coordinates and output paths. `data`/`graphs` are independent snapshots.
Save/load validates chemistry, fit reports, budgets and cached/coordinate/output
references without search or minimization. This is not checkpoint resume.
Pipeline statuses: complete/topology_only/geometry_failed/search_exhausted;
`target_status` independently reports fit. No selected realization means
report=null and target_status=not_selected; candidate reports remain available.

CLI: existing `-buildLignin` plus `--lignin-report` and `--lignin-topology-only`.
Automatic XYZ uses strand-ID suffixes; JSON defaults to the XYZ stem. Numeric
suffixes protect existing outputs. CLI search/geometry failures exit nonzero
AFTER saving reports; unmet soft targets alone do not fail a completed run.
Duplicate JSON fields are rejected. The dispatch test mock now returns the real
registry-dictionary contract.

## Verification and handoff

**1380 tests passed**, four existing native-placement warnings, in 106.76s;
66 new automatic-workflow tests cover real seven-motif and branched replay,
retry/fallback/cache, unmet-target selection, all-failed/no-XYZ paths, actual CLI,
iteration budgets, persistence/tampering, isolation and distorted geometry.
Environment `/tmp/makrolyzer-warning-check/bin/python`; pytest cwd
`polymer_analysis/`. Documented automatic CLI/save/load example passes. Sphinx
build passes with only the existing Installation duplicate-target warning.
Module-guide links/new-file whitespace and `git diff --check` pass. No commit
made; preserve unrelated untracked examples/test.py.

Updated [module guide](polymer_analysis/src/MakroLyzer/builder_modules/LIGNIN_MODULES.md),
[user docs](docs/source/builders/01Lignin.rst) and
[agreed plan](.scratch/lignin-builder/automatic-builder-plan.md). No mandatory
agreed implementation step remains. Search/conformer alternatives remain
heuristic and bounded; GUI, strand coupling, arbitrary loop closure and general
checkpoint resume remain outside scope.

[Glossary](GLOSSARY.md); [interview](.scratch/lignin-builder/automatic-builder-interview.md);
[historical proposal](.scratch/lignin-builder/spec.md) (partly superseded);
[beta-1 sources](.scratch/lignin-builder/beta-1-nomenclature.md);
[linker references](docs/source/builders/linker-references.rst);
[drawing instructions](docs/source/builders/linkerVisualization/README.rst);
[Ralph et al., Figure 5](https://research.fs.usda.gov/download/treesearch/22070.pdf#page=9)
(dibenzodioxocin connectivity).
