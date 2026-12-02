# Session summary

Updated: 2026-12-02. Automatic lignin builder steps 1–3 implemented.

## Current work and usage

User requested step 3: native plan persistence and branched 3D replay. Implemented and recorded in the [agreed plan](.scratch/lignin-builder/automatic-builder-plan.md), linked from `AGENTS.md`.

Use `strand.save('branched.json')`, `LigninStrand.load('branched.json')`, and `LigninBuilder('branched.json').run()` or `MakroLyzer -buildLignin branched.json --lignin-file branched.xyz`. Existing linear recipes still work. The previous seed-plus-history JSON draft is superseded; use save() for official native input. Verified the complete five-unit example (main G1–G2–S3, branch G4–H5 at unit 2): save, reload and XYZ output through BuilderOutputHandler all succeed. Usage guidance uses a small Python recipe script followed by the existing CLI.

## Implemented foundation

- Step 1: complete coordinate-free chemistry for all 13 directional operations, shared `LINKAGE_OPERATIONS`/`apply_linkage`, isolated copies, geometry-free OH creation and shared RDKit sanitization.
- Step 2: `ligninGrowth.LigninStrand` manages identities, transactional additions, eligible sites/linkers, immutable paths/history/motifs, main/branch heads and nested ancestry. Whole branches include nested descendants; blocked heads remain designated. Model and builder share template loading.
- Step 3: `ligninPlan.py` implements native mode `lignin-plan`, schema version 1. Save/load includes explicit atoms/bonds and additional JSON attributes, seed/strand IDs, ordered operations/roles, paths, motifs, heads and allocation counters. Existing files are protected unless overwrite=True is explicit.
- Loading verifies history, chemical prerequisites, saved graph and references without UFF, then restores the saved graph and annotations. Invalid versions, shapes, identities, roles, topology or metadata raise ValueError before geometry. Source dictionaries and files stay unchanged.
- Builder adapts legacy entries into explicit targets/incoming IDs and uses one replay loop for both modes. Native replay checks formula, atom/unit identities, connectivity and bond orders before/after relaxation. Coordinates are mapped back to saved atom IDs. Result graph retains `lignin_plan` and `lignin_replay` metadata.
- Final native UFF must converge; failure raises without writing XYZ or altering the theoretical plan. Legacy optimization/return behavior stays compatible. Ranked-candidate fallback remains future work.

## Verification

65 new native-plan tests cover all 13 directional motifs, save/load/continued growth, annotations, invalid external JSON, real branched/nested UFF replay, CLI/XYZ output, identity remapping and failed relaxation. Focused checks: **136 passed**. Full suite: **1164 passed in 93.51 s**, with four initial-placement contact warnings; tested relaxed structures converge and pass bond-length checks. `git diff --check` passes.

Environment `/tmp/makrolyzer-warning-check/bin/python`, editable `.[test,builder]`, pytest cwd `polymer_analysis/`. Earlier topology/growth coverage: 197/44 tests.

## Availability explanation

Eligibility trials shared chemical operations on private copies for allowed H/G/S combinations. Successful choices determine linker names; free_sites is the union of their declared chain_sites, under current filters. It describes supported additions, not every unoccupied chemical position. 3D feasibility is checked during replay.

## Next and preservation

Step 4: descriptors and target validation, including Mn/Mw/Đ, composition, motifs, branching density and whole-branch size, explicit tolerances and IMPORTANT priorities. Search belongs in the growth model (step 5); ensemble reporting/candidate fallback is step 6.

No `.rst` changes or commits. Steps 1–3 remain uncommitted together. Preserve unrelated untracked recipe JSONs, `lignin.xyz`, `test.py`. GUI/manual editing, existing-strand joining and extra loops remain deferred.

[Glossary](GLOSSARY.md); [interview](.scratch/lignin-builder/automatic-builder-interview.md); [historical proposal](.scratch/lignin-builder/spec.md) (partly outdated); [beta-1 sources](.scratch/lignin-builder/beta-1-nomenclature.md); [linker references](docs/source/builders/linker-references.rst); [drawing instructions](docs/source/builders/linkerVisualization/README.rst); [Ralph et al., Figure 5](https://research.fs.usda.gov/download/treesearch/22070.pdf#page=9) (dibenzodioxocin connectivity).
