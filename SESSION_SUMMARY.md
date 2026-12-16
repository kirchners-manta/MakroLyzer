# Session summary

Updated: 2026-12-16. Branch master; public commit `8d39fd9` pushed. User launches expensive builds/benchmarks; assistant prepares commands and runs ordinary tests/small probes.

## Current: unit-level strand diagrams — implemented, not committed

Latest: adjusted spring layout and bounded SVG page size for large strands, moved legend beneath the diagram with larger text, and scaled circles with the plotted extent to fit H/G/S labels. User requested compact, readable diagrams. The 72-unit hardwood SVG was rendered as a preview; no source histories modified.

User supplied a hand-drawn H/G/S circle diagram with colored linkers; requested equivalent pictures in structure-vis and generation from saved histories. New `lignin/schematics.py` derives actual unit adjacencies from final motif-owned atom bonds, collapses parallel same-motif bonds, preserves cycles/composite connections, and draws H/G/S circles with fixed motif colors/legend. Uses existing NetworkX/NumPy/Matplotlib, no dependencies added. Seeded schematic layout is not a physical 3D projection. Automatic run output now includes strand_X_units.svg alongside chemical SVGs, linked in reports.

CLI `MakroLyzer --lignin-diagrams HISTORY` accepts a saved native strand plan, ensemble archive or construction-histories directory (strand*.json). No search or UFF. Default writes into existing run's structure-vis; optional --lignin-output-dir selects another run root. Existing SVG files get numeric suffixes; source plans untouched. Invalid settings files/conflicting CLI modes rejected. User docs and lignin module guide updated.

User refinement: SVG only, with no strand/unit-count title and no topology footnote; keep colored connections, H/G/S circles and legend. Removed PNG generation, updated CLI/docs/tests. Regenerated the eight hardwood SVGs in place and removed only their generated PNG versions. Latest focused output tests: 55 passed; git diff --check passed.

Generated all eight diagrams for completed hardwood in `.scratch/lignin-builder/problems/hardwood/hardwood-diagnostics-2/structure-vis/`; visually inspected 28/72-unit examples. 235 relevant output/CLI/input/ensemble tests passed, including every directional motif, preserved topology/coordinates, H/G/S origins and no-UFF regeneration. `git diff --check` passed. No expensive build started, no commit/push for this feature.

## Published convergence policy and privacy

`[geometry] require_convergence=false` allows native status 1 only when chemistry, finite values, unrestricted scope and geometry checks pass. Default/old archives remain strict. Actual convergence metadata retained; terminal/report/XYZ warn that structures are not fully minimized. Guarded recovery skips permitted nonconvergence. Standalone plans stay strict.

User wanted detailed diagnostic code and outputs PRIVATE. Public policy commit excluded diagnostics. Local working tree intentionally contains uncommitted logging module/hooks, detailed bond/contact output, diagnostic tests/docs and research notes; preserve them and exclude from future public commits. Editable `/tmp/makro-lignin-env` reflects local checkout. Public-only policy tests: 296 passed. Full local suite: 1578 passed; one reverse-diol S/S 2.241713 Å bond failure reproduced on unchanged pre-change HEAD. It remains unresolved.

## Results and unresolved investigation

Hardwood user run completed in 95m32s: all 143 units/eight strands, targets met, largest strand 72. Seven native UFF results converged; 72-unit strand ID 6 completed with warning at 3000 iterations. All geometry checks pass, zero severe contacts, max bond deviations below 4%. Archive and eight finite XYZ files verified. Settings guarded/global/full, intermediate 1200/final 3000, two attempts, require_convergence=false. Softwood completion and ~150-unit/<24h goal remain unverified.

Original 28-unit first attempt under 800/1500 hit native convergence limits with acceptable geometry. Separate retry defect reproduced: random torsion after connector placement created 29 severe contacts (pair 6.40→0.43 Å); restoring placement let next relaxation pass. Clash guard/periodic full relaxation remain proposed. [Investigation plan](.scratch/lignin-builder/problems/investigation-plan.md), [implementation plan](.scratch/lignin-builder/automatic-builder-plan.md). Some earlier artifact links need updating after user's file reorganization. No automatic background monitoring.

References: [RDKit convergence API](https://www.rdkit.org/docs/cppapi/classForceFields_1_1ForceField.html), [UFF](https://doi.org/10.1021/ja00051a040), [Kim hardwood](https://doi.org/10.1016/j.biortech.2011.07.081), [Zinovyev softwood](https://doi.org/10.3390/molecules23092223), [Ralph motifs/composition](https://doi.org/10.1016/j.copbio.2019.02.019). The 25% bond cutoff is a builder heuristic. Earlier DNA/static-topology work is in Git history; real DNA validation pending.
