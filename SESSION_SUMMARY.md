# Session summary

Updated: 2026-12-17. User launches expensive builds. Prior commits: `8d39fd9` and `7cffeca`. Keep diagnostics private.

## Current changes

Filtered the expected 100-iteration screening warning only in the three staged-placement tests that emit it. All 25 placement tests passed with unexpected warnings treated as errors.

### Optional free phenolic groups

`[request] ralph-rules = true` enables the two free-C4–OH constraints in [Ralph et al., Figure 2c,d](https://www.academia.edu/92673084/Lignin_structure_and_its_engineering). It checks both forward/reverse operations, already-etherified providers and future additions. False/omitted preserves existing requests. Search, regrowth and saved plans retain the policy. Verified 422 focused tests, the updated archive/target tests, and a real three-unit UFF build. Figure 2b's spirodienone carbonyl is already modeled; 2f's oligomer–oligomer reaction history is outside this option, and aldehyde substrates in 2e are outside the H/G/S templates.

## Softwood geometry investigation

[XYZ files](.scratch/lignin-builder/softwood-xyz/) include the rejected 3,552-atom strand, a 69-atom crop (worst bond at one-based indices 43 and 46), and three verified 71-atom G/G/G smoke-test snapshots from before recovery, after placement reuse, and after converged final UFF. The smoke test injects a growth-solver failure.

Candidate 18's 143-unit softwood attempt 1 failed after ~22 h; the first large degradation was step 37 (forward dibenzodioxocin G/G/G). All ten relaxed placements passed, then full mode used the winner's initial coordinates. Native fallback returned ~280 million kcal/mol. Final output failed 69 bond checks, worst 2.741 Å versus 1.109 Å, despite native status 0. Unit 44's O–C bond was stretched by step 47. Attempt 2 passed steps 37 and 62, and step 29 passed after a rejected guarded proposal at step 28. Hardwood completed four forward G/G/S additions in full placement.

Implemented in this workspace: guarded global/full replay can reuse the checked relaxed placement winner if growth UFF rejects the initial placement. Automatic (including archive) replay now checks each relaxed addition before replacing the healthy prefix in memory. A failed step retries once from that prefix with a new UFF seed and alternate bridge-torsion policy, then fails early if still invalid. Invalid final geometry or an optimizer error triggers one final retry from the checked full strand. Existing strand/candidate retry budgets apply. Diagnostics preserve the first rejected growth output and both finals when retried. 365 focused tests passed, including invalid growth recovery, early exhaustion and final retry. Four-step softwood probes passed. `git diff --check` passed. [Investigation and comparison commands](.scratch/lignin-builder/softwood-growth-failure.md). The old process has no recoverable checkpoints. Full softwood completion and ~150-unit/<24h remain unverified.

## Prior results to retain

Hardwood completed in 95m32s: all 143 units/eight strands; largest 72 units, accepted native status 1 under optional `require_convergence=false`. All geometry checks passed. Strict convergence remains default and standalone plan replay stays strict. Separate retry defect reproduced: a random torsion turned a 6.40 Å nonbonded separation into 0.43 Å; restoring connector placement let relaxation pass. Clash guard remains proposed. Reverse-diol S/S 2.241713 Å bond failure reproduced before earlier changes and remains unresolved.

Saved histories support `MakroLyzer --lignin-diagrams`. [Builder plan](.scratch/lignin-builder/automatic-builder-plan.md).

References: [RDKit convergence API](https://www.rdkit.org/docs/cppapi/classForceFields_1_1ForceField.html), [UFF](https://doi.org/10.1021/ja00051a040), [Kim hardwood](https://doi.org/10.1016/j.biortech.2011.07.081), [Zinovyev softwood](https://doi.org/10.3390/molecules23092223), [Ralph motifs/composition](https://doi.org/10.1016/j.copbio.2019.02.019). The 25% bond cutoff is a builder heuristic. Real DNA validation is pending.
