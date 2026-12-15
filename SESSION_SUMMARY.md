# Session summary

Updated: 2026-12-15. Branch `checkpoint/lignin-optimization-2026-12-14`, HEAD `069da3b`.
The user runs expensive benchmark calculations; this is now in AGENTS.md. Prepare
commands, validate with small smoke tests, and review user-run results.

## Test warning review

User showed 12 UFF nonconvergence warnings from staged-placement tests. These
100-iteration screen/intermediate passes are intentionally bounded; tests verify
final native convergence and valid geometry. The `Makro` interpreter currently
imports a separate installed site-packages copy, not an editable checkout; its
`globalHelpers.py`, `lignin/guarded.py` and `lignin/ensemble.py` hashes currently
match checkout. Future checkout edits will not automatically update that copy;
use editable install from polymer_analysis if desired. No tests run in review.

## Implemented: experimental guarded optimizer

Automatic lignin TOML/JSON and saved-ensemble replay now accept
`[geometry] optimizer = "guarded"`; default is native. Scoped guarded SciPy
intermediate UFF uses original-field noise/strain retry, finite/gradient and
geometry guards, bounded native preparation and original-input native fallback.
Final unrestricted native UFF uses the existing `--builder-max-iterations`
ceiling (default 1500; no automatic increase); failed final can trigger native
recovery capped at 500 growth/1500 final before normal retries. Native convergence
and geometry checks remain mandatory. Archive optimization traces record trials,
fallback and recovery budgets/validation; report counts include failed attempts.
TOML example, Sphinx guide and lignin responsibility guide updated. Small real
workflow, local/staged, CLI, archive compatibility, failure and successful
recovery tests pass. Full `python -m pytest test -q` from polymer_analysis using
checkout PYTHONPATH: 1524 passed, 12 expected warnings, 214.26s; final added and
revised guarded/CLI checks: 15 passed. No expensive benchmarks run by assistant.
The original benchmark protocol pins earlier source and cannot resume against the
changed checkout; preserve snapshots and prepare a fresh protocol for comparisons.
Native remains default; large-strand sampling equivalence is unproven. Next, if
user wishes, validate actual integrated guarded option on representative inputs
and compare geometry/failures using user-run benchmarks with fresh provenance.

## Latest: equal-12000 whole-build diagnostic pairs

User ran four targeted 40-unit jobs; all succeeded first attempt, unchanged UFF,
native checks and equal 12000 first-final ceiling. Mixed/global/seed1 native
601.028s vs guarded 276.615s (53.98% less); beta/local/seed0 native 428.222s
vs guarded 280.435s (34.51% less). Whole-process totals 1029.250 vs 557.050s.
Targeted difficult cases, not a representative sample. Beta local guarded now
avoided the previous 6000 first-final failure/recovery and retry; resulting
structure matches captured-12000 final bitwise. Previous mixed native timed out
at 600s, but both deadline (now 900s) and ceiling changed; cause not isolated.
Accepted paired RMSDs 19.088 and 20.875 Å and Rg differ substantially; no
sampling-equivalence claim. The other previously accepted 6000 structures match
12000 outputs bitwise. Source/environment metadata, plan/runner/helper hashes,
statuses, budgets, certificates, finite coordinates/IDs/Rg verified; earlier
lost temporary environment cannot be proven byte-identical. No benchmark was
run in review. [Full review](.scratch/lignin-builder/performance/optimizer-profiling/capture40/results/whole12000-diagnostic-pairs-review.md).
Next decide whether evidence warrants opt-in experimental integration with
explicit limitations and broader validation; keep native production default.

## Latest result: local final-budget diagnosis

User ran the bounded beta40/local/seed0 guarded first-attempt replay. Pre-final
trace and topology matched; original failed coordinates were not saved, so exact
identity cannot be established. From the same captured graph and original noise,
the 6000-iteration native final failed convergence (184.182s process), reproducing
the original validation; a 12000-ceiling final converged and passed unchanged
geometry acceptance (234.947s). Capture 46.785s; total diagnostic work including
failed control 465.914s. Actual stopping iteration is unknown. The accepted 12000
structure has energy 1131.639 kcal/mol, Rg 32.048 Å, and aligned RMSD 20.875 Å
from the previous accepted native local structure and 21.668 Å from the guarded
retry. Accepted geometry differs substantially; no sampling equivalence claim.
Capture plus successful final is not a measured whole-build policy. Verified
source/plan/reference/capture hashes, environment metadata, statuses, and rebuilt
accepted-geometry validation; prior temporary environment disappeared, so matching
versions do not establish byte-identical environment. No benchmarking in review.
[Detailed review](.scratch/lignin-builder/performance/optimizer-profiling/capture40/results/local-final-diagnosis-review.md).

Equal-12000 diagnostics above now completed. Native stays production default;
sampling implications and broader validation remain unresolved.

## Earlier results

Equal-6000 40-unit whole-build studies: three global pairs both succeeded first
attempt; guarded approximately 49% faster. Additional beta/local/seed0: native
425.424s; guarded 572.423s after failed first final and recovery, then seed1
retry. Mixed/global/seed1 guarded succeeded in 282.091s; native timed out at
600.424s, so no complete paired ratio. Four complete pairs total native 1822.552s,
guarded 1276.834s (29.94% less); censored pair excluded. Matched conformations
vary substantially. [Coverage review](.scratch/lignin-builder/performance/optimizer-profiling/capture40/results/whole6000-coverage-pairs-review.md).

At 20 units all 24 jobs ultimately succeeded; guarded used 38.18% less total
process time (one extra guarded attempt), with different conformations; two
families and three seeds. [Full review](.scratch/lignin-builder/performance/optimizer-profiling/large-validation/twenty-complete-review.md).
Original 3000-budget beta40 pair timed out. Historical traces, research tools,
failed work and interrupted/unaccounted capture remain preserved under `.scratch/`;
results are ignored by Git and need deliberate staging if checkpointed. Automatic
builder steps 1–6, TOML/reports/archive replay, opt-in local/staged relaxation are
implemented; experimental guarded solver is now integrated as an opt-in. Local recovery,
widening/runtime budgets planned; user's failed archive missing; GFN-FF deferred.
[Agreed implementation plan](.scratch/lignin-builder/automatic-builder-plan.md)
and [module guide](polymer_analysis/src/MakroLyzer/builder_modules/LIGNIN_MODULES.md)
record project status.

References: [RDKit force fields](https://www.rdkit.org/docs/source/rdkit.ForceField.rdForceField.html)
for native minimization; [SciPy L-BFGS-B](https://docs.scipy.org/doc/scipy-1.17.0/reference/optimize.minimize-lbfgsb.html)
for guarded trials; [UFF](https://doi.org/10.1021/ja00051a040) model;
[GFN-FF](https://doi.org/10.1002/anie.202004239) deferred alternative;
[Zinovyev/masses](https://doi.org/10.3390/molecules23092223),
[Ralph/motifs](https://doi.org/10.1016/j.copbio.2019.02.019), and
[Ralph Fig. 5](https://research.fs.usda.gov/download/treesearch/22070.pdf#page=9)
for lignin context.
Updated: 2026-12-14.

## Current task: static topology by default — implemented

User approved building the analysis graph once without requiring
`--static-topology`, with an optional periodic rebuild interval.
Implemented in the working tree; not committed/pushed by this agent.

- Structure and dynamic analysis now build topology on the first analyzed frame
  and update coordinates thereafter by default, matching the previous explicit
  static-topology behavior.
- `--rebuild-topology-every N` rebuilds at analyzed-frame indices 0, N, 2N, …;
  N must be a positive integer. Frames skipped by start/end/stride do not count.
  N=1 restores rebuilding every analyzed frame.
- User requested removing the redundant `--static-topology` CLI option; it
  is now removed from help, parser, docs and working examples. The parser rejects
  it. Explicit Python `staticTopology=False` without an interval still retains
  legacy per-frame rebuilding internally.
- Molecule selections refresh at rebuilds. In periodic mode, lifetime analyzer
  caches are disabled and topology-dependent selections/backbones are recomputed
  through existing analyzer behavior, avoiding stale cached connectivity.
  Default static mode retains its existing caches.
- Modification continues rebuilding every processed frame. Dynamic unwrapping,
  reference frames, accumulated results and identity checks remain intact.
- Updated CLI help and general input docs. Added 19 trajectory/CLI regression
  cases in `test_TopologyPolicy.py`; DNA trajectory tests explicitly exercise
  per-frame rebuilding as well as static topology.

Final readiness verification after redundant-flag removal: 381 relevant tests
passed in 5.17 seconds across analysis, input, graph, modification and trajectory
modules, run from `polymer_analysis/` using
`/tmp/makrolyzer-diagnostics-venv/bin/python -m pytest`. No failing checks or
known blockers for this change; ready for user commit/push. No commit/push
performed by this agent.
Editable install refreshed offline with `--no-build-isolation --no-deps`;
network/full test-extra dependency resolution is unavailable locally.
Latest incremental Sphinx HTML build succeeded without warnings;
intersphinx disabled for offline build. `git diff --check`
passed. No builder changes or builder tests needed.

Next: user review/commit of topology default changes. Current branch `master`;
HEAD is `369cc65` (DNA analyzer and contributor credits, committed outside this
agent's actions). Remote status was not refreshed.

## DNA work preserved

DNA analyzer, 22 tests, minimal docs and contributor credits are in `369cc65`.
Credit is **Maxim Varenicja** (first name Maxim), alongside Yashna Dawer and
Leo von Elmpt in CLI help. One multi-frame XYZ trajectory is written per run.
[Historical implementation, March 2026](https://github.com/kirchners-manta/MakroLyzer/commit/0c64c47443da736a52482e9e2a1c1a538695ed51)
is the basis; pairing/short-duplex smoothing were revised and the 0.5 Å normal
shift removed. Numerical equivalence and validation with real DNA are pending;
a representative preprocessed trajectory is absent. The historical branch had
no DNA documentation; our page was added locally.
MDAnalysis reading/selection references retained in docs:
[Michaud-Agrawal 2011](https://doi.org/10.1002/jcc.21787),
[Gowers 2016](https://doi.org/10.25080/Majora-629e541a-00e),
[official citation guidance](https://www.mdanalysis.org/citations/).

## Paused lignin work

[checkpoint/lignin-optimization-2026-12-14](https://github.com/kirchners-manta/MakroLyzer/tree/checkpoint/lignin-optimization-2026-12-14)
at `069da3b` preserves results/references in its summary and
`.scratch/lignin-builder/performance/optimizer-profiling/CHECKPOINT.md`.
Larger-workload validation/integration remain pending; benchmarks paused for budget.
