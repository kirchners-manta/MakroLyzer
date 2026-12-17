Acceptance-policy update (2026-12-16, implemented at user request): automatic
`[geometry] require_convergence = false` permits native UFF status 1 with valid
chemistry, finite values and passing geometry checks. Default and older archives
remain strict. Warning mode exports starting structures with explicit terminal,
report and XYZ warnings and preserves actual convergence status in archives.
Guarded recovery is skipped when nonconvergence is the only issue under this
policy. This supersedes mandatory-convergence wording below only for this opt-in;
experimental reliability/runtime claims remain unresolved.

# Automatic lignin builder: implementation plan

Status: agreed design; steps 1–6 implemented. Updated 2026-12-14.

Package organization: lignin modules, connection chemistry, templates and examples
now live under builder_modules/lignin/. Shared builder infrastructure remains
in the parent. CLI behavior and saved schemas are unchanged; see LIGNIN_MODULES.md.

Usability follow-up (2026-12-04): user requested editable non-JSON input, a
per-run folder, readable target/actual/deviation and strand statistics, RDKit
SVGs and an info.txt explaining artifacts. User explicitly chose commented TOML.
`lignin/input.py` supplies/reads the packaged examples/lignin.toml through
--lignin-example; TOML mode/schema fields are supplied internally. Conditional
tomli supports Python <3.11; newer Python uses the standard library.
`lignin/output.py` writes report.md (comparison first, then full ensemble/strand
details), structures/, structure-vis/, info.txt and the full ensemble JSON.
Automatic CLI defaults to a fresh folder named after the XYZ stem, configurable
with --lignin-output-dir; existing folders get numeric suffixes. Explicit native/
legacy CLI output and low-level Python render/save remain compatible. Python
output_dir or result.write_run() opts into the same readable bundle. SVGs use
exact saved bonds and isolated 2D coordinates, never modifying the 3D result.
Topology-only/failure reports label theory explicitly; exhausted search may have
no diagrams. ensemble.json remains the loadable complete archive, not the primary
human report or a checkpoint-resume format. See user docs/SESSION_SUMMARY.md for
the current workflow and verification; older flat-output descriptions below
describe the lower-level implementation rather than the automatic CLI default.

Archive replay follow-up (2026-12-04): `-buildLignin` also accepts validated
`lignin-ensemble` archives. It rebuilds the saved selected ensemble (or the best
theoretical candidate after geometry failure) without invoking search or switching
to another ensemble. Shared realization code retains bounded retries, chemistry
checks and geometry acceptance. New results retain that candidate and original
search effort, with fresh geometry/output records and current software provenance;
source archives are preserved. Empty or inconsistent archives fail validation.
Automatic run folders now store ensemble.json and individual native strandX.json
plans under construction-histories/. Reports use compact strand tables and at
most three decimal places; archives keep full precision.

Search-quality follow-up (2026-12-04): implemented target-guided proposal
sampling in `lignin/sampling.py` and `lignin/search.py`. Convex integer allocation
chooses preferred origin/motif counts from target fractions, tolerances and
priorities, accounting for composite motifs costing two added units. These are
soft preferences, not extra constraints or proof of chemical feasibility. Actual
product evaluation remains authoritative. Category normalization removes bias
from directional aliases and ordered incoming-type combinations; remaining count
deficits guide sampling before chemical trials. Forward spirodienone receives
precursor-ether allowance because it later reclassifies that ether.

`trials_per_step` now seeks that many valid alternatives, with at most eight times
as many attempted additions per batch and the unchanged global proposal cap.
Unmet retained candidates alternate with fresh attempts through random suffix
regrowth of one strand. Prefixes replay public additions, preserve branched heads
and chemistry, isolate the parent, and charge replayed additions to the same
proposal budget. Diagnostics expose refinements/improvements; old version-1
archives without these counters still load unchanged. Search remains bounded
and heuristic; it cannot guarantee feasibility or a global optimum.

Both original `ligninTests` inputs now meet every target after real 3D replay
with unchanged inputs, seed and 5000-proposal budgets. The 25-unit case yields
beta-O-4 57.895%, G/S/H 48/32/20%, D=1.30566; the 78-unit case yields beta-O-4
61.194%, G/S/H 50/29.487/20.513%, D=1.27421. All seven motif windows pass.
Original user artifacts are preserved; new reports/structures are under
`.scratch/lignin-builder/search-quality-validation/{25-units,78-units}/`.
Regression tests cover both real target sets, alias/type normalization, valid
batch slots, count stoichiometry, shared effort accounting and branched prefix
isolation. Neither example needed refinement; separate reachable unmet-target
tests exercise it. See SESSION_SUMMARY.md for current verification totals.

This is the current plan for coordinate-independent lignin growth, branching,
ensemble search and optional 3D reconstruction. It supersedes conflicting
workflow and implementation-status passages in `spec.md`. Interview provenance
is in `automatic-builder-interview.md`; use this plan for implementation.
Follow root `AGENTS.md`, including the connector docstring conventions.

Performance follow-up (2026-12-10): optional geometry.intermediate_iterations
caps UFF placement and growth passes while retaining full final optimization,
all chemistry checks and final geometry acceptance. Omission/null keeps the old
budget at every step; old archives load unchanged and new archives save the cap.
This changes the geometry optimization path, not topology search or targets.

Local-geometry follow-up (2026-12-11): the first checkpoint of the
[local geometry plan](local-geometry-plan.md) is implemented: optional
geometry.relaxation="local", constrained UFF preserving frozen coordinates through
noise/retries, complete-unit/ring selection, internal connector coverage and final
unrestricted acceptance. Native Python replay also accepts relaxation="local".
Mode/policy version persist; old archives/defaults remain global. Local step
recovery, widening, aggregate budgets and production time limits remain PLANNED.
A three-seed 12-unit replay accepted local2/3 vs global1/3 but was slower locally
on the paired success; no large-strand runtime/reliability claim is established.
The benchmark harness has an isolated process timeout; the builder does not.
Topology/search steps remain unchanged. See the detailed plan and measurements.

Staged placement follow-up (2026-12-11, implemented experimental opt-in):
geometry.placement="staged" independently controls resinol/spirodienone/
dibenzodioxocin trial evaluation in both directions. Policy1 uses100-iteration
screens per minimization, refinement of two candidates, adaptive expansion,
conditional resinol repeat passes, and verified reuse of the matching relaxed
whole product after topology commitment. Full remains the default. Mode/version
and trace phases persist; final unrestricted UFF and acceptance stay unchanged.
1513 tests passed. Bounded scaling studies are complete; see the linked local
plan and reports. Beta-ether10/12/14-unit local medians were only5–7% faster in
geometry replay, with substantial conformation differences. Larger requests were
censored; no large-strand crossover was established. Staging's10-unit wall-time
gains were small. Failed-step recovery/widening and production deadlines remain
planned. All current global/full defaults remain unchanged.

## Implementation status

Optimizer research follow-up (2026-12-14): the controlled
[same-UFF snapshot study](performance/optimizer-profiling/results.md) is complete.
Six reachable pre-UFF inputs, 36 timing measurements and 12 instrumented checks
show substantial native minimizer overhead. A standalone free-coordinate SciPy
L-BFGS-B prototype reduces costs on several paired accepted endpoints, but adds
a final-convergence failure on another input. No production solver backend was
changed or approved for integration. Next investigate that captured early-stop
case with guarded experiments before whole-plan/multi-seed validation. The
local geometry plan records the full checkpoint; large-strand speed remains
unproven.126 focused regression tests passed after the measurements.

Guarded solver follow-up (2026-12-14): the
[conditional recovery prototype](performance/optimizer-profiling/guarded/results.md)
resolves the captured early-stop case and passes final checks on all six saved
inputs. Its native preparation is conditional because unconditional preparation
harms one mixed trial. Native fallback replays the original input; all attempts
and final checks contribute to cost. Production modules/defaults are unchanged;
multi-seed whole-plan validation is the next evidence gate before integration.

Whole-plan solver checkpoint (2026-12-14):
[36 multi-seed native/guarded jobs](performance/optimizer-profiling/whole-plan/results.md)
at 8–16 units all pass final chemistry/geometry checks. Guarded needs23 strand
attempts versus18 native attempts; five failed guarded attempts arise at final
native convergence. Intermediate costs improve, but total process time differs
by only1.1% after all retries. Production integration remains deferred. The next
research target is native final convergence/recovery and bounded final-stage
preparation; no new larger-size runtime claim is established.136 focused tests
pass after the timing study; production optimizer source/defaults are unchanged.

Final-stage checkpoint (2026-12-14):
[controlled finals and complete-build validation](performance/optimizer-profiling/final-stage/results.md)
identify an effective diagnostic policy: guarded intermediate UFF with one
uninterrupted native final capped at3000, retaining force/energy tolerances.
It rescues all five captured failures where two restarted1500 passes rescue
only three. All18 guarded jobs then pass on their first attempt; total time
is233.157s versus371.376s for the shared native controls (37.2% lower).143 unique
tests pass across the combined/targeted checks. No production solver setting
or default changes. Larger20/40-unit validation with equal final ceilings is
the next gate; this is not a measured140-unit speedup or accuracy guarantee.

Budget-saving validation setup (2026-12-14): the
[manual serial runner](performance/optimizer-profiling/large-validation/README.md)
prepares reachable synthetic 20/40-unit plans without geometry and separates
pilot/expanded timing stages. Native and guarded first-final ceilings are both
3000; completed/interrupted effort and source provenance are preserved. User
launches timing separately. No new large-strand measurements or production
backend/default changes are implied by this setup.

Large-strand checkpoint (2026-12-15): all 24 jobs in the 20-unit matrix
ultimately succeeded, with guarded taking 38.18% less total process time across
the measured jobs; conformations differed. The initial beta40 pair timed out
at 360 seconds with a 3000 final ceiling. A fresh equal-6000 beta40/global/seed0
whole-build pair succeeded on both first attempts, 417.244s native vs 211.745s
guarded, with 13.151 Å aligned RMSD. This is one 40-unit pair, not evidence of
equivalent sampling or general speedup. See the [whole-build review](performance/optimizer-profiling/capture40/results/whole6000-beta40-seed0-review.md).
The next predeclared batch adds beta40 seed1 and mixed40 seed0, each paired,
under the same 6000 first-final ceiling and complete effort accounting. Review
success, timeouts, retries and conformations before deciding whether more
validation or experimental integration is warranted. Production settings remain
unchanged; user runs expensive jobs locally.

Additional 40-unit pairs (2026-12-15): beta seed1 and mixed seed0 both
completed on first attempts for both methods. Guarded was 49.41% and 49.94%
faster by total process time in those pairs; across all three equal-6000 pairs,
native total was 1397.128s vs guarded 704.411s. Aligned RMSD across pairs was
13.151–13.821 Å and Rg varied substantially; geometry acceptance does not prove
equivalent sampling. Only two beta seeds, one mixed seed and global mobility
have been measured. [Review](performance/optimizer-profiling/capture40/results/whole6000-next-pairs-review.md).
Review whether to broaden mixed-seed/local coverage before experimental opt-in
integration; do not change production defaults on this limited evidence.

Mixed-seed/local coverage (2026-12-15): mixed40/global/seed1 guarded succeeded
in 282.091s while native timed out at 600.424s with no accepted result; no
paired-success speedup can be computed. Beta40/local/seed0 native succeeded in
425.424s; guarded needed a failed first attempt and recovery before a second
attempt succeeded in 572.423s, 34.55% slower. Across four complete 40-unit pairs,
guarded total time was 29.94% lower, excluding the censored mixed pair. Different
conformations remain unresolved. [Detailed review](performance/optimizer-profiling/capture40/results/whole6000-coverage-pairs-review.md).
Investigate the local failure and recovery cost before deciding on experimental
integration; keep native production defaults.

Local final-budget diagnosis (2026-12-15): on a replayed beta40/local guarded
first-attempt input, the 6000-iteration native final reproduced the original
nonconvergence and a single 12000-ceiling native final converged under unchanged
UFF/tolerances/geometry acceptance. The accepted structure differed substantially
from both prior accepted local structures. The 12000 result is a single diagnostic,
not evidence of a general whole-build improvement or sampling equivalence.
[Review](performance/optimizer-profiling/capture40/results/local-final-diagnosis-review.md).
Consider a small equal-12000 whole-build comparison with complete effort and
timeout accounting before evaluating any policy; native production defaults stay.

Equal-12000 whole-build diagnostics (2026-12-15): two targeted 40-unit pairs
completed on first attempts. Mixed/global/seed1 native/guarded were 601.028s /
276.615s; beta/local/seed0 were 428.222s / 280.435s. The guarded local 6000
failure/retry was avoided in this single repeated case. Mixed native had timed
out previously, but both deadline and iteration ceiling changed, so the cause
is not isolated. Accepted matched RMSDs were 19.088 and 20.875 Å, respectively;
sampling equivalence is not established. [Review](performance/optimizer-profiling/capture40/results/whole12000-diagnostic-pairs-review.md).
These are selected difficult cases, not a basis for a general performance claim
or a default change. Decide whether to proceed with opt-in experimental integration
and further validation; production defaults remain native.

Experimental integration (2026-12-15): `geometry.optimizer = "guarded"` selects
guarded intermediate UFF for automatic lignin requests and saved-ensemble replay.
Native remains the default. The existing builder iteration setting supplies the
first unrestricted native final limit; no automatic increase is applied. Speculative
trials, native fallbacks and bounded final recovery are recorded in attempt
traces, and final native convergence/geometry validation remain mandatory. User
documentation describes conformational and runtime differences; the measured
large-strand cases do not establish sampling equivalence. Continue wider validation
with user-launched expensive benchmarks before considering any default change.

2026-12-02: step 1 implemented. `lignin/connections/operations.py` provides
`LINKAGE_OPERATIONS` (canonical motif, directional roles, incoming-unit count
and connector) and `apply_linkage(..., place=False)`. All 13 directional
connectors can apply complete chemical edits without placement or UFF. OH
creation supports geometry-free edits; coordinate seeding is a separate helper,
with existing editor defaults preserved for placement callers. The regular
builder uses the same operation dispatch. RDKit graph sanitization/closed-shell
validation is shared with the optimizer without requiring coordinates.

New topology coverage: 197 tests, including all small H/G/S assignments and
expected C5 restrictions, reference formulas and complete interunit bonds,
shared precursor/composite operations, older-unit branching, site reuse, tail
preservation and isolated nested metadata. Full suite: 1055 passed. No `.rst`
changes.

Step 2 implemented: `lignin.growth.LigninStrand` owns a coordinate-free graph,
monomer/atom allocation, immutable path/head/history records and motif instances.
`add()` extends the selected head or starts a branch explicitly; failures leave
all state unchanged. `eligible_additions()` trials the shared chemical operations
under incoming-type/linker/unit-budget filters, and `availability()` exposes free
supported sites and possible linkers. Head availability is derived afresh, so
blocked IDs remain designated without stale flags. `whole_branches` includes all
nested descendants; depth and separate nested heads remain available for search.
Forward spirodienone records its existing partner and absorbs only the reused
precursor classification. The builder and growth model share the template loader.

Usage at the Python API level (saved native plans are also accepted by the CLI):

```python
from MakroLyzer.builder_modules.lignin.growth import LigninStrand

strand = LigninStrand('G', monomer_id=1)
strand.add('beta-O-4', 'G')  # Main head 2.
strand.add('beta-O-4', 'S')  # Main head 3.
strand.add('biphenyl-ether-4-O-5', 'G', target_id=2, start_branch=True)
strand.add('4-O-beta', 'H', target_id=4)
# Main head remains 3; branch head is now 5.
choices = strand.availability(5)
```

Step 2 adds 44 reachable-workflow tests.

Step 3 implemented: `LigninStrand.to_dict()/from_dict()` and `save()/load()`
provide the versioned native format in `lignin/plan.py`. Version 1 uses
`mode: "lignin-plan"`, `schema_version: 1`, seed/strand identities, full ordered
steps, explicit atoms/bonds and JSON attributes, paths, motifs, heads and allocation
counters. Loading verifies history, chemistry and references without UFF, then
restores the saved graph and additional attributes. Inconsistent/unsupported files
raise ValueError; saves protect existing files unless overwrite=True is explicit.

```python
strand.save('branched.json')
restored = LigninStrand.load('branched.json')
```

```bash
MakroLyzer -buildLignin branched.json --lignin-file branched.xyz
```

`LigninBuilder.build_structure()` adapts legacy entries into explicit replay
steps and uses the same placement/relaxation loop for native plans. Native replay
checks formula, unit/site identities, connectivity and bond orders at every
stage; positions are mapped back onto the original saved atom IDs. The returned
graph retains the native plan in `graph['lignin_plan']` and records verification
in `graph['lignin_replay']`. Final native relaxation must converge; failure raises
without writing XYZ or modifying the saved plan. Legacy optimization/return
behavior remains compatible. Ranked-candidate retries are still step 6.

Step 3 adds 65 tests, including all 13 motifs, nested branched replay with real
UFF, continued growth after load, invalid saved inputs and actual CLI/XYZ output.
The earlier seed-plus-history JSON draft is not the native format; use save().
Automatic ensemble integration is implemented below. Final verification counts
are recorded in SESSION_SUMMARY.md.

Documentation update (2026-12-03, explicitly requested before further code):
`01Lignin.rst` now documents the branched Python/native-plan workflow and the
planned automatic generator, full target inventory and priorities. All 13
directional names map to the seven motif structures and neutral A/B/C roles.
The gallery starts with a larger two-column, seven-structure overview using forward-only names;
individual cards use Monolignol A (pink), B (purple), C (orange), with explicit
third-participant columns for spirodienone and dibenzodioxocin. Regenerate with
`draw_linker.py --all`. Documentation updates do not implement steps 4–6.

Step 4 implemented (2026-12-04): `lignin.statistics.describe_strand()` and
`describe_ensemble()` measure actual formulas/masses, origin composition, final
canonical motif fractions, cycle-contracted extra arms and pooled whole-branch
sizes. `LigninStrand.describe()` delegates to that shared implementation.
`lignin.targets.LigninTargets` validates exact counts, allowed chemistry,
fraction/count and mass interval consistency, conservative mass bounds,
tolerances and priorities. `evaluate()` returns requested/actual checks and
weighted squared normalized error, explicitly failing undefined requested
observables. Derived mass moments are reported separately from objectives.

Target JSON uses mode `lignin-targets`, schema version 1; input through
`from_dict()`/`load()`, normalized output through `to_dict()`. This is a Python
API, not an automatic CLI mode. Independent ensemble strands need distinct
`strand_id` values. Mn/Mw tolerances are relative (between zero and one);
other tolerances are positive absolute values. Priorities default to one.
An empty allowed-motif list permits seed-only ensembles. Validation rejects
demonstrable contradictions without claiming complete feasibility analysis.
See the user guide for field names/examples and SESSION_SUMMARY.md for tests.
Search and reporting reuse these measurements/checks; do not add a second
descriptor implementation.

Step 5 implemented (2026-12-04): `lignin.growth.search_ensembles()` delegates to
`lignin/search.py`, which owns a local seeded RNG, independent growth attempts,
small batches of transactional chemistry trials, partial-target guidance,
checkpoint backtracking and failed-attempt restarts. Strand sizes may differ.
Final candidates must satisfy exact counts and hard allowed chemistry. Budget
accounting includes every chemical trial, including rejected/unselected trials.
Forbidden beta ethers may be transient when spirodienone is allowed, but reserve
completion units and cannot survive in a retained final ensemble.
Each attempt contributes its best sampled completion. Valid completions remain
available as fallbacks while smaller additions are explored, preventing an
automatic preference for a two-unit motif just because it finishes sooner.

`SearchResult` exposes status, best-first candidates, best, diagnostics, request
and settings. Candidates expose IDs, independent strand copies and final target
reports. All-tolerances-met ranks first, then weighted normalized error; undefined
scores rank last within that group. Deduplication combines chemical topology,
motif ownership, path ancestry and head designation, ignoring allocation IDs,
construction history and strand permutation. WL hashes prefilter exact labeled
graph isomorphism. Retained candidates are isolated and their native strand plans
can already be saved/loaded/replayed.

Defaults: seed=0, candidate_limit=20 completed attempts considered for retention
(including duplicates), keep=5, proposal_limit=5000, restart_limit=20 failed
attempts retried, backtrack_limit=50 returns per attempt, trials_per_step=6,
exploration=0.2 and branch_depth_factor=0.5. Exploration chooses a random viable
sampled continuation; otherwise choose the best sampled guidance. Depth factor
weights branch starts by factor**attachment_path_depth, with extensions at 1.
Partial masses are extrapolated by final/current unit count only for guidance;
complete ranking uses unmodified target evaluation. Diagnostic stop_reason is
separate from fit status; search_exhausted means no complete hard-valid candidate
was found within the budget, not proven infeasibility.

Search itself remains coordinate-free. Automatic replay/output is implemented
in step 6 below.
See user docs for the runnable search/save example and SESSION_SUMMARY.md for
verification counts.

Step 6 implemented (2026-12-04): `lignin/ensemble.py` validates plain
`lignin-targets` input or a configurable `lignin-automatic`/version 1 envelope
(`request`, optional `search` and `geometry`). `LigninBuilder` dispatches those
requests to search and whole-candidate realization. Its shared `replay_plan()`
preserves native atom identities and chemistry. Legacy/native requests still
return a single graph; automatic requests return `LigninEnsembleResult`.

Geometry defaults: enabled=true, attempts_per_strand=3, max_candidates=5, seed=0.
The existing constructor/CLI max_iterations setting bounds every minimization,
including internal placement trials. Each attempt starts from fresh templates;
later attempts rotate new components around interunit bridge bonds while
preserving closures/existing units before UFF. Seeded minimization noise varies
as well. All optimizer calls and individual minimizations, including discarded
internal trials and errors, are recorded by a local globalHelpers trace context.
Ordinary optimizer calls retain prior deterministic behavior.

`lignin.geometry.validate_geometry()` checks final convergence, finite coordinates/
energies, bond lengths within 25% of UFF equilibrium values and severe contacts
below 60% of summed van der Waals radii, excluding 1–2 and 1–3 pairs. These are
operational acceptance checks, not experimental accuracy or exhaustive conformer
claims. Failed internal trials alone do not invalidate a later valid geometry.

The driver caches successful identical native strand plans, selects an ensemble
only when every strand passes, falls back to the next ranked candidate and
recomputes its full target report. All-candidates-failed runs retain theoretical
plans/diagnostics and export no XYZ. Topology-only skips UFF entirely.

Result mode `lignin-ensemble`, version 1 stores normalized request/budgets,
software provenance and search effort, all retained plans/fit reports, selection,
geometry attempts, selected coordinates and output paths. Save/load validates
chemistry, fit reports, IDs, cached/coordinate/output references and geometry
without search or minimization; this is not checkpoint resume. Status values
complete/topology_only/geometry_failed/search_exhausted are separate from
target_status. No selected realization means target_status=not_selected and
report=null; theoretical fit reports remain under candidates.

CLI uses existing -buildLignin, plus --lignin-report and --lignin-topology-only.
Automatic XYZ files use strand-ID suffixes; JSON defaults to the XYZ stem.
Rendering adds numeric suffixes rather than overwriting old files. Search/
geometry failure exits nonzero after saving diagnostics. Unmet soft targets alone
do not make a completed geometry run a CLI error. See the user guide for a
complete envelope/example and SESSION_SUMMARY.md for final test counts.

## 1. Scope and delivery order

Build a chemically valid theoretical ensemble first. Retain several ranked
candidates, then optionally construct coordinates for them using the existing
placement logic. This is a structural generator conditioned on user targets;
it does not model biosynthetic kinetics or claim a uniquely optimal structure.

The first usable milestone is a coordinate-free growth model and replay of
explicit branched plans. Automatic sampling, characterization and fitting build
on that foundation. Search belongs to the growth model, not to the coordinate
builder. GUI/manual editing, coupling independently grown strands, arbitrary
extra connections between existing units and general loop closure are deferred.
Intrinsic closures in supported motifs remain supported.

Preserve existing linear recipes and CLI entry points through adaptation to the
same chemistry. Keep legacy single-graph behavior for legacy requests. The earlier `.rst` deferral was superseded by the user on 2026-12-03.
User documentation now covers implemented workflows and clearly marks planned
automatic features; keep that distinction when implementing further steps. Do not change unrelated untracked
recipes, `lignin.xyz` or `test.py`.

## 2. Ownership and interfaces

- `builder_modules/lignin/growth.py` is the coordinate-independent model.
  It owns strand/ensemble state, eligibility queries, applying additions,
  heads/history, descriptor calculation, candidate sampling, scoring and ranked
  candidate retention. The implemented state module is already substantial;
  characterization and target validation live in `lignin/statistics.py` and
  `lignin/targets.py`, shared by search and reporting. `lignin/search.py` implements
  bounded generation behind the growth-module entry point. Its public operations should let callers initialize state,
  list eligible additions, apply one addition and generate ranked ensembles.
- `lignin/connections/` owns canonical chemical prerequisites and complete
  topology transformations for supported directional operations. Reuse these
  transformations for theoretical growth and coordinate construction. Placement
  stays here, separate from the topology-only path.
- `lignin/builder.py` orchestrates input validation, legacy adaptation, invocation
  of the growth model, selected-plan replay, optional geometry fallback and
  output. `build_structure()` accepts the normalized explicit plan or requests
  ranked plans from the growth model; it does not implement a second search.
- Reuse the current builder registry, CLI dispatch, templates, NetworkX,
  `GraphManager`, RDKit validation and geometry/output helpers. Add no new
  dependency merely for architecture.

These are ownership boundaries, not a requirement for numerous new wrappers.
Characterization must have one implementation used during search and reporting.

## 3. Coordinate-free state and chemistry

Keep explicit atoms, bonds and bond orders as chemical truth. The theoretical
state has no coordinates and never calls placement, clash scoring or UFF.
Templates may contain coordinates on disk; remove them from theoretical copies.

State must retain:

- Distinct stable strand, monomer and atom identities; H/G/S origin and atom/site
  labels. Recipe indices are not monomer IDs, especially for composite entries.
- The complete chemical graph and explicit motif instances with type, participant
  roles and referenced connections. Motifs may share units.
- One main-head monomer ID per strand and zero or more branch-head IDs. Keep
  unavailable tips and their diagnostic status instead of deleting them.
- Main-path membership, branch parentage, branch depth and primary side-branch
  membership. Nested branches retain their own heads/depth but belong to the
  same whole side branch for branch-size statistics.
- Ordered operations with explicit existing targets, incoming unit IDs/types,
  ordered participant roles, directional operation and resulting head updates.

Expose per-unit free sites and compatible linker roles as a derived view of the
current graph. A boolean site table alone cannot express precursor requirements,
companion groups, isolation constraints or multiunit motifs. Both incoming units
and existing units must be checked in their actual current chemistry.

Applying an operation is transactional: validate, work on an isolated candidate,
make all local edits and new interunit bonds, validate the product, then commit
metadata/history. Failure leaves the previous state unchanged. Candidate copies
must isolate nested mutable metadata; a shallow NetworkX copy is insufficient.

Inventory all currently implemented directional connectors. Record prerequisites,
participants, incoming-unit count, consumed/modified sites, atom additions and
removals, bond-order changes and motif bookkeeping in one small operation table
or equivalent shared representation. Do not infer this solely from names or
`SUPPORTED_LINKERS`. Reuse chemistry checks rather than duplicate them.

Chemistry foundation requirements (implemented in step 1):

- Complete theoretical operations include both local `edit_*_topology()` edits
  and the interunit bonds added by connectors after merging.
- Beta-ether and acyclic-diol OH creation supports skipping coordinate seeding;
  existing geometry callers retain the seeding default.
- Some placement functions build trial products and optimize them internally.
  The theoretical path must not enter those functions.
- Reverse spirodienone can consume two legacy recipe entries; dibenzodioxocin
  adds two actual units in one operation. Preserve their order, roles and true
  monomer counts. Preserve shared precursor units/connections without duplication.

Completion: every supported operation can produce a complete validated chemical
product without coordinates, and its coordinate counterpart uses the same
chemical transformation.

## 4. Growth and heads

Normal growth selects a main or branch head and advances only that head.
Starting a branch preserves the main head and other branch heads. Extending an
existing branch preserves all unrelated heads. Eligible internal units may start
branches; branches may themselves branch.

Initially multiply branch-initiation selection weight by `0.5 ** depth`, with
main-path attachment depth zero. Make the factor configurable. This affects
starting branches, not whether chemistry is allowed, and is a sampling preference
rather than a kinetic law. Keep branch extension available.

Example: main `1–2–3–4–5–6–7`, side branches `8` from 2 and `9–10` from 5.
Main head is 7, branch heads are 8 and 10. Extending 10 to 11 changes only that
branch head. Monomer IDs in examples are consecutive; existing legacy ID origins
need not change.

Heads are construction metadata, not a branching statistic. Derive structural
branching from connectivity as defined below. Recompute affected eligibility
following every edit; failed proposals cannot consume a site or advance a head.

## 5. Complete input and target inventory

Exact required constraints:

- Total number of monolignol-derived units across the ensemble.
- Number of strands, meaning connected molecules, including their branches.

Optional soft targets, each with explicit tolerance and optional user priority:

| Target | Definition / units |
| --- | --- |
| H/G/S composition | Fractions of actual H/G/S-derived unit counts |
| Named motif ratios | Complete motif occurrences, with conventions below |
| Branching density | Extra arms per 100 original monomer units |
| Whole-side-branch size | Mean monomer count of whole side branches, including nested branches |
| Mn | Number-average molar mass, g/mol |
| Mw | Weight-average molar mass, g/mol |
| Dispersity, Đ | Mw/Mn; dimensionless; also called dispersity index/PDI by users |

**Mn, Mw and dispersity are explicitly supported targets**, not an unspecified
future extension. Only two are independent. Compute a missing third when two are
supplied, and distinguish derived values from user-supplied fitting objectives.
When all three are supplied, check whether their tolerance intervals admit
consistent values. Do not count a derived third value as an additional independent
priority unless the user explicitly supplied it.

Targets describe the ensemble, not each strand independently. Report per-strand
measurements as well. Strand sizes may differ; impose no equal-length or named
mass-distribution assumption. Sampling plus the supplied targets determines the
achieved distribution, which is not uniquely determined by its moments.

Allow separate lists of permitted monomer types and motifs. These are hard
restrictions, unlike percentage targets. Unspecified target descriptors impose no
fit objective; unspecified allowed lists permit all chemically supported choices.

Implemented optional `[request] ralph-rules = true` for the two free-phenolic
forms in [Ralph et al. (2019), Figure 2c,d](https://doi.org/10.1016/j.copbio.2019.02.019).
Growth and suffix regrowth preserve C4–OH on the C5-side biphenyl ether provider
and the dibenzodioxocin Cα/Cβ bridge. The request, stored plans and final hard
constraint checks carry the policy. Figure 2f's oligomer–oligomer reaction
history is outside this option's scope.
Percentages for a subset of motif categories are partial constraints, not an
instruction to renormalize that subset to 100%.

User priorities are an important part of the initial fitting interface. Expose
positive configurable weights, default equal after tolerance scaling. Validate
finite ranges, names and weights. Fractions use percentage-point/absolute fraction
tolerances; mass targets use explicit relative tolerances. Counts of monomers in
branches use monomer-count tolerances; dispersity uses an explicit dimensionless
tolerance. Record units/conventions in input and reports.

Validate exact positive integer counts with total units >= strands, percentage
bounds and compatible complete ratio lists. Validate known mathematical
constraints, including Mw >= Mn and Đ >= 1. A one-strand ensemble necessarily
has Mn = Mw and Đ = 1. Unit count, composition, end groups and motif stoichiometry
also constrain possible mass; do not promise arbitrary independent mass choices.
Reject malformed or provably contradictory inputs at the validation boundary;
report search-budget exhaustion separately from proven infeasibility.

## 6. Characterization conventions

### Mass and composition

Compute each strand mass Mi from its actual resulting elemental formula,
including explicit hydrogens, end groups and all operation additions/removals.
Do not approximate mass by counting unreacted template masses.

For S explicitly generated strands, each represented once:

- Mn = sum(Mi) / S.
- Mw = sum(Mi * Mi) / sum(Mi).
- Đ = Mw / Mn.

Reuse the project's element-mass source. Count H/G/S by unit origin, including
every unit inside multiunit motifs exactly once.

### Motifs

Forward and reverse construction count in the same named motif category. Count a
complete named composite motif once in its own category, not once for every
constituent atom bond. The denominator is all complete named motif instances
present, including categories without a requested target. Do not automatically
double-count a connection as both part of a composite and a constituent motif.

Maintain explicit precursor ownership/relationships: preserve independently
existing motifs that remain valid, and remove or reclassify consumed precursor
records. Sharing a monomer alone is not duplication. Validate final motif records
against final chemistry rather than counting historical operations blindly.
No separate user-facing bond-statistics report is required.

### Structural branching density

Use distinct monomer adjacency, collapsing parallel atom-level interunit bonds.
Reduce intrinsic cyclic regions before counting arms: contract non-bridge
connected regions of the unit graph into regions, yielding a bridge forest.
This prevents a dibenzodioxocin triangle or intramotif closures from generating
spurious branch points. Define this explicitly as the model's operational
branching descriptor, not a claimed universal experimental index.

In that forest, a node/region with degree d contributes max(d - 2, 0) extra arms.
Sum contributions and divide by the number of ORIGINAL monomer units, then
multiply by 100. For the ensemble, pool contributions and original unit counts;
do not average strand percentages without their size weights. Also report raw
extra-arm counts and per-strand densities. Main/branch-head labels and operation
direction must not alter this connectivity descriptor.

### Whole-side-branch size

Use the recorded main path and branch ancestry to identify primary side branches.
Count all monomers in a primary side branch, including descendants on nested
subbranches. Do not count the attachment monomer on the main path again, and do
not create separate size observations for nested arms.

Example: main `1–2–3–4`, side `5–6–7` with `8–9` attached to 6: one side branch
of FIVE monomers. Internal forks still contribute to branching density.

Report each whole-branch size. The optional target initially fits their arithmetic
mean pooled across the ensemble. This descriptor depends on the designated main
path, so save that designation and do not claim invariance to relabeling the main
path. Intrinsic motif ring closure alone does not start a new branch.

For an ensemble without side branches, report mean side-branch size as null,
not a fabricated zero. Likewise report motif percentages as undefined when
there are no motif instances. A supplied positive target for an undefined
observable is unmet; reports must explain why. Use branching-density/allowed
chemistry constraints to express branch absence, rather than a zero mean length.

Completion: independent small examples verify formulas, composite counts, cycle
handling, whole-branch sizes and ensemble weighting before fitting uses them.

## 7. Search inside the growth model

Generate several complete theoretical ENSEMBLES. Seed every strand, allocate and
sample further growth without imposing equal lengths, and query only chemically
eligible additions. Account for operations adding multiple units so the exact
remaining unit budget is never silently exceeded.

Use a recorded RNG seed and deterministic ordering of eligible choices. Prefer
proposals that improve target fit, while retaining exploration and the agreed
branch-depth preference. Start with bounded randomized generation, retries and
limited backtracking/restarts for blocked growth; avoid a new optimizer dependency.
Stop using configurable candidate/proposal/restart limits. Record actual attempts.

Reject chemically invalid or wrong-exact-count candidates from the successful
pool. Rank candidates meeting all soft tolerances ahead of those that do not;
within either group use tolerance-normalized weighted error. Initially use weighted squared normalized deviations; equal
weights are the default, user priorities override them. Check each tolerance
separately so an average score never hides a missed target. Undefined requested
observables fail their target explicitly rather than disappearing from scoring.

Retain a configurable number of distinct ranked ensembles, not just one winner.
Deduplicate final chemical topology plus relevant path designation rather than
merely operation-history text. Keep enough provenance to reproduce and replay.
The candidate pool and bounded search are heuristic; describe the best result
found within the budget rather than claiming global optimality or exhaustive
coverage of all structures.

If no candidate meets every soft tolerance, retain the best chemically valid
exact-size candidates with `targets_not_met` status. If none meets the hard counts,
report failure; partial growth is diagnostic, not a successful requested ensemble.

Completion: seeded generation is reproducible in a fixed software environment;
all reported candidates satisfy chemistry and hard counts; priorities affect
ranking; limits terminate unreachable fits without falsely claiming success.

## 8. Branched replay and 3D fallback

Guarded growth recovery (2026-12-17, implemented): when the ordinary guarded
post-addition relaxation fails with global relaxation and full placement,
verify and reuse the already-relaxed placement winner if its geometry passes.
If reuse is unavailable or invalid, use the existing native fallback. Final
unrestricted native minimization and acceptance remain required.

Automatic growth checking (2026-12-17, implemented): keep the latest checked
prefix in memory and validate each relaxed addition before advancing. On a
failed addition, retry once from that prefix with a new optimization seed and
the other incoming bridge-torsion policy. Exhaustion enters the existing strand
retry. Invalid final geometry or an optimizer error retries from the checked
complete strand once. Standalone replay keeps its existing behavior by default.

Replay an explicit plan from fresh template copies using selected target IDs,
ordered participants and existing placement functions. Do not assume the previous
recipe entry or globally latest unit is the next target. Use actual chemical
prerequisites, not old adjacent-linker exclusions, for branched plans.

Compare resulting connectivity, bond orders, unit identities, motif roles and
formula with the theoretical candidate. Compare by stable unit/site identity
rather than incidental atom allocation order. Coordinates and UFF must not change
the intended chemical graph or consume extra units.

Try a bounded set of supported placement alternatives for the highest-ranked
candidate. Collect convergence and geometry diagnostics across the entire replay,
including internal placement relaxations; the latest graph-level UFF record alone
is not sufficient. Check finite coordinates and meaningful bond geometry in
addition to convergence. UFF convergence alone does not establish correct chemistry.

If retries fail, try the NEXT ranked theoretical ensemble. For multiple strands,
cache successful realizations where applicable, but re-evaluate the whole ensemble
if any candidate is substituted. The final report describes the ensemble actually
realized, including any target deviations from falling back to another candidate.
Keep geometry success and target-fit success as separate statuses.

If every candidate fails within the geometry budget, save theoretical plans and
reports with explicit failed/incomplete 3D status. Do not export a failed geometry
as a successful structure. A topology-only run skips geometry entirely and still
provides a complete theoretical result.

## 9. Inputs, results and persistence

Normalize legacy linear inputs, explicit branched plans and automatic target
requests at the builder boundary. Use an explicit schema version and request mode
in new JSON; exact field spelling is an implementation detail. Avoid ambiguity
with existing `monomer`/`linker` JSON.

Save a versioned result containing:

- Requested exact constraints, allowed chemistry, targets, tolerances and priorities.
- Seed, search/geometry budgets, software/schema provenance and attempt counts.
- Ranked retained candidates with explicit coordinate-free atoms/bonds, units,
  motif instances/roles, paths, heads and ordered construction plans.
- Requested versus actual values, units, deviations, tolerance flags and clear
  overall/per-stage status. Include per-strand composition, size, formula/mass,
  branching and whole-side-branch measurements.
- The selected/fallback candidate identity and geometry diagnostics; optional
  per-strand coordinate files for successful 3D output.

Persist topology as well as a reusable recipe/history. XYZ alone cannot preserve
bonds, motif roles or branching metadata. Validate saved references on loading;
round-trip the theoretical state and its replay plan. GUI editing and a general
checkpoint/resume engine remain outside this delivery.

Existing `Builder.run()` and base docstrings assume one graph. Preserve legacy
returns, and explicitly define/document the new structured ensemble result for
new request modes; do not silently return a list where old callers expect a graph.
`BuilderMain` and the registry should keep their existing dispatch shape. Adapt
rendering/output deliberately; the existing output handler can suffix strand IDs
for coordinate exports, while JSON handles topology and reports. Retain its
non-overwrite behavior.

## 10. Implementation sequence and acceptance checks

1. **Inventory and isolate chemistry.** Map implemented dispatch, participant
   roles and prerequisites; extract complete coordinate-free operations, including
   interunit bonds and geometry-free OH creation. Done when each supported
   operation works without coordinates and reference connectivity/formulas agree
   with the existing validated workflows.
2. **Implement growth state and explicit additions.** Add eligibility queries,
   transactional edits, stable IDs, heads, paths and complete plans. Done when
   main growth, two independent branches, branch-on-branch, blocked tips and
   failed-addition rollback work through real operations with no UFF calls.
3. **Implement explicit branched replay and persistence.** Adapt legacy recipes,
   replay saved plans and round-trip theoretical graphs. Done when legacy results
   remain compatible and branched topology/formula/roles match before/after replay.
   This completes the first usable foundation milestone.
4. **Implement characterization and target validation.** Include ALL listed
   descriptors, Mn/Mw/Đ consistency, whole branches, cycles, tolerances, allowed
   chemistry and priorities. Done when independently calculated examples and
   malformed/contradictory inputs are checked at actual input boundaries.
5. **Implement bounded search in the growth model.** Add seeded candidate
   generation, variable strand sizes, score/rank/deduplicate/retain candidates and
   unmet-target reports. Done when reproducibility, exact counts, priority tradeoffs,
   budget exhaustion and reachable chemical restrictions are covered.
6. **Integrate automatic replay/fallback and reports.** Try ranked candidates with
   bounded geometry retries, then persist the actual chosen result. Done when
   topology-only, successful 3D, next-candidate fallback and all-candidates-failed
   workflows each produce honest statuses and requested/actual reports through
   the builder entry point.

Use meaningful tests through reachable workflows. Cover H/G/S combinations for
small supported motif operations where feasible, including invalid chemistry;
this is not a promise to enumerate arbitrary polymers or conformations. Include
composites near the remaining unit budget, shared precursors, occupied sites,
cycle-aware branching, the user's five-monomer whole-branch example, one-strand
Đ = 1, equal/unequal strand masses and candidate-state isolation. Keep scientific
reference expectations independent of the functions under test.

Geometry-failure tests may inject documented optimizer failure at the real
optimization boundary while preserving pipeline contracts; retain representative
real RDKit/UFF integration coverage. Verify that theoretical generation does not
invoke geometry and fallback reports the realized candidate's statistics.

Run tests from `polymer_analysis/`. Relevant existing entry-point tests are
`test/test_BuilderOptions.py` and `test/test_InputHandling.py`; chemistry/geometry
coverage includes `test_Beta1Topology.py`, `test_DiarylpropaneDiol.py`,
`test_Phenylcoumaran.py`, `test_BiphenylEther.py`, `test_Dibenzodioxocin.py`,
`test_ReverseDibenzodioxocin.py`, `test_ReverseSpirodienone.py`,
`test_LigninHelpers.py` and the placement/coordinate-preservation tests.
Add focused growth/search/replay tests as the new behavior is implemented, then
run the full `python -m pytest test` suite. Last pre-planning baseline was
858 passing tests; planning alone does not constitute a new test run.

## References and provenance

Use root `GLOSSARY.md` for strand, ensemble, motif and Mn/Mw/Đ terminology.
The [historical proposal](spec.md) contains the original complete target inventory
and source links, but its GUI-first sequence and implementation-status claims are
superseded. [Beta-1 nomenclature notes](beta-1-nomenclature.md) retain chemistry
qualifications. [Existing linker references](../../docs/source/builders/linker-references.rst)
remain reference material; this task does not edit them or extend the chemistry.
