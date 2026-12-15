# Local geometry for large lignin strands

Status: ready-for-agent
Updated: 2026-12-14. Local/staged checkpoints implemented; optimizer profiling
completed as standalone research. Final-stage validation now finds a useful
8–16-unit result: guarded growth plus one uninterrupted native final pass capped
at3000 uses37.2% less total time, with all18 jobs accepted on their first attempt.
Production integration remains deferred pending larger20/40-unit validation.
Production recovery/runtime work remains planned.

## Current implementation checkpoint

User authorized implementation without further questions. Steps 1–3 are now
implemented in the worktree: constrained UFF, correct frozen/noise/retry handling,
whole-unit/ring region selection from actual participants and topology edits,
internal connector coverage, and final unrestricted acceptance. Minimal opt-in
mode/version persistence, strict local-trace validation, progress counts and docs
from step 6 were included so the checkpoint is usable through real entry points.
Verification: 1489 full-suite tests and 249 focused tests passed; CLI TOML smoke,
strict archive replay and Sphinx passed (two offline inventories). Unrestricted
coordinates/diagnostics matched HEAD exactly at budgets 1 and 1500 on a real
dimer. The global default remains unchanged. Steps 4–5 (local failed-step recovery,
widening, aggregate budgets and runtime control) are NOT implemented.

Saved 12-unit replay, seeds 0/1/2, full budgets: global accepted 1/3, local 2/3.
The only paired successful seed was slower locally (57.771 vs39.112 s); total
work including failed seeds was119.519 vs54.305 s. This does not establish a
runtime improvement or reliable 140-unit support. See [measurements](performance/README.txt).
The benchmark harness now records diagnostics and enforces a process timeout;
that timeout is not a new production builder feature. No large build launched.


## Revised next step after checkpoint measurements (2026-12-11)

User asks whether local relaxation can be guaranteed faster. No guarantee of a
faster successful build: iteration counts, placement choices, retries and final
unrestricted UFF can outweigh a smaller movable set. A strict isolated-process
deadline can bound time spent, but may return failure rather than a structure.
Adaptive fallback also adds local work before global work; it is not a speed guarantee.

Additional trace inspection: successful seed1 had 37 intermediate local calls;
14 moved all atoms (1.215s total), whereas calls with fixed atoms consumed52.434s.
Minimum movable fraction was59.3%. Thus overhead from unchanged all-moving trials
alone does not explain the regression; constrained minimization is expensive too.
Across seeds0/1/2, fully movable calls numbered14/14/13; minimum movable fractions
26.4/59.3/43.6%. This is still only a 12-unit case, not large-strand scaling evidence.

Prioritize measuring/bounding expensive connector placement trials BEFORE adding
more step retries. Benchmark sequential saved prefixes of increasing size under
the harness deadline, comparing acceptance and total work including failures.
Keep global default. If full-field minimization remains dominant, investigate a
true active-region force-field calculation: retain every term involving movable
atoms and necessary bonded terms across the region edge and interactions with the
fixed environment; omit constant fixed-only terms only with validated energy/
gradient accounting. No arbitrary molecule chopping or changed acceptance tests.
This is a distinct, more involved phase, not implemented. Require measured runtime
benefit with acceptable geometry success before recommending it for large builds.

## UFF priorities after deferring GFN-FF (2026-12-11, proposed)

User explicitly defers GFN-FF and asks for faster UFF with limited accuracy loss.
Keep the force field, chemistry, final force/energy tolerances and final acceptance
checks. Same criteria do not guarantee the same conformations, sampling or energy
minima; measure these on identical topologies alongside acceptance and runtime.
Do not treat optimizer convergence as experimental structural accuracy.

Concrete first target: staged placement evaluation. Resinol currently optimizes
eight complete candidates twice each; spirodienone/dibenzodioxocin also optimize
trial products and write back the winning initial seed, followed by another growth
relaxation. Prototype short UFF trials, adaptive extension of promising candidates,
and conditional second passes, with a bounded expansion path if initial choices
fail. Bonded strain must join clash scoring; clash-only ranking previously missed
cyclic closure problems. Do not select candidates solely by an unconverged energy
or relax the validity rules to improve benchmark success.

Investigate reusing the matching winning relaxed whole-product coordinates in
subsequent growth after checking the placement protocol/atom mapping. Earlier
reuse-only probe gave modest benefits, so this is not a standalone proven fix.
Then consider bounded failed-step recovery from accepted prefixes, avoiding
whole-strand replay when possible. All proposals need reachable-path tests and
sequential saved-plan benchmarks before rollout. User subsequently authorized implementation; the completed checkpoint is recorded above.

Existing immediate experimental control: global relaxation plus
intermediate_iterations=500, full final budget retained. One30-unit replay
133.935→35.343s including fewer retries; this is case-specific. Cap100 failed that
case. Compare accepted geometry/energies for the same topology, motif/bond/clash
quality, conformation/shape measures relevant to analysis, success across seeds
and elapsed work including failures. Do not promise unchanged conformational
accuracy merely because final force/energy tolerances are unchanged.

## Staged placement implementation and completed scaling study (2026-12-11)

User authorized continuing and testing global/local scaling. Experimental
geometry.placement="staged" (policy 1) is implemented independently of relaxation:
100-iteration screens per minimization, quality-first shortlisting/refinement of
two products, expansion if unsuitable, conditional resinol second passes and
verified relaxed-product coordinate reuse after complete topology commitment.
Full/default evaluation keeps its previous order/scoring/passes. Phase labels,
versioned input/archive validation, progress/reports and guides are implemented.
1513 tests passed; CLI local+staged TOML smoke and Sphinx passed (two offline
inventories). Local failed-step recovery, widening, strict aggregate budgets,
production deadlines and a reduced force field are still NOT implemented.

[Mixed-linkage results](performance/scaling-staged/results.md): 48 uniform 30s
replays, three seeds, same cap500/final1500. All24 at4/10 units accepted; all24
requests at20/40/80/140 timed out during13–16-unit intermediates. Full/staged
10-unit total wall differences were only about1.6–1.9%. Separate90s mixed20-unit
seed0 pilot: global failed final convergence at76.490s geometry replay; local
hit90s. No accepted20-unit comparison from that pilot.

[Beta-ether results](performance/scaling-beta-ether/results.md): 42 uniform30s
replays including adaptive12/14 prefixes. All18 at10/12/14 accepted; all24 requests
at20/40/80/140 timed out at12–18-unit intermediates. Median geometry replay seconds
(global/local):10 units7.623/7.147;12 units13.709/12.754;14 units23.286/22.148.
Only modest local median gains, not a validated large-N crossover. Same-topology
local/global final radius of gyration differs up to51.9%, and model energies also
differ. These are conformation differences, not experimentally measured errors.
No claim of unchanged conformational accuracy, polynomial runtime exponent or
140-unit successful construction. Raw CSV/JSON/logs/progress and PNG/SVG plots
are saved with both reports.92 outcomes total including the separate pilot.

Next research candidate: profile optimizer overhead separately from UFF term
evaluation. Upstream RDKit uses full-coordinate dense BFGS even when gradients
are fixed; reduced active coordinates/limited-memory optimization with the same
UFF is a hypothesis worth testing, not an implemented or measured speedup here.
Also inspect the mixed-family bottleneck around the15-unit resinol addition.
Retain current defaults until successful larger-plan/fidelity comparisons exist.

## Optimizer profiling checkpoint (completed 2026-12-14)

User authorized the controlled experiment. [Report, data and figures](performance/optimizer-profiling/results.md)
now include six real pre-UFF snapshots (beta-ether10/14 growth and mixed15 resinol
screen, global/local, seed0), 36 uninstrumented timing measurements and12
instrumented measurements. Force-field evaluations account for42–47% of native
beta-ether minimization; remaining solver work is53–58%. Direct native symbol
interposition worked despite perf permissions being unavailable; all instrumented
coordinates match controls bitwise. No production solver code was changed.

The SciPy free-coordinate L-BFGS-B prototype keeps the same UFF and gradients.
Four paired endpoints passing full native final UFF/geometry checks cost9–26%
less including that final pass. A beta-global14 case stops early with a huge
gradient and then fails final convergence while native passes. A mixed-local
trial instead succeeds only with the prototype. Final conformations also differ.
Input isolation, exact frozen coordinates, topology and finite-difference gradient
checks pass.126 focused production regression tests pass. These are snapshot
experiments with one capture seed, not complete prototype strand replays or
independent success-rate trials. Defaults and prior scaling limits remain intact.

Decision: do not integrate this solver yet. Next inspect the saved global14
early-stop case and test a guarded solver/preparation/fallback experiment, counting
all extra work and preserving native final acceptance. Only then progress to
multi-seed whole-plan replay and actually reached20/40-unit comparisons. No new
large-strand speed guarantee or experimental conformational accuracy claim.

## Original optimizer checkpoint protocol (retained for provenance)

Latest final-stage checkpoint (2026-12-14):
[report/data/figures](performance/optimizer-profiling/final-stage/results.md).
Ten pre/post pairs reproduce the five failed first attempts and native controls;
20 original-field derivative checks pass. Preserve the field's original setup
interactions when continuing: rebuilding at the endpoint slightly changes the
potential/gradient. Fifty controlled outcomes compare native1500, restarted
extensions500/1500, L-BFGS-B1500+native, and uninterrupted native3000. Rescues of
the five failures are0/0/3/0/5; native controls remain valid and captured controls
retain coordinates bitwise under the higher ceiling. This supports retaining
optimizer information instead of resetting it between1500-iteration calls.

The continuation policy's36 jobs all pass, needing20 guarded attempts versus18
native (371.376→291.330s). A further18 guarded jobs with one uninterrupted3000
final, sharing the same18 fresh native controls, all pass on their first attempt:
371.376→233.157s (37.2% less time, approximately1.59x). No final recovery is needed;
the fallback limits remain500/1500. Force/energy tolerances and UFF parameters
are unchanged.143 unique regression tests pass (142 combined +1 targeted budget
test). Native source/defaults are unchanged. Final conformations differ; no
sampling/accuracy equivalence claim. Next validate actually reached20/40-unit
cases with equal3000 final ceilings for native and guarded controls, recording
all failures/work and conformation differences before production integration.

Latest whole-plan checkpoint (2026-12-14):
[complete report/data/figures](performance/optimizer-profiling/whole-plan/results.md).
36 serial jobs compare native/guarded methods on branched8, beta14 and mixed16
plans, three seeds, global/local, cap500/final1500, two attempts/job and 90s deadline.
Every job passes normal chemistry/geometry checks; no timeouts. Native needs18
attempts, guarded23, with five failed guarded first attempts from final native
nonconvergence. Total process time419.566→414.821s differs only1.1%. Intermediate
placement/growth time302.615→167.736s improves, but final/recovery89.520→216.231s
offsets it. Mixed-global aggregate work is10% slower; beta-local improves only0.5%.
Conformations differ (up to37.1% Rg,11.42A RMSD); accuracy equivalence is unproven.
136 focused tests pass. Production code/defaults unchanged; no20/40/140-unit
guarded success measured. Next capture failed pre-final states and investigate
final-stage preparation while preserving native final certification, before
another size sweep or production integration. This supersedes the earlier next
gate of merely completing the multi-seed whole-plan comparison.

Latest follow-up (2026-12-14): [guarded solver report](performance/optimizer-profiling/guarded/results.md).
The captured beta-global-14 failure is associated with a nearly straight angle
and inconsistent UFF energy/gradient evaluation at that endpoint. Changing only
relative-energy stopping does not fix it; 20 native preparation iterations do.
Unconditional preparation harms a mixed trial, so the selected diagnostic policy
tries the inexpensive solver first, prepares/retries only rejected endpoints,
and keeps one original-input native fallback if needed. All extra work is counted.
Six captured inputs pass final acceptance across timing repeats; five paired
native successes show 12–24% total savings including final UFF/validation.
Derivative, coordinate/topology and fallback regression checks are recorded in
the report. No production solver backend was changed. The previous snapshot
regression is resolved; the next gate is bounded multi-seed whole-plan replay,
not production integration or a large-strand runtime claim.

User asks how to approach the remaining bottleneck. Begin with fixed optimizer
inputs from actual production replay, not another broad censored length sweep.
At the time of this proposal no profiling or solver implementation had been done;
the completed experiment and revised next step are recorded above.

1. Capture diagnostic snapshots immediately before UFF in successful10/14-unit
   beta-ether replay and the difficult mixed-family resinol addition near15 units.
   Preserve atoms/bonds, coordinates, movable graph IDs, stage, seed/noise state
   and budgets. These are diagnostic intermediates, not accepted XYZ exports.
   Replay each exact snapshot independently so method comparisons start from
   identical coordinates and do not confound earlier growth/conformation choices.
2. Separate molecule/field setup, explicit UFF energy/gradient evaluation,
   minimization and validation. Record actual atom/free-coordinate counts, peak
   memory and convergence/failure. Current Python timing groups internal native
   optimization together. perf is installed; first check native sampling access
   and useful symbols. If unavailable, use controlled evaluation/solver tests;
   do not present a Python wrapper timer as proof of BFGS versus gradient cost.
3. If solver overhead is material, make a throwaway profiling prototype using
   existing SciPy L-BFGS-B, with RDKit's unchanged UFF energies and analytic
   gradients. Pack only movable coordinates for local optimization, retaining
   fixed coordinates and all existing interactions. Keep identical initial noise,
   UFF parameters and region selection. Source inspection suggests native dense
   full-coordinate BFGS is a candidate bottleneck, not a measured attribution yet.
4. Check energy/gradient consistency on the same captured chemistry, finite
   differences on movable coordinates, exact frozen coordinates, atom/topology
   preservation and input-copy semantics. Count evaluation calls and wall time,
   not just optimizer iterations: line-search work and stopping definitions differ.
   Retain the final unrestricted native-UFF pass and normal acceptance initially.
   Compare final residuals, energies and Rg/conformation changes as well as time;
   a different numerical solver need not reach the same local minimum.
5. Proceed to integration only if the prototype materially reduces the cost per
   accepted structure without degrading acceptance or introducing uncontrolled
   structural changes. Otherwise target the measured field/placement cost instead.
   Then extend sequential benchmarks to actually reached20/40-unit states, with
   declared longer deadlines when justified. Larger requested plans that stall
   on an early prefix do not measure large-N optimization costs. The user's
   actual failed archive remains necessary to confirm that specific case.

Deliverable: component profile and controlled native/prototype comparison on
saved snapshots, with an explicit proceed/stop decision. Production defaults stay
unchanged until evidence supports a change. Failed-step recovery/widening remain
separate planned work; GFN-FF remains deferred.

## Goal and scope

Make growth of large strands substantially less expensive and more reliable,
without changing the requested chemistry or accepting invalid final geometry.
The motivating user case is roughly 140 units, several days of runtime, then
geometry failure. Its archive/error details have not been supplied; the cause
has not been diagnosed. Do not equate geometry failure with nonconvergence.

Start with an opt-in mode for automatic construction and ensemble archive replay.
Preserve existing explicit/native/legacy behavior by default. Keep topology
search, targets and chemical operations unchanged. Implement local growth and
bounded recovery within a running replay; this is not persistent checkpoint/resume,
parallel construction, conformational sampling, or a new force field.

This extends the [agreed plan](automatic-builder-plan.md), not its already
implemented topology/search steps. Use [the module guide](../../polymer_analysis/src/MakroLyzer/builder_modules/LIGNIN_MODULES.md)
and [GLOSSARY.md](../../GLOSSARY.md) for responsibilities and terminology.

## Evidence and limits

The shared optimizer currently allows all atoms to move. Growth relaxes after
each addition; resinol, both spirodienone directions and both dibenzodioxocin
directions also optimize complete trial products internally. Handling only the
outer growth relaxation leaves those expensive calls unchanged.

The [previous measurements](performance/README.txt) include a fixed-atom probe:
12-unit baseline 22.020 s, local 17.495 s, both accepted. This single small case
is not proof of useful large-strand acceleration. The probe selected the highest
monomer ID within a 4-Angstrom neighborhood; it did not correctly generalize to
multiple incoming units, changed precursor participants or whole-motif selection.
It also applied noise to frozen coordinates before fixing them. Do not copy it
into production or extrapolate its timing to 140 units.

The existing intermediate_iterations cap remains independent. It reduced one
30-unit ensemble replay from 133.935 to 35.343 s, including fewer retries, but a
smaller cap failed. Prior 78-unit replays failed despite an originally successful
archive; pin Python/RDKit/code versions when comparing strategies.

## Implementation sequence

### 1. Establish reproducible measurements and failure diagnostics

Extend the existing profiling harness rather than create another benchmark
framework. Replay saved plans without rerunning topology search. Inventory strand
sizes and motifs; record code, Python/RDKit versions, seeds and all budgets.
Separate field construction, minimization, connector trials, growth, final UFF,
validation and whole-strand retries. Record wall time, optimizer/iteration counts,
movable/total atoms, failed step/linker, and exact rejection reasons.

Reuse saved small successful plans and the existing 30-unit and 78-unit cases.
When available, inspect the user's failed ensemble archive and select its actual
large strand. Otherwise create a clearly labeled synthetic 140-unit plan through
public growth operations; success there cannot establish a fix for the user case.
Do not launch another unbounded days-long baseline. Use measured prefixes first,
then supervised, time-limited benchmark processes with timeout recorded as an
incomplete result, never as success or a numeric speedup. Run timing comparisons
sequentially without overlapping tests/builds.

Deliverable: baseline table and reproducible commands in performance/README.txt.
The missing user archive blocks confirmation of that specific failure, not the
initial implementation and small-plan validation.

### 2. Add correct constrained UFF support at the shared optimizer seam

Keep selection policy in lignin; give the shared optimizer a small optional
interface for movable graph-node IDs. No selection means the current optimizer.
Map graph IDs to RDKit indices explicitly. Build the intact molecule, retain
interactions with fixed atoms, and use RDKit fixed points for the complement.

Apply coordinate noise only to movable atoms, in both the ordinary minimization
and the strained-bond retry. Frozen coordinates must remain exactly unchanged.
Preserve copy semantics, deterministic seeds, units and iteration limits. A
constrained-convergence record must identify its scope; it cannot masquerade as
unrestricted final convergence. Ordinary/global calls retain their behavior.

Use a scoped policy in the existing optimization context to supply selections to
internal placement calls as well as growth calls. The builder supplies explicit
current-step participant IDs before connector dispatch. Do not infer the incoming
units from the largest monomer ID or change every connector's public interface.
Every candidate product computes its own spatial neighborhood from its actual
coordinates; no cached node-index mapping across chemically different products.

Deliverable: correct shared primitive and real small-molecule regression tests.

### 3. Select a chemically complete local region and integrate growth

Implement the selection policy in a focused lignin module (proposed
lignin/relaxation.py), shared with recovery. Initial benchmark policy:

- Core: all incoming units, the actual attachment unit, and existing provider
  units affected by the operation, including reused precursors/partners. Derive
  these from explicit participant/site identities and actual topology edits.
- Include one shell of neighboring units through interunit bonds.
- Include whole units having atoms within a provisional 6 Angstrom of the core.
  This is spatial inclusion for mobility, not a nonbonded interaction cutoff.
- Include complete affected cyclic motifs and their closure participants; never
  select only part of an aromatic ring or leave a changed closure atom fixed.
- Include attached hydrogens/new atoms. Do not recursively flood all spatial
  contacts or every overlapping ether motif into the movable region.

Evaluate the provisional shell/radius against measured cases before settling
production constants. If motif completion requires a large region, report its
actual size rather than silently omit required atoms. Use the existing spatial
indexing dependency. No artificial bonds, fragment capping or chemistry changes.

Select local mode only for placement and intermediate growth. Seed-only and final
UFF remain unrestricted. Reuse intermediate_iterations as its current per-call
ceiling. Validate topology after each realized addition as before.

Deliverable: opt-in growth covering ordinary, composite and branched additions,
including internal connector trials, with unchanged global mode.

### 4. Recover a failed addition without replaying the entire prefix

Before each addition, retain a private snapshot of the accepted coordinate and
verification state. Perform each trial on fresh copies of that snapshot. Commit
only the accepted product, including any moved old atoms and topology bookkeeping.

Use a bounded initial schedule of at most three local trials per addition: the
normal placement, a deterministic torsion/placement alternative, then that
alternative with a wider region (two interunit shells and provisional 10 Angstrom).
This schedule and its radii are experimental constants, not a promise of success.
Reuse existing supported placement alternatives; preserve intrinsic ring closures.
A local constrained iteration limit alone need not reject a finite usable seed;
use explicit chemistry/bond/clash checks to decide whether to recover or continue.
Refactor shared geometry checks rather than duplicate acceptance formulas, and
never label such intermediate validation as final accepted geometry.

Bound aggregate optimizer calls/iterations per addition as well as local trial
count, including internal connector candidate optimizations and strained-bond
retries. Calibrate that finite allowance in the prefix benchmarks. In local mode,
use a deterministic clash-ranked candidate shortlist if needed to fit the budget;
record skipped candidates and budget exhaustion. Do not silently run an unbounded
sequence of inner trials or change global-mode candidate selection.

Log which criterion failed and local recovery effort. After this finite schedule,
propagate failure to the existing bounded whole-strand/candidate fallback. Existing
outer attempt counts keep their meaning; new local counts are additional effort,
not hidden retries. Derive local seeds from stable attempt/step/trial identities;
leave existing global-mode seed behavior unchanged.

Deliverable: recoverable additions preserve the already built prefix; exhausted
local recovery still produces honest geometry failure and theoretical diagnostics.

### 5. Control broader relaxation and check the runtime benefit

Start with local intermediate passes and the existing full final UFF. Measure
final UFF separately: moving the bottleneck to the end is not a successful runtime
fix. If progressive strain requires broader cleanup, compare one bounded wider
pass on recovery and periodic whole-strand relaxation experimentally; add only
the schedule supported by the measurements. Do not add frequent global passes
merely as a precaution.

Where minimization can consume long stretches, investigate short iteration chunks
with unchanged convergence tolerances and explicit accounting of the total
iteration allowance. Check a wall-time budget between chunks and save a failure
reason on exhaustion. This is a soft time limit: a native call or field build
cannot be interrupted by that check. Strict termination requires an isolated
worker process; keep that separate unless measured cases require it. A budget
exhaustion never means convergence. Keep final acceptance unrestricted.

If fixing atoms yields insufficient gains, record the bottleneck before pursuing
a second-stage local force-field calculation. That would need correct bonded
terms across the region edge and interactions with the environment; arbitrary
subgraph extraction/capping is outside this first implementation. No automatic
switch to a reduced interaction model or weaker scientific checks.

Deliverable: an evidence-based decision to retain, tune or extend this mode.
No absolute runtime/speedup promise before successful end-to-end measurements.

### 6. Expose settings, persist diagnostics and document behavior

Proposed minimal user setting: [geometry] relaxation = "local" or "global",
with missing/old archives interpreted as "global". Keep tuning constants private
until benchmarks establish a need for configurable controls. Validate unknown
modes/types at input normalization, before search. Reuse the same normalization
for saved ensemble replay. Local mode must not affect topology-only runs.

Persist normalized mode and replay policy/version so future replay is interpretable.
Record local trial/region/scope/timing/termination diagnostics without inserting
callbacks or mutable policy objects in JSON. Update strict archive validation
alongside each new optional record; old version-1 archives must still load and
retain global behavior. New archives are not promised readable by older software.
Report-only, failed geometry and cached successful strands retain existing rules;
source archives are never overwritten and failed coordinates never export as
successful XYZ. Local caches may not mix incompatible policies.

Extend live status with local trial, movable/total atoms, wider recovery and final
global relaxation. Existing recent-time growth estimates may become stale after
a region expansion; reset/relabel them and continue excluding final UFF/retries.

Update LIGNIN_MODULES.md in the same source change, including the proposed module
only when it exists; also update examples, user guide, both code overviews,
performance notes and the agreed plan's implementation status.

## Verification and release criteria

Exercise real builder/input/archive entry points and reachable chemical states:

- Default global behavior and old archive round trips; malformed new inputs fail
  before search/optimization. Topology-only never enters UFF.
- Frozen atoms exactly unchanged through ordinary and strained-bond retry paths;
  movable atoms can relax. Noncontiguous graph IDs map correctly.
- Branched attachment to an older unit; multiple incoming units; changed precursor
  and cyclic motifs in both directions. Internal placement optimizations observe
  the same policy. Neither topology nor monomer bookkeeping changes.
- Failure rollback, widened region, deterministic seeds, exhausted local budgets,
  final unrestricted convergence and unchanged whole-ensemble fallback/cache rules.
- A constrained-converged intermediate structure cannot bypass final full-UFF,
  finite-coordinate/energy, bond-length and severe-clash checks.
- Local-mode archives reload/replay through strict validation; reports/progress
  distinguish local recovery from full strand retries. Global results stay compatible.

Run relevant tests from polymer_analysis/ with python -m pytest test/<files>, then
python -m pytest test after integration. Follow README installation with test and
builder extras. Use real RDKit/UFF integration cases; inject documented optimizer
failures only at the optimizer seam while preserving chemistry contracts.

Benchmark the same saved plans/settings across global, capped-global and local
modes. Use fixed seed sets (at least three for comparisons beyond a prototype),
pin environment, and compare geometry acceptance rate, accepted-run wall time,
timeouts, total work including failed attempts, and final-pass cost. Report every
failure; a quick failed run is not an acceleration result. Keep large benchmarks
outside the routine test suite. Large-strand reliability is validated only after
the actual failed case, when supplied, succeeds repeatably with all checks intact.

Steps 1–3 form the implemented first reviewable checkpoint. Next add recovery and
runtime policy after that checkpoint, then expose the completed mode. If the
initial mode has no useful benefit, retain the measurements and reconsider the
strategy rather than present the feature as a large-strand solution.

## References

- [RDKit fixed points and UFF positional constraints](https://rdkit.org/docs/source/rdkit.ForceField.rdForceField.html):
  constrained minimization support; not evidence of large-lignin speedup.
- [Rappé et al., UFF](https://doi.org/10.1021/ja00051a040): underlying force field.
- [Earlier probes](performance/probes/local_relaxation_probe.py): diagnostic code
  only; limitations described above.

## Comments

2026-12-11: User requested a plan before implementation. Missing large-run
failure details remain a validation dependency, not a reason to block initial work.
