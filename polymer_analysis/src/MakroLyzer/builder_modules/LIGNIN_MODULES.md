# Lignin modules

Current responsibilities and main entry points. A strand is one connected lignin
molecule, including its branches. Topology means atoms, bonds and bond orders;
coordinates are added during 3D replay.

A code overview with strand-growth and ensemble-search algorithms is available in
[English](../../../../docs/source/builders/02LigninCodeEN.rst) and
[German](../../../../docs/source/builders/02LigninCode.rst).

## Overall workflow

```mermaid
flowchart LR
    Growth["lignin.growth: theoretical strand"] <-->|"save / load"| Plan["lignin.plan: native JSON"]
    Plan --> Builder["lignin.builder: 3D replay"]
    Builder --> XYZ["XYZ coordinates"]
    Growth -->|"place=False"| Logic["lignin.connections"]
    Builder -->|"place=True"| Logic
    Growth --> Statistics["lignin.statistics: strand / ensemble measurements"]
    Statistics --> Targets["lignin.targets: constraint checks and fit score"]
    Targets --> Search["lignin.search: bounded ensemble search"]
    Search --> Growth
    Builder --> Ensemble["lignin.ensemble: automatic orchestration / JSON results"]
    Ensemble --> Search
    Ensemble --> Geometry["lignin.geometry: retry torsions / acceptance checks"]
    Input["lignin.input: editable TOML / JSON"] --> Builder
    Ensemble --> Output["lignin.output: run folder / Markdown / SVG"]
```

The growth model and the 3D builder use the same chemical operations. The builder
also runs UFF and verifies the realized chemistry against the saved topology.

## Package layout

```text
builder_modules/
    BuilderBase.py, BuilderMain.py, builder_registry.py
    globalHelpers.py, template_io.py      # shared builder infrastructure
    lignin/
        builder.py                       # registered entry point
        growth.py, plan.py               # theoretical strands and persistence
        statistics.py, targets.py        # measurements and target validation
        search.py, sampling.py           # bounded ensemble generation
        ensemble.py, geometry.py         # 3D orchestration and acceptance
        progress.py                      # live terminal stages / elapsed time
        diagnostics.py                   # durable plans and optimizer events
        relaxation.py                    # experimental local UFF region selection
        placement.py                     # full/staged trial evaluation and warm starts
        guarded.py                       # experimental guarded intermediate UFF
        input.py, output.py              # user inputs and run bundles
        schematics.py                    # H/G/S unit and motif-colored diagrams
        helpers.py, monomers.py          # lignin atom utilities and H/G/S loader
        connections/                     # chemical operations and placement
        templates/                       # labeled monolignol data
        examples/                        # editable TOML input
```

Each builder owns its chemistry, templates and examples in its own package.
To add a builder, implement the existing `Builder` interface in a sibling
package and register its factory in `builder_registry.py`; add its CLI arguments
and package-data patterns as needed. Shared infrastructure stays in the parent.
Python imports now use `MakroLyzer.builder_modules.lignin`, for example
`from MakroLyzer.builder_modules.lignin.builder import LigninBuilder`.
CLI commands and saved plan/ensemble JSON formats are unchanged.

## Main modules

### [lignin/growth.py](lignin/growth.py) — construct and manage the theoretical strand

`LigninStrand` owns the current coordinate-free graph, monomer/atom identities,
main and branch heads, path ancestry, motif instances and construction history.

- `availability()` and `eligible_additions()` trial complete chemical operations
  on private copies and return compatible sites, linkers and incoming types.
- `add()` commits an eligible addition and updates heads/history; failure leaves
  the previous state intact. `copy()` makes an independent candidate.
- Optional `ralph_rules` checks the C4–OH group on the C5-side biphenyl ether
  provider and the Cα/Cβ dibenzodioxocin bridge. Trial products must preserve
  the OH on both previously protected and newly protected units, in either
  construction direction. `ralph_rule_violations()` inspects existing topology.
- `paths`, `motifs`, `history`, `whole_branches` and head properties expose the
  recorded state. Whole branches include nested descendants.
- `describe()` delegates current strand measurements to `lignin.statistics`.
- `search_ensembles()` exposes bounded ensemble generation through `lignin.search`.
- `save()`, `load()`, `to_dict()` and `from_dict()` delegate persistence to
  `lignin.plan`. Growth and availability queries run no geometry optimization.

### [lignin/search.py](lignin/search.py) — sample and rank theoretical ensembles

Implements the growth model's `search_ensembles()`: seeded randomized growth,
small batches of chemically validated trials, partial-target guidance and
bounded checkpoint backtracking/restarts. Every trial calls the production
`LigninStrand.add()`; all trials, including rejected/unselected ones, count
toward the proposal budget. Strands may have different sizes. Composite unit
counts and temporary spirodienone precursors are accounted for explicitly.
`lignin.sampling` biases proposals by remaining count deficits before chemistry;
canonical categories and directional operations do not gain probability from
extra type combinations. Batches seek the requested number of valid alternatives
under a local trial cap of eight times that number and the global trial budget.
Unmet fits alternate fresh attempts with suffix regrowth of a retained strand;
prefix replay uses the same public additions and counts toward the global budget.
`refinements`/`improvements` record that effort. Seeds and regrown prefixes
carry the request's `ralph-rules` policy. Older archives without these
counters still load.
Each attempt remembers its best complete trial while exploring smaller
additions, preserving a valid fallback without favoring early composites.

Only complete, hard-valid ensembles enter the candidate pool. Final ranking
uses `LigninTargets.evaluate()`, with all-tolerances-met first, then weighted
error. Deduplication uses labeled graph isomorphism over chemistry, motif
ownership and path designation, ignoring raw IDs, operation history and strand
permutation. Hashes only prefilter exact comparisons.

`SearchResult` exposes status, best-first `candidates`, `best`, normalized
request/settings and actual effort/termination diagnostics. `EnsembleCandidate`
exposes an ID, independent `strands` and a final `report` snapshot. Native strand
plans can be saved/replayed already; search itself runs no geometry and does not
persist an automatic ensemble result; `lignin.ensemble` handles that workflow.
`normalize_search_settings()` validates configuration before generation. Results are heuristic, bounded by the
recorded budgets; exhaustion is not a proof of chemical infeasibility.

### [lignin/sampling.py](lignin/sampling.py) — discrete count preferences for proposals

`SamplingGuide` computes preferred origin and final canonical motif counts,
fitting tolerance intervals and weighted errors with small convex integer
allocations. It accounts for motif denominators and one-/two-unit stoichiometry
using the shared operation catalogue. These counts guide sampling only; they
do not establish chemical feasibility or replace final descriptor evaluation.
`origin_weights()` handles ordered incoming assignments without multiplication
of sampling probability for composite representations. `motif_weights()` favors
remaining deficits while allowing temporary spirodienone ether precursors.
Small positive weights keep chemically necessary soft-count alternatives reachable.

### [lignin/statistics.py](lignin/statistics.py) — measure strands and ensembles

`describe_strand()` and `describe_ensemble()` provide the single implementation
of formula/mass, H/G/S origin fractions, final canonical motif ratios,
cycle-aware branching density and whole-side-branch sizes. Ensemble moments
are Mn, Mw (g/mol) and dispersity. Counts and whole branches are pooled rather
than averaging strand percentages or means. Missing motifs/branches give null
fractions/mean sizes. These functions read validated growth state without UFF.
Ensembles require distinct strand IDs and represent each molecule once.

### [lignin/targets.py](lignin/targets.py) — validate requests and evaluate fit

`LigninTargets` owns exact unit/strand counts, hard allowed chemistry, optional
ensemble targets, tolerances and priorities. `from_dict()`/`load()` validate
`lignin-targets` version 1 input; `to_dict()` returns normalized JSON data.
Validation checks integer compositions, ratio/mass interval consistency,
one-strand dispersity and conservative composition/stoichiometry mass bounds.
It does not prove that every accepted request has a realizable chemical fit.
Optional `ralph-rules` is a boolean hard constraint, defaulting to false.

`evaluate(strands)` calls the shared statistics and reports requested/actual
values, hard failures, each tolerance result and weighted squared normalized
error. An undefined requested metric fails explicitly. Two supplied mass moments
derive the third for reporting without adding another objective. This module
does not generate candidates or run 3D construction; search consumes it.

### [lignin/plan.py](lignin/plan.py) — save, restore and validate strand plans

Defines native JSON mode `lignin-plan`, schema version 1. Stores the explicit
graph as well as IDs, paths, heads, motifs, operation history and allocation
counters. Loading checks their consistency without running UFF, then restores
the saved graph and additional attributes. Saves protect existing files by default.
Restricted plans retain `ralph-rules = true` and recheck the policy during load.

`matching_atoms()` verifies formula, unit/site identities, connectivity and bond
orders, mapping theoretical atom IDs to replayed IDs. The builder uses it to
check 3D replay even when atom allocation differs.

### [lignin/builder.py](lignin/builder.py) — coordinate recipe validation and 3D replay

`LigninBuilder` accepts commented automatic TOML settings, native branched plans,
legacy linear recipes, automatic JSON and saved `lignin-ensemble` archives,
or Python request dictionaries.

- `validate_recipe()` checks the appropriate input format and prerequisites.
- `build_structure()` normalizes construction steps, loads fresh templates,
  invokes connectors at explicit target IDs and relaxes products with UFF.
- Automatic inputs and saved ensembles delegate to `lignin.ensemble`; they return a structured result.
  Explicit inputs retain their single-graph return. `replay_plan()` is the shared
  native replay entry point, with optional retry torsions before relaxation.
- Native replay verifies chemistry and transfers coordinates onto saved atom IDs.
  By default final nonconvergence raises without writing XYZ or changing the saved plan.
  Automatic `require_convergence=false` requests instead permit a checked native
  iteration-limit result with explicit output warnings.
- Automatic replay checks each relaxed addition before committing it. A failure
  retries the same operation once from the previous checked coordinates in
  memory. Exhaustion returns to the ensemble's strand-attempt budget. A final
  optimizer error or invalid final geometry retries once from the checked
  complete strand when growth has completed.
- `render_output()` writes explicit graphs as XYZ or delegates automatic
  run-folder/coordinate/report output to the structured result. Native graphs retain
  plan/verification metadata.

### [lignin/diagnostics.py](lignin/diagnostics.py) — durable run diagnostics

When an automatic run has an output directory, saves the search data and
replayable candidate strand plans before geometry. Appends per-attempt UFF
start/finish events, timing and geometry checks on the returned growth and
final results. Saves both final passes if final UFF is retried and, once per attempt, the input
topology and pre/post-relaxation coordinates of the first invalid growth
result. These snapshots are diagnostic,
not accepted output or a general checkpoint/resume mechanism. Existing folders
are preserved; an interruption during search precedes diagnostic creation.

### [lignin/progress.py](lignin/progress.py) — live terminal status

CLI builders enable flushed stderr status lines by default; Python callers opt
in with `LigninBuilder(..., progress=True).run()`. `BuildProgress.active()` scopes
reporting and a 30-second heartbeat to one run, cleaning up on success or error.
Search reports its actual budget counters and best target-fit status. Ensemble
replay adds candidate, strand, unit count, attempt and validation/failure details;
strand replay reports growth and final UFF. Output and final status are explicit.
`globalHelpers.optimization_observer()` observes optimizer entry independently
of optimization traces, preserving chemistry, budgets and deterministic seeds.
After three completed additions, recent wall time per added unit estimates
remaining growth only. Later steps may be slower; final UFF and retries are
excluded. It is not a calibrated whole-run ETA. Heartbeats may be delayed while
native calls hold Python's GIL. Reporting is transient and adds no archive fields.

### [lignin/relaxation.py](lignin/relaxation.py) — experimental local intermediate UFF

`LocalRegion(prefix, target_id, incoming_ids)` selects movable graph-node IDs for
one addition and each actual internal connector trial. Policy version 1 includes
all incoming/target/chemically changed provider units, one bonded unit shell,
whole-unit contacts within 6 Angstrom of the core, and complete intersecting
rings. Contact expansion is not recursive; complete units include hydrogens.
All atoms and their interactions remain in the force field; this is a mobility
restriction, not a local force-field calculation. `optimization_region()` scopes
the selector around placement and growth without changing connector interfaces.
`optimize_structure(..., movable_nodes=...)` maps graph IDs to RDKit indices and
fixes the complement, including during both coordinate-noise/retry paths.

Automatic inputs and archive replay opt in with `geometry.relaxation="local"`;
missing mode remains global. Settings persist local policy version 1. Explicit
native/legacy Python replay can opt in via `LigninBuilder(..., relaxation="local")`.
A local intermediate minimum never replaces final unrestricted UFF or passes final
acceptance alone. Traces record scope and movable/fixed counts; optional
`optimization_trace(timings=True)` records per-call, force-field and minimization
wall times for profiling without changing ordinary deterministic trace records.
Progress shows movable/total atoms. Large-strand speed/reliability are unproven;
step recovery, region widening and replay time limits remain planned in the
[local geometry plan](../../../../.scratch/lignin-builder/local-geometry-plan.md).

A standalone [optimizer profiling checkpoint](../../../../.scratch/lignin-builder/performance/optimizer-profiling/README.md)
captures real pre-UFF inputs and compares native UFF minimization with a SciPy
L-BFGS-B prototype using unchanged UFF energies/gradients and free coordinates.
It also measures native energy/gradient calls through optional diagnostic symbol
interposition. This is research tooling under `.scratch/`, not a production
optimizer backend; final native UFF and geometry acceptance remain required.
The [conditional recovery follow-up](../../../../.scratch/lignin-builder/performance/optimizer-profiling/guarded/results.md)
resolves the captured nearly linear 14-unit failure using a guarded native
preparation retry, with an original-input native fallback. All six captured
inputs pass final checks in that experiment. Subsequent
[whole-plan validation](../../../../.scratch/lignin-builder/performance/optimizer-profiling/whole-plan/results.md)
passes 36 jobs across three seeds and both relaxation modes at 8–16 units, but
the guarded method needs 23 strand attempts versus 18 native attempts. Aggregate
time differs by only 1.1%; native final convergence/recovery offsets intermediate
savings. The subsequent [final-stage study](../../../../.scratch/lignin-builder/performance/optimizer-profiling/final-stage/results.md)
finds that one uninterrupted native final pass with a 3000-iteration ceiling,
combined with guarded intermediate optimization, avoids the captured final
failures. All 18 candidate jobs pass on their first attempt; measured total time
is 37.2% below the shared native controls on the 8–16-unit workload. Native
force/energy tolerances remain unchanged. This is diagnostic research, with
larger 20/40-unit validation required before production integration/defaults.

The [manual validation runner](../../../../.scratch/lignin-builder/performance/optimizer-profiling/large-validation/README.md)
sets up the next 20/40-unit comparison with equal 3000 first-final ceilings for
both methods. It reuses the bounded replay worker, records all process effort,
preserves source/plan hashes, supports resume and writes compact summaries.
Pilot and later stages are launched explicitly by the user; preparing the runner
does not establish larger-strand acceptance or speedups.

### [lignin/placement.py](lignin/placement.py) — full/staged placement evaluation

`placement_evaluation()` scopes a policy around one addition. `select_placement()`
compares complete resinol, spirodienone and dibenzodioxocin products in both
directions. Default `full` retains original trial order, energy ranking and
resinol's unconditional second pass. Opt-in `geometry.placement="staged"` (policy 1)
screens all trials for at most 100 iterations, ranks finite bond/clash quality
before energy, refines the best two, and widens to remaining trials if needed.
Resinol's second refinement pass is conditional on poor quality/nonconvergence.
Per-call iteration ceilings still respect intermediate_iterations and the builder
maximum. Trace phases are screen/refine/retry, without resetting the noise stream.

Connectors retain the winning initial placement protocol. After complete topology
is committed, `use_relaxed_placement()` verifies and maps the winning relaxed
whole product onto a coordinate copy for staged growth or guarded full-placement
recovery. Atom labels and bonds come from the committed topology.
Native Python accepts placement="staged"; automatic/archive inputs persist mode
and policy version with old archives defaulting to full. Live status/report output
identify staged work. `validate_geometry(require_final=False)` supplies intermediate
ranking only; default final validation still requires unrestricted convergence.
This changes candidate/conformation selection, not UFF or final tolerances.

### [lignin/input.py](lignin/input.py) — editable input and packaged example

`read_lignin_input()` parses commented TOML and adds version/mode fields before
the existing automatic-request validation. JSON delegates to the existing reader.
`write_example()` copies [examples/lignin.toml](lignin/examples/lignin.toml) without
overwriting a user file. The template is packaged and exposed through
`--lignin-example`. Python 3.11+ uses tomllib; older builder installations use
the conditional tomli backport.

### [lignin/ensemble.py](lignin/ensemble.py) — automatic replay, fallback and result persistence

`normalize_request()` validates plain `lignin-targets` or configurable
`lignin-automatic` version 1 input before search/geometry. `build_ensemble()` runs
the growth search, attempts complete ranked candidates with bounded fresh-strand
retries, caches identical successful native plans and recomputes the selected
ensemble's fit. Geometry success is independent of target-fit success.
`replay_ensemble()` takes a validated archive and builds its selected ensemble
(or its best theoretical candidate after geometry failure) without search.
Only that candidate enters the new result, with original search effort and fresh
geometry/output records. `_realize_ensemble()` shares bounded retries and geometry
validation between search results and archive replay. `geometry.optimizer =
"guarded"` opts into guarded intermediate UFF proposals; native remains the
default. With global relaxation and full placement, a rejected growth proposal
can reuse the already-relaxed winning placement if it passes chemistry and geometry
checks. Attempt traces record trials, placement recovery, native fallbacks and
final recovery.
Native unrestricted UFF and the existing geometry validator certify results;
the builder iteration limit controls the first final, and recovery is capped at
500 intermediate and 1500 final iterations. Optional
`geometry.intermediate_iterations` caps placement/growth UFF calls within each
replay trace; seed-only and final relaxation keep the full builder limit. The
full per-step budget remains the default. Archives persist the cap, and older
archives without it retain their original behavior. Conformations and retry
success may change; chemistry and geometry checks remain; final convergence follows the request policy. Empty or inconsistent
archives are rejected before construction; source archives remain untouched.
Saved retry settings are reused, geometry is enabled unless topology-only is
requested, and the current builder supplies the UFF iteration limit.

`LigninEnsembleResult` owns versioned `lignin-ensemble` JSON: requests, settings,
effort, retained native plans/fit reports, selection, all geometry attempt records,
selected verified coordinates, output paths and software provenance. `data` and
`graphs` return independent snapshots. `save()/load()/from_dict()` preserve and
validate chemistry, reports, references and geometry without running UFF.
`render()` writes only verified successful XYZ files and a protected JSON report;
failed runs retain theoretical plans/diagnostics. Loading is not checkpoint resume.
`write_run()` delegates a fresh complete run folder to `lignin.output`. Automatic
CLI runs use this path; existing low-level Python render/save behavior remains.

### [lignin/output.py](lignin/output.py) — readable run bundles and chemical SVGs

`write_run()` creates a non-overwriting folder with `structures/`, `structure-vis/`,
`report.md`, `info.txt` and `construction-histories/`. The latter contains the
complete ensemble archive (default `ensemble.json`) and `strandX.json` native
plans for each reported strand, replayable directly by the build CLI. After
geometry failure these match the displayed theoretical candidate; exhausted
search writes only the ensemble archive. Report links use these nested paths.
Custom ensemble archive names cannot use the reserved `strandX.json` pattern.
It uses existing fit reports/descriptors and saved plans. The target comparison comes first,
then ensemble measurements, compact strand property tables and diagnostics.
Search diagnostics include brief explanations of each counter and the stopping reason.
Strand tables show mass/formula, composition, present motif counts and branching;
paths, heads, bond details and construction history remain in the JSON archive.
Displayed measurements have at most three decimal places without changing saved
precision; branching density explains the connections-beyond-two convention. Missing measurements
remain undefined; after geometry failure, displayed plans/statistics are explicitly
theoretical, with no failed XYZ export.

`draw_strand()` converts saved chemistry directly to an isolated RDKit molecule
and draws plain 2D SVGs with black atom symbols, no unit labels or caption,
and yellow highlights on interunit bonds.
No XYZ bond inference, stereochemistry inference or UFF is used, and saved 3D
coordinates stay unchanged. `format_report()` handles readable units, fractions,
deviations and relative file links. `info.txt` explains each artifact, including
the JSON archive's role for programmatic loading rather than everyday review.

### [lignin/schematics.py](lignin/schematics.py) — unit-level topology pictures

`unit_graph()` collapses final motif-owned atom bonds into actual unit adjacencies,
retaining composite cycles and motif categories. `draw_unit_schematic()` draws
H/G/S circles with bold labels sized to 90% of their diameter and consistently
colored connections with a legend in SVG;
seeded compact layout is schematic and never changes 3D coordinates.
The bounded SVG canvas and bottom legend keep labels readable on larger strands. Automatic run
folders include `strand_X_units.svg` in `structure-vis`, linked from
the report alongside the existing chemical drawings. `write_saved_schematics()`
loads a native plan, selected/reported ensemble or history directory without
search or UFF. CLI `--lignin-diagrams HISTORY` invokes this path; optional
`--lignin-output-dir` chooses the destination run. Existing SVG files receive
numbered suffixes. Invalid inputs are rejected before creating drawings.

### [lignin/geometry.py](lignin/geometry.py) — retry alternatives and geometry acceptance

`vary_incoming_torsions()` rotates new components around interunit bridge bonds,
preserving bond geometry and intrinsic closures while existing units stay fixed
before UFF. `validate_geometry()` checks convergence, finite coordinates/energies,
UFF-relative bond lengths and severe nonbonded clashes. Automatic
`geometry.require_convergence=false` allows native status 1 only when all other
checks pass; reports, XYZ comments and archives preserve nonconvergence warnings.
The 25% bond cutoff is a heuristic gross-distortion screen. Validation runs no
optimization; passing it does not establish experimental structural accuracy.

### [lignin/guarded.py](lignin/guarded.py) — experimental guarded UFF

`GuardedOptimizer` lives for one automatic strand attempt and is selected only
by `geometry.optimizer = "guarded"`. It evaluates intermediate movable atoms
with SciPy L-BFGS-B against the full RDKit UFF field, tries a bounded native
preparation after a rejected trial, and falls back to native UFF if needed.
It preserves fixed atoms, uses reproducible UFF noise and retains the native
strain retry. Warm starts are not certified final geometries. A failed native
final can trigger bounded recovery from the last pre-growth graph; every final
still needs the request's convergence policy and normal geometry checks. When
convergence is optional, a geometry-valid iteration-limit result does not trigger
recovery solely for nonconvergence. Trace records retain
the proposed trials, native fallback and final recovery budgets and validation.
The user's builder iteration limit controls the first native final; no ceiling
is raised automatically. Native remains the default. Conformations and runtimes
may differ, and scientific sampling equivalence has not been established.

### [lignin/helpers.py](lignin/helpers.py) — shared atom and geometry utilities

Finds labeled atoms within selected monomer IDs, reads coordinates, computes ring
centres/normals, aligns or rotates groups, and scores nonbonded clashes.
`attachment_tilts()` supplies bounded 30/60-degree cone alternatives after the original twist search fails; beta-O-4 and reverse
diaryl-ether placement pivot the incoming monomer around the existing attachment
atom, preserving the new bond length and incoming internal distances. Clear
original placements are unchanged; UFF determines final angles. Warnings remain
when all sampled placements clash.
`branch_nodes()` isolates a group across a noncyclic bond for movement or removal;
head/branch bookkeeping belongs to `lignin.growth`.

## [lignin/connections/](lignin/connections/) — linker chemistry and placement

| Module | Responsibility |
| --- | --- |
| [operations.py](lignin/connections/operations.py) | `LinkageOperation` and `LINKAGE_OPERATIONS` describe directional provider roles, incoming-unit counts, participating sites and shared motif categories. `apply_linkage()` validates identities, isolates inputs, dispatches the connector and sanitizes the complete chemical product. |
| [__init__.py](lignin/connections/__init__.py) | Exports shared operation entry points and individual connectors for callers. |
| [beta_O_4.py](lignin/connections/beta_O_4.py) | Beta-O-4 and reverse 4-O-beta chemistry, placement and alpha-OH creation/seeding. Forward placement tries bounded attachment tilts when twists clash. |
| [phenylcoumaran_beta_5.py](lignin/connections/phenylcoumaran_beta_5.py) | Beta-5 and reverse 5-beta coupling with the cyclic ether closure. |
| [resinol_beta_beta.py](lignin/connections/resinol_beta_beta.py) | Beta-beta coupling and both cyclic ether closures. |
| [biphenyl_ether_5_O_4.py](lignin/connections/biphenyl_ether_5_O_4.py) | Diaryl ether 5-O-4 and reverse 4-O-5 coupling. Reverse placement tries bounded attachment tilts when twists clash. |
| [spirodienone_beta_1.py](lignin/connections/spirodienone_beta_1.py) | Forward/reverse spirodienone, beta-ether precursor checks, dienone formation and cyclic ether closure. |
| [diarylpropane_diol_beta_1.py](lignin/connections/diarylpropane_diol_beta_1.py) | Forward/reverse retained acyclic diol construction, isolated-tail removal and alpha-OH creation. Coproducts are omitted. |
| [dibenzodioxocin_5_5_4_O_beta.py](lignin/connections/dibenzodioxocin_5_5_4_O_beta.py) | Both dibenzodioxocin directions: two new units, C5–C5 coupling and both ether closures. |

Within each chemistry module:

- `connect_*()` assembles the complete product, including interunit bonds, on
  copies of its inputs. `place=False` skips geometry.
- `edit_*_topology()` performs local atom/bond edits in place. Where OH creation
  supports coordinate seeding, theoretical callers disable that seeding.
- `place_*()` seeds coordinates and searches suitable orientations; some routines
  relax trial products internally. Geometry changes are enabled in 3D mode.

A directional **linker name** selects the operation. Its **motif** field groups
the resulting chemical structure independently of forward/reverse construction.

### [lignin/monomers.py](lignin/monomers.py) — H/G/S template loading

`LIGNIN_MONOMERS` lists supported origins; `load_lignin_monomer()` supplies fresh
labeled H/G/S graphs with IDs and optional coordinates to growth and replay.
It selects packaged `templates/` data and delegates parsing to shared
`template_io.load_template_graph()`.

## Shared builder infrastructure

| Module/resource | Responsibility in lignin building |
| --- | --- |
| [template_io.py](template_io.py) | Loads labeled XYZ templates and explicit bond tables through `load_template_graph()`; contains no lignin-specific templates or chemistry. |
| [globalHelpers.py](globalHelpers.py) | Reads JSON with duplicate-field rejection; `molecule_from_graph()` checks explicit chemistry without coordinates. `optimize_structure()` performs UFF; `optimization_trace()`/`optimization_stage()` collect all replay calls, internal minimizations and failures with local retry noise seeds. Optional intermediate iteration caps apply only to placement/relaxation
stages; traces record the effective limit after clamping to the builder maximum.
Ordinary calls retain prior deterministic behavior; scoped local regions and optional profiling timings are described above. |
| [BuilderBase.py](BuilderBase.py) | `Builder.run()` performs validation, construction and optional output. `BuilderOutputHandler` writes XYZ without overwriting existing files. |
| [builder_registry.py](builder_registry.py) | Creates the selected builder with output/iteration settings. Automatic and archive CLI requests default to a run folder named after the XYZ stem; native/legacy output stays compatible. |
| [BuilderMain.py](BuilderMain.py) | Runs registered builders and returns their results. |
| [lignin/templates/](lignin/templates/) | H/G/S template data; `*-topo.xyz` and `bonding-info.txt` provide labeled atoms and explicit connectivity. Supported operations are catalogued in `LINKAGE_OPERATIONS`. |
| [../graphs.py](../graphs.py) | Provides `GraphManager`, the underlying atom/bond graph representation. |

CLI dispatch starts in [MakroLyzer.py](../MakroLyzer.py), which prints the run
folder above `construction-histories/` and signals automatic search/geometry
failure after reports have been saved, using arguments from
[input_handling/readInput.py](../input_handling/readInput.py).

## Scope and follow-up

The agreed six-step automatic workflow is implemented. Search remains heuristic;
geometry uses bounded alternatives rather than exhaustive conformer generation.
GUI/manual editing, coupling independently grown strands, arbitrary loop closure
and a general checkpoint/resume engine remain outside the agreed scope. Follow
the [implementation plan](../../../../.scratch/lignin-builder/automatic-builder-plan.md)
and [user guide](../../../../docs/source/builders/01Lignin.rst) for conventions and usage.
