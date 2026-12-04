Lignin Builder
==============

Construct chemically checked H/G/S lignin strands, including branches, without
coordinates first. Save the theoretical plan, then build and relax its 3D
structure with RDKit's Universal Force Field (UFF) [1]_ [2]_.

.. note::

   **Available now:** explicit strand growth, connection queries, branched-plan
   save/load, verified 3D replay, ensemble measurements, target evaluation and
   bounded theoretical ensemble search, automatic 3D replay, candidate fallback
   and versioned ensemble reports; see
   :ref:`lignin-automatic-generation`.

Install the builder dependencies from ``polymer_analysis/`` in your MakroLyzer
environment: ``python -m pip install -e ".[builder]"``. See
:doc:`Installation details </01_Installation>`.

``H``, ``G`` and ``S`` denote p-coumaryl, coniferyl and sinapyl alcohol origins.
Each monolignol-derived unit keeps its own ID, including units inside composite
motifs. A **strand** is one connected molecule, including all its branches.

Quick start: edit a commented input file
----------------------------------------

.. code-block:: bash

   MakroLyzer --lignin-example
   # Edit lignin.toml to set your counts, allowed chemistry and optional targets.
   MakroLyzer -buildLignin lignin.toml --lignin-output-dir my-lignin

``--lignin-example`` copies an installed, commented TOML template into the current
directory. It protects an existing file; supply another filename if needed, for
example ``--lignin-example oak.toml``. The template is also available in the source
tree at ``polymer_analysis/src/MakroLyzer/builder_modules/examples/lignin.toml``.
TOML uses editable tables and comments; no JSON mode/version fields are needed.
Delete or comment optional targets to leave them unconstrained. Comments explain
units, fractions, tolerances, priorities, all seven motif targets and run budgets.

Automatic CLI runs create a new folder:

.. code-block:: text

   my-lignin/
     report.md                 # Start here: targets, actual values, deviations and strand details.
     info.txt                  # Explains every output.
     structures/               # Verified 3D XYZ files, one per selected strand.
     structure-vis/            # Labeled RDKit chemical drawings, one SVG per reported strand.
     ensemble.json             # Complete archive for later loading/validation.

Without ``--lignin-output-dir``, the folder uses the XYZ stem (default ``lignin``).
Repeated runs create ``my-lignin_1``, ``my-lignin_2``, etc., preserving earlier
results. The CLI prints the actual folder. ``report.md`` includes a target table,
ensemble measurements, each strand's formula/mass, composition, motif counts,
branches, monomer IDs, paths and construction history, with links to its files.
Percentages and percentage-point deviations are labeled explicitly.

The SVGs are plain 2D structures drawn from saved bonds, with black atom symbols
and yellow interunit bonds, without monomer labels or captions. They do not alter the 3D
coordinates or infer stereochemistry. Topology-only runs also produce drawings.
After total geometry failure, the report/drawings explicitly describe the best
**theoretical** candidate; no failed XYZ is exported. An exhausted search may have
no strands/drawings. ``info.txt`` explains these cases.

``ensemble.json`` is the complete machine-readable archive: parameters, native
plans/atoms/bonds, statistics, selected coordinates and detailed retry diagnostics.
Keep it to load and validate a run later. Normal review uses ``report.md``;
you do not need to read or edit the archive. Existing JSON requests remain
accepted, and explicit native/legacy recipe CLI output remains compatible.

.. figure:: ../figures/builders/01monolignols.png
   :width: 500
   :align: center
   :alt: H, G and S monolignols.

Build a branched plan
---------------------

Run this Python script in your MakroLyzer environment:

.. code-block:: python

   from MakroLyzer.builder_modules.ligninGrowth import LigninStrand

   strand = LigninStrand("G", monomer_id=1)
   strand.add("beta-O-4", "G")  # Add unit 2; main head becomes 2.
   strand.add("beta-O-4", "S")  # Add unit 3; main head becomes 3.
   strand.add(
       "biphenyl-ether-4-O-5", "G",
       target_id=2, start_branch=True,  # Start a branch with unit 4.
   )
   strand.add("4-O-beta", "H", target_id=4)  # Extend that branch to unit 5.
   strand.save("branched.json")

The resulting paths are:

.. code-block:: text

   1--2--3
      |
      4--5

Every strand has one **main head** and zero or more **branch heads**, stored as
monomer IDs. Without ``target_id``, ``add()`` extends the main head. Select a
branch head to extend that branch; select an existing unit with
``start_branch=True`` to start another branch. Other heads remain unchanged.
Branches can themselves branch. Failed additions leave the previous state intact.

``strand.main_head`` is now ``3`` and ``strand.branch_heads`` is ``(5,)``.
``strand.paths`` and ``strand.history`` retain ancestry and ordered construction
steps. ``strand.whole_branches`` includes all descendants of each primary side
branch: a three-unit branch with a two-unit offshoot contains five monomers.

Find eligible connections
~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

   view = strand.availability(strand.main_head)
   print(view.free_sites)
   print(view.possible_linkers)
   print(view.additions)  # Target ID, linker and compatible incoming types.

   choices = strand.eligible_additions(
       monomer_types=("G", "S"), linkers=("beta-O-4", "4-O-beta"),
       max_new_units=1,
   )

Queries try complete topology operations on private copies, checking actual
bonds, available functional groups and precursor requirements, then sanitizing
the product. They use no placement or UFF. ``free_sites`` lists sites usable by
at least one permitted addition under the query filters; some motifs require
several sites together. Three-dimensional feasibility is checked during replay.
``head_availability()`` includes blocked heads, which retain their IDs.

Save, reopen and build coordinates
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. code-block:: python

   restored = LigninStrand.load("branched.json")
   # Continue growth with restored.add(...), or inspect its available choices.

Native plans use ``mode: "lignin-plan"`` and ``schema_version: 1``. They preserve
explicit atoms/bonds, monomer IDs, heads, paths, motif roles and history. Use
``save()`` to generate this format. Existing files are protected; use
``save(path, overwrite=True)`` to deliberately replace one.

.. code-block:: bash

   MakroLyzer -buildLignin branched.json --lignin-file branched.xyz
   MakroLyzer -buildLignin branched.json --builder-max-iterations 3000

The builder replays explicit target IDs through the existing placement routines
and UFF. It checks atom/unit identities, formula, connectivity and bond orders
against the theoretical plan. Final native relaxation must converge; failure
leaves the plan intact and writes no XYZ. XYZ exports coordinates; the JSON plan
preserves the chemistry needed to reopen and continue growth.

.. list-table:: Builder command-line options
   :header-rows: 1
   :widths: 40 60

   * - Option
     - Meaning
   * - ``-buildLignin FILE``, ``--buildLigninFile FILE``, ``--lignin FILE``
     - Read automatic TOML settings or an existing JSON request/plan/legacy recipe. No structure/trajectory input is needed.
   * - ``--lignin-example [FILE]``
     - Copy the commented template (default ``lignin.toml``) and exit without building.
   * - ``--lignin-output-dir DIR``
     - Automatic run folder; default is the XYZ stem. Existing folders receive numeric suffixes.
   * - ``--lignin-file FILE``
     - XYZ basename within an automatic run's ``structures/`` folder; default ``lignin.xyz``. Explicit native/legacy requests retain their original path behavior.
   * - ``--lignin-report FILE``
     - JSON archive basename inside an automatic run folder; default ``ensemble.json``. ``report.md`` is always the readable report.
   * - ``--builder-max-iterations N``
     - Positive iteration limit per UFF minimization, including placement trials; default ``1500``.

Linker gallery
--------------

The first slide shows all seven motif structures using their usual forward
names. Arrows and arrow keys open the individual cards. **Monolignol A** is pink, **B** purple and **C** orange.
These are local chemical participants, independent of growth direction. The
H/G/S ticks assume the stated sites are still available. Drawings show specific
H/G/S examples, with yellow motif highlights and no assigned stereoisomer.

.. container:: linker-gallery

   .. raw:: html

      <div class="linker-gallery-controls" hidden>
        <button type="button" class="linker-previous" aria-label="Previous linker">&#8592;</button>
        <span class="linker-current" role="status" aria-live="polite" aria-atomic="true"></span>
        <button type="button" class="linker-next" aria-label="Next linker">&#8594;</button>
      </div>

   .. figure:: linkerVisualization/pics/linkers-overview.svg
      :figclass: linker-slide
      :width: 100%
      :alt: All seven motifs: beta-O-4, phenylcoumaran, resinol, spirodienone, acyclic diarylpropane diol, diaryl ether and dibenzodioxocin.

      All linker motifs

   .. figure:: linkerVisualization/pics/beta-O-4.svg
      :figclass: linker-slide
      :width: 100%
      :alt: Beta-O-4: A supplies phenolic O4; B supplies beta. Both permit H/G/S.

      ``beta-O-4``

   .. figure:: linkerVisualization/pics/phenylcoumaran-beta-5.svg
      :figclass: linker-slide
      :width: 100%
      :alt: Phenylcoumaran: A needs C5-H and free phenolic OH and permits H/G; B supplies alpha/beta and permits H/G/S.

      ``phenylcoumaran-beta-5``

   .. figure:: linkerVisualization/pics/resinol-beta-beta.svg
      :figclass: linker-slide
      :width: 100%
      :alt: Resinol: A and B permit H/G/S and each need an alpha-beta double bond and a free gamma OH.

      ``resinol-beta-beta``

   .. figure:: linkerVisualization/pics/beta-O-4_spirodienone-beta-1.svg
      :figclass: linker-slide
      :width: 100%
      :alt: Spirodienone trimer: A is the dienone precursor, B supplies alpha/beta, and C is A's beta-O-4 partner. All permit H/G/S.

      ``spirodienone-beta-1``

   .. figure:: linkerVisualization/pics/1,2-diarylpropane-1,3-diol-beta-1.svg
      :figclass: linker-slide
      :width: 100%
      :alt: Acyclic diarylpropane diol: A supplies C1 and loses its isolated tail; B supplies the diol backbone. Both permit H/G/S.

      ``1,2-diarylpropane-1,3-diol-beta-1``

   .. figure:: linkerVisualization/pics/biphenyl-ether-5-O-4.svg
      :figclass: linker-slide
      :width: 100%
      :alt: Diaryl ether: A supplies phenolic O4 and permits H/G/S; B supplies C5-H and permits H/G.

      ``biphenyl-ether-5-O-4``

   .. figure:: linkerVisualization/pics/dibenzodioxocin-5-5_4-O-beta.svg
      :figclass: linker-slide
      :width: 100%
      :alt: Dibenzodioxocin: A and C supply C5-H and phenolic OH and permit H/G; B supplies the alpha/beta bridge and permits H/G/S.

      ``dibenzodioxocin-5-5/4-O-beta``

Directional names and composite additions
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The same motif can be built from different participants. The table maps each
API name to the letters on its card. ``A → B`` means target existing A and add B;
parentheses give the ordered incoming tuple. Only chemically eligible choices
are accepted.

.. list-table:: Supported directional operations
   :header-rows: 1
   :widths: 65 35

   * - Linker name
     - Target → new monolignol(s)
   * - ``beta-O-4``
     - A → B
   * - ``4-O-beta``
     - B → A
   * - ``phenylcoumaran-beta-5``
     - A → B
   * - ``phenylcoumaran-5-beta``
     - B → A
   * - ``resinol-beta-beta``
     - A → B; the two roles are symmetric
   * - ``spirodienone-beta-1``
     - A → B; A–C beta-O-4 already exists
   * - ``spirodienone-1-beta``
     - B → (A, C)
   * - ``1,2-diarylpropane-1,3-diol-beta-1``
     - A → B
   * - ``1,2-diarylpropane-1,3-diol-1-beta``
     - B → A
   * - ``biphenyl-ether-5-O-4``
     - A → B
   * - ``biphenyl-ether-4-O-5``
     - B → A
   * - ``dibenzodioxocin-5-5/4-O-beta``
     - A → (C, B)
   * - ``dibenzodioxocin-4-O-beta/5-5``
     - B → (C, A)

For example, ``strand.add("dibenzodioxocin-5-5/4-O-beta", ("G", "S"))``
adds a G C5 partner (C) and an S alpha/beta bridge (B) to a compatible H/G
head (A). Both new units receive their own IDs; the last becomes the head.

Spirodienone [3]_ needs an existing beta-O-4 precursor. The acyclic diol is a
direct retained-product construction: only an isolated side chain may be removed,
and coproducts are omitted. See :doc:`linker-references` for structural sources.

Legacy linear recipes
---------------------

The existing sequence format remains supported:

.. code-block:: json

   {"monomer": ["G", "H", "S"], "linker": ["4-O-beta", "4-O-beta"]}

It grows from the last added unit. There is one fewer linker than monomer-list
entries; a dibenzodioxocin entry is a pair, for example
``{"monomer": ["G", ["G", "S"]], "linker": ["dibenzodioxocin-5-5/4-O-beta"]}``.
Forward spirodienone must immediately follow ``beta-O-4``; reverse spirodienone
must be followed by ``4-O-beta`` to supply its second new unit. Native plans
instead specify actual targets and complete operations directly.

Measurements and target evaluation
----------------------------------

Measure a strand with ``strand.describe()``. For an ensemble, use
``describe_ensemble(strands)`` from ``builder_modules.ligninStatistics``.
Give every strand a distinct ``strand_id`` when constructing it; monomer and
atom IDs may overlap between strands. Each strand represents one molecule.
Results are JSON-compatible dictionaries containing per-strand and pooled
counts, formulas, molar masses and branch measurements.

``LigninTargets`` validates requests and evaluates existing ensembles. Use the
search function below to generate candidates. Exact positive integer ``total_units`` and
``strand_count`` are required, with at least one unit per strand. Optional
targets have explicit tolerances and user priorities; omitted targets impose
no objective.

.. code-block:: python

   from MakroLyzer.builder_modules.ligninTargets import LigninTargets

   # Evaluate the five-unit branched strand constructed above.
   constraints = LigninTargets(
       total_units=5, strand_count=1,
       allowed_monomers=["H", "G", "S"],
       targets={
           "composition": {"G": {"value": 0.6, "tolerance": 0.05}},
           "branching_density": {"value": 20, "tolerance": 2},
           "mean_branch_size": {"value": 2, "tolerance": 0.5},
           "Mn": {"value": 900, "tolerance": 0.1, "priority": 2},
       },
   )
   report = constraints.evaluate([strand])
   print(report["status"], report["score"])
   print(report["actual"]["Mn"], report["actual"]["dispersity"])
   print(report["targets"])  # Requested/actual values and individual checks.

For JSON input, add ``"mode": "lignin-targets"`` and ``"schema_version": 1``
alongside the constructor fields, then call ``LigninTargets.load(path)`` or
``from_dict(data)``. ``to_dict()`` returns the normalized request. This format is
accepted directly by the build CLI with default search/geometry settings. Use
the automatic envelope below to configure those settings.

.. list-table:: Optional ensemble targets
   :header-rows: 1
   :widths: 35 65

   * - Target
     - Convention
   * - H/G/S composition
     - Fractions of monolignol-derived units, each counted once.
   * - Motif ratios
     - Complete named motifs; forward/reverse share a category and composite motifs count once.
   * - Branching density
     - Extra arms per 100 original monomers, with intrinsic cyclic regions reduced before counting junctions.
   * - Whole-side-branch size
     - Mean monomer count of primary side branches, including all nested descendants; depends on the designated main path.
   * - :math:`M_n`, :math:`M_w`
     - Number- and weight-average molar masses in g/mol, calculated from actual strand formulas.
   * - Dispersity (Đ)
     - Dimensionless :math:`M_w/M_n`; only two of these three mass statistics are independent.

Targets describe the ensemble; individual strands may differ in size and
composition. Target keys are ``composition``, ``motif_ratios``,
``branching_density``, ``mean_branch_size``, ``Mn``, ``Mw`` and ``dispersity``.
Each scalar uses ``value``, positive ``tolerance`` and optional positive
``priority`` (default 1). Composition and motif targets map category names to
these objects. Fractions use values from 0 to 1 and absolute tolerances:
``0.05`` means five percentage points. Mn/Mw tolerances are relative:
``0.05`` means 5% of the requested mass. Other tolerances are absolute, in the
units shown above. A mean branch-size target must be at least one monomer.

``allowed_monomers`` and ``allowed_motifs`` impose hard restrictions; omitted
lists allow all supported chemistry. Motif names accept directional aliases
and normalize to forward names; duplicate aliases are errors. An empty motif
list permits only seed strands. A zero fraction with a tolerance allows a
small nonzero fraction; use the allowed lists to forbid a category completely.
Partial motif targets retain the denominator of all final motifs. Consumed
precursors are excluded, and each composite motif counts once.

Branch density pools extra-arm counts over original unit counts. It collapses
parallel interunit bonds and contracts cyclic regions before counting
``max(degree - 2, 0)`` per region. Whole-branch sizes pool primary side branches
including nested descendants; their mean is null if no side branches exist.
Motif fractions are null when no motifs exist. Requested undefined observables
are explicitly unmet and the score is null, with a reason.

The score sums ``priority * (deviation / tolerance_width)**2``. Every target
also has its own tolerance check. Reports distinguish ``targets_met``,
``targets_not_met`` and ``hard_constraints_failed``; an aggregate score does
not override a missed tolerance or hard restriction. If numerical scoring
overflows, the score is null with a reason. Two supplied mass statistics derive
the third under ``derived_targets`` without adding another fitting objective.
Validation rejects malformed inputs and demonstrable contradictions, including
integer composition, incompatible mass intervals and conservative
composition/stoichiometry mass bounds. Passing validation does not establish
that a chemically realizable fit exists.

.. _lignin-automatic-generation:

Search for theoretical ensembles
--------------------------------

``ligninGrowth.search_ensembles()`` generates and ranks coordinate-independent
ensembles using the same chemistry and target evaluation. It samples monomer
types, directional operations, attachment sites, branching and allocation of
units across strands. Strand lengths can differ. This runs no placement or UFF.

.. code-block:: python

   from MakroLyzer.builder_modules.ligninGrowth import search_ensembles
   from MakroLyzer.builder_modules.ligninTargets import LigninTargets

   request = LigninTargets(
       total_units=8, strand_count=2,
       allowed_monomers=["G", "S"],
       allowed_motifs=["beta-O-4", "biphenyl-ether-5-O-4"],
       targets={
           "composition": {"G": {"value": 0.5, "tolerance": 0.05}},
           "dispersity": {"value": 1.2, "tolerance": 0.25},
       },
   )
   result = search_ensembles(
       request, seed=42, candidate_limit=10, keep=3, proposal_limit=1000,
   )
   print(result.status)
   print(result.diagnostics)
   if result.best is not None:
       print(result.best.report["actual"])
       for strand in result.best.strands:
           strand.save(f"candidate_{result.best.id}_strand_{strand.strand_id}.json")

``result.candidates`` contains distinct ensembles in best-first order.
Each candidate provides ``id``, independent strand copies in ``strands`` and a
final fit-report snapshot in ``report``. Saved strands can already be reopened
or replayed through the existing native-plan CLI. The search accepts a validated
``LigninTargets`` or a versioned target dictionary; use ``LigninTargets.load()``
to supply a target file. The persisted ensemble-result format and automatic CLI
workflow are described below.

.. list-table:: Search settings
   :header-rows: 1
   :widths: 30 15 55

   * - Setting
     - Default
     - Meaning
   * - ``seed``
     - 0
     - Nonnegative integer; reproduces results in the same software environment.
   * - ``candidate_limit`` / ``keep``
     - 20 / 5
     - Completed fresh or refined attempts considered for retention, including duplicates / maximum distinct retained ensembles.
   * - ``proposal_limit``
     - 5000
     - Total chemical addition trials, including invalid/unselected trials and replay of refinement prefixes.
   * - ``restart_limit`` / ``backtrack_limit``
     - 20 / 50
     - Failed attempts retried / checkpoint returns permitted per attempt. Zero disables the respective retry mechanism.
   * - ``trials_per_step``
     - 6
     - Desired valid alternatives before choosing a continuation. Each batch tries at most eight times this many chemical trials, within the global budget.
   * - ``exploration``
     - 0.2
     - Probability of choosing a random viable sampled continuation instead of the best guidance; range 0–1.
   * - ``branch_depth_factor``
     - 0.5
     - Branch-start sampling weight is this factor raised to attachment-path depth; extensions have weight 1. Range 0–1; zero skips nested starts, one removes depth bias.

Before chemical trials, growth sampling favors remaining monomer/motif deficits.
Discrete count preferences account for the original unit budget and two-unit
composite costs. They favor compatible tolerance intervals, then weighted error;
they are soft preferences, not extra chemical restrictions or a proof that a fit
is realizable. Canonical categories share sampling probability independently of
how many aliases or H/G/S assignments represent them.

Growth guidance compares shared observables, projecting partial masses by
final/current unit count. This projection guides sampling only; final reports
use actual product formulas. After an unmet completion, search alternates fresh
attempts with resampling a suffix of a retained strand. Prefixes are rebuilt
through the same chemical operations, and replay trials count toward the global
budget. Diagnostics include ``refinements`` and ``improvements``. Chemically
blocked growth can also backtrack or restart.
Composite additions reserve their actual unit count. Temporary beta-ether
precursors may occur when spirodienone is allowed, but a retained candidate
must satisfy every hard allowed-chemistry restriction in its final state.
Each completed attempt contributes its best sampled completion. A sampled
complete ensemble remains available as a fallback while guidance explores
smaller additions, so two-unit motifs do not win merely by finishing sooner.

Candidates meeting all tolerances rank first, followed by weighted normalized
error. Deduplication compares chemical topology, final motif ownership and path
designation, ignoring allocation IDs, construction history and strand order.
The search returns the best candidates found within its budget, with no claim
of global optimality or exhaustive coverage.

``result.status`` is ``targets_met``, ``targets_not_met`` (valid exact-size
candidates exist) or ``search_exhausted`` (none found, ``best`` is null).
Exhaustion does not prove infeasibility. ``diagnostics`` records actual starts,
restarts, trials, rejections, backtracks, completions, duplicates, largest partial
size and the stopping limit. Stopping and fit success are separate: reaching
the proposal limit can still leave successful candidates in the pool.

Automatic 3D construction and reports
-------------------------------------

For advanced JSON input, save the following as ``automatic.json``. The ``request`` is the same versioned
target object used above. ``search`` and ``geometry`` are optional configuration
sections in the ``lignin-automatic`` version 1 envelope.

.. code-block:: json

   {
     "mode": "lignin-automatic",
     "schema_version": 1,
     "request": {
       "mode": "lignin-targets",
       "schema_version": 1,
       "total_units": 6,
       "strand_count": 2,
       "allowed_monomers": ["G", "S"],
       "allowed_motifs": ["beta-O-4"],
       "targets": {
         "composition": {"G": {"value": 0.5, "tolerance": 0.05}},
         "Mn": {"value": 620, "tolerance": 0.1}
       }
     },
     "search": {"seed": 42, "candidate_limit": 10, "keep": 3, "proposal_limit": 1000},
     "geometry": {"enabled": true, "attempts_per_strand": 3, "max_candidates": 3, "seed": 0}
   }

.. code-block:: bash

   MakroLyzer -buildLignin automatic.json --lignin-output-dir my-lignin

This writes ``my-lignin/ensemble.json``, ``report.md``, ``info.txt`` and SVGs,
with verified coordinates as ``structures/lignin_frag0.xyz``, etc.
For a theoretical result only, add
``--lignin-topology-only`` or set ``geometry.enabled`` to false; no XYZ is written.
A plain ``lignin-targets`` file is also accepted, using default budgets.

Geometry defaults are enabled, three attempts per strand, at most five ranked
candidates and seed zero. ``--builder-max-iterations`` controls each UFF
minimization (default 1500), including internal placement trials. Each retry
uses fresh templates and a recorded deterministic seed. Later attempts vary
new components around interunit bridge bonds while keeping existing units fixed
before relaxation. Intrinsic ring closures are preserved. UFF starting noise
also varies. These are bounded alternatives, not an exhaustive conformer search.

Every realized strand must match its theoretical topology, converge, have finite
coordinates/energies, satisfy bond-length checks (within 25% of UFF equilibrium
lengths), and pass severe-clash screening (nonbonded distances at least 60% of
summed van der Waals radii, excluding bonded and 1–3 pairs). Passing these checks
does not establish experimental accuracy. Placement warnings, all optimization
calls and individual minimizations are retained in the attempt report, including
discarded internal trials. A failed trial alone does not invalidate a later
successful final geometry.

If a strand fails within its retry budget, the builder tries the next complete
ranked ensemble. Identical successful strand plans can reuse cached geometry.
The selected ensemble's target report is recomputed; a fallback may miss targets
that the first candidate met.

``lignin-ensemble`` version 1 JSON stores the normalized request, search/replay
budgets, effort and software provenance, all retained native plans and their fit
reports, selection, geometry attempts, verified selected coordinates and output
paths. It separates pipeline ``status`` from ``target_status``:

.. list-table:: Automatic result statuses
   :header-rows: 1
   :widths: 25 75

   * - ``status``
     - Meaning
   * - ``complete``
     - Every selected strand has verified 3D coordinates. ``target_status`` separately says ``targets_met`` or ``targets_not_met``.
   * - ``topology_only``
     - The best theoretical candidate is selected; geometry is skipped.
   * - ``geometry_failed``
     - No candidate succeeded within the geometry budget. Plans and diagnostics are saved; no selected coordinates or XYZ exports are claimed.
   * - ``search_exhausted``
     - No complete hard-valid candidate was found. The report retains the request and actual search effort.

The CLI exits nonzero after saving a search/geometry failure report. Unmet soft
targets alone do not turn a successfully completed run into a CLI failure.
Invalid input is rejected before generation.

.. code-block:: python

   from MakroLyzer.builder_modules.ligninBuilder import LigninBuilder
   from MakroLyzer.builder_modules.ligninEnsemble import LigninEnsembleResult

   result = LigninBuilder("lignin.toml", output_dir="my-python-run").run()
   print(result.status, result.data["target_status"])
   graphs = result.graphs  # Independent verified graphs keyed by strand ID.
   restored = LigninEnsembleResult.load(result.data["outputs"]["report"])

``LigninBuilder`` also accepts a request dictionary. Automatic requests return
``LigninEnsembleResult``; legacy and native-plan requests retain their single
graph return. Python calls with ``output_dir`` write the same complete run folder
as the CLI; ``result.write_run(directory)`` exports an already built/loaded result.
For existing lower-level callers, ``render()`` retains flat XYZ/JSON output;
without an output handler or ``output_dir``, an explicit ``report_file`` writes
only JSON with embedded verified coordinates. ``data`` and
``graphs`` are independent snapshots. ``save()`` protects an existing result file
unless ``overwrite=True`` is explicit. Loading validates saved plans, reports,
IDs, coordinate references and geometry without search or UFF optimization.
Native plans in ``data["candidates"][i]["plans"]`` can be restored with
``LigninStrand.from_dict()`` or passed individually to ``LigninBuilder``. Loading
an ensemble result is inspection/validation, not automatic checkpoint resume.

.. [1] Rappé, A. K. et al. UFF, a full periodic table force field for molecular
       mechanics and molecular dynamics simulations. J. Am. Chem. Soc. 1992,
       114, 10024–10035. DOI: 10.1021/ja00051a040.
.. [2] RDKit: Open-source cheminformatics. https://www.rdkit.org.
       DOI: 10.5281/zenodo.591637.
.. [3] Elder, T. et al. Density Functional Theory Study of Spirodienone
       Stereoisomers in Lignin. ACS Sustainable Chem. Eng. 2017, 5, 7188–7194.
       DOI: 10.1021/acssuschemeng.7b01373. Its reference model truncates the
       third aryl partner; MakroLyzer retains complete H/G/S unit templates.
