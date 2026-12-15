:orphan:

Lignin Builder: Code Overview
==================================

:doc:`Deutsche Fassung <02LigninCode>`

The code lives in ``polymer_analysis/src/MakroLyzer/builder_modules/``.
A **strand** is one connected lignin molecule, including its branches;
an **ensemble** contains multiple strands.
Topology describes atoms, bonds and bond orders.
3D coordinates are added during spatial construction.
See :doc:`01Lignin` for usage instructions.

Folder structure
---------------------

.. code-block:: text

   builder_modules/
   ├── BuilderBase.py, BuilderMain.py, builder_registry.py
   ├── globalHelpers.py, template_io.py
   └── lignin/
       ├── builder.py, input.py, output.py
       ├── growth.py, plan.py, monomers.py
       ├── statistics.py, targets.py, search.py, sampling.py
       ├── ensemble.py, geometry.py, helpers.py
       ├── connections/   # Bond chemistry and spatial placement
       ├── templates/     # H/G/S templates with atom labels and bonds
       └── examples/      # Commented TOML input

Workflow
-------------

``input`` reads the input; ``builder.LigninBuilder`` controls construction.
For automatic generation, ``search`` first uses ``growth`` to find chemically
valid topologies. ``statistics`` and ``targets`` evaluate their properties and
deviations from the targets. ``ensemble`` then organizes 3D construction with
UFF optimization and geometry validation; ``output`` writes the results.
Topology-only mode skips 3D construction.
Saved strand plans can be built directly in 3D; an ensemble archive is replayed
without repeating the search.

How a strand grows
-----------------------

1. ``growth.LigninStrand`` starts with one H, G or S unit. It records atom and
   unit identities, the main head, branch heads and the construction history.
2. An addition specifies an existing target unit, a directional linkage and
   the incoming monolignol type(s). Extending a path moves its head; starting
   a branch creates a separate path and leaves the parent path's head unchanged.
   Older units can therefore serve as branch attachment sites.
3. ``connections.apply_linkage(..., place=False)`` tries the complete chemical
   operation on copies: it checks reactive sites and precursors, changes atoms
   and bonds, and validates the product. Composite operations can add two units
   in one step; the remaining unit budget accounts for this.
4. Only a successful addition replaces the strand state. Paths, motif counts
   and history are updated together; a rejected addition leaves the original
   strand unchanged. The saved history is the recipe for later 3D replay.

For example, adding a branch to G2 in ``G1–G2–S3`` leaves S3 as the main head.
The newly attached unit becomes a branch head; later steps can extend either
path if its chemistry permits.

How an ensemble is found
-----------------------------

1. ``targets`` validates the requested total unit count, strand count, allowed
   chemistry and property targets. Each fresh attempt seeds one unit per strand.
   Growth is coordinated across the whole ensemble; strand lengths may differ.
2. ``sampling`` derives preferred integer H/G/S and motif counts from the target
   fractions. Missing counts bias proposals without making these preferences
   mandatory. Proposals choose a strand, attachment site, linkage and incoming
   type(s); ``branch_depth_factor`` weights starts of deeper branches.
3. ``search`` samples small batches of additions through the real strand
   operations. Chemical failures are rejected. Temporary precursor motifs are
   allowed only where supported, with enough units left to complete them;
   forbidden motifs cannot remain in a completed candidate.
4. A partial-target score guides the next step. With probability
   ``exploration``, a random viable alternative is chosen; otherwise a best
   sampled alternative is chosen. If growth becomes blocked, bounded
   backtracking tries earlier checkpoints, followed by restarts if needed.
   A complete valid alternative already found is retained as a fallback.
5. Completed ensembles must satisfy exact counts and allowed chemistry.
   ``statistics`` calculates their actual properties. All targets within
   tolerance rank first, followed by the sum of
   ``priority × (deviation / tolerance_width)²``. The width is absolute for
   fractions and relative to the target value for Mn/Mw. Exact labeled graph
   comparisons remove duplicates, ignoring raw IDs, construction order and
   strand order; ``keep`` limits the retained candidates.
6. If the best retained ensemble misses targets, attempts alternate between
   fresh growth and refinement: one strand keeps a randomly chosen history
   prefix and regrows its suffix; the other strands remain unchanged. Search
   ends at the completed-candidate, proposal or restart limit. Every addition
   trial, including rejected trials and replayed prefixes, uses proposal budget.

The search uses a seeded random generator. It is a bounded heuristic, not a
kinetic simulation or a guarantee of the best possible fit. Exhausting its
budget does not prove that the requested chemistry is impossible.

From topology to 3D
------------------------

``ensemble`` tries retained candidates in rank order. ``builder`` replays each
strand's saved operations with coordinates: connectors place the incoming units,
then UFF relaxes the structure after each addition. Crowded beta-O-4 and reverse
diaryl-ether placements try bounded attachment tilts after their initial twists.
Failed strand realizations can be retried with varied torsions and optimizer
initialization. Chemistry, convergence, bond lengths and severe contacts are
checked before acceptance.

A candidate is selected only when every strand passes. During a fresh run, the
next whole candidate can be tried within the geometry budget; successful strands
from different candidates are not mixed into a new ensemble. Target fit and
geometry success are reported separately. If all attempts fail, theoretical
plans and diagnostics remain available, but no failed XYZ is exported.
Topology-only mode selects the best theoretical candidate without this stage.
Replaying an archive rebuilds only its reported ensemble, without search or
switching to another candidate.

Controlling runtime
------------------------

Every growth step relaxes a larger molecule. Ring-forming connectors also
optimize several trial placements, and failed geometry can trigger retries.
Consequently, increasing unit count can raise runtime sharply. The profiled cost
is mainly UFF minimization, rather than topology bookkeeping.

For automatic ensembles, ``[geometry] intermediate_iterations = 500`` optionally
caps each intermediate placement/growth minimization. The final pass keeps the
full ``--builder-max-iterations`` budget, and acceptance checks are unchanged.
The original per-step budget remains the default. Conformations and retry success
can differ; increase the cap if needed. Archives store and replay this setting.

Modules in ``lignin/``
---------------------------

.. list-table::
   :header-rows: 1
   :widths: 25 75
   :class: wrap-table

   * - Module
     - Responsibility
   * - ``builder.py``
     - Main entry point: validates recipes, builds strands and replays saved plans.
   * - ``input.py``
     - Reads TOML/JSON and provides the commented example input.
   * - ``output.py``
     - Creates run folders, Markdown reports, SVG drawings, and plan and XYZ exports.
   * - ``growth.py``
     - Manages strands, reactive sites, branches and construction history without coordinates.
   * - ``plan.py``
     - Saves and loads native strand plans; checks their consistency and the replayed chemistry.
   * - ``monomers.py``
     - Loads fresh H/G/S monolignol templates with or without coordinates.
   * - ``statistics.py``
     - Calculates composition, motifs, branching, molar masses and dispersity.
   * - ``targets.py``
     - Validates target specifications and evaluates how well strands or ensembles meet them.
   * - ``search.py``
     - Generates, compares and improves ensembles within search budgets; removes duplicates.
   * - ``sampling.py``
     - Weights growth proposals according to missing units and motifs.
   * - ``ensemble.py``
     - Connects search, bounded 3D retries, candidate selection and ensemble archive persistence.
   * - ``geometry.py``
     - Varies torsions for retries; checks convergence, bond lengths and close atomic contacts.
   * - ``helpers.py``
     - Shared lignin utilities for atom lookup, ring geometry, rotations and contact scoring.
   * - ``__init__.py``
     - Marks the lignin package and describes its purpose.

Bond chemistry in ``connections/``
---------------------------------------

``operations.py`` contains the catalogue of directional linkages and their
prerequisites. ``apply_linkage()`` selects the appropriate chemical operation.
``__init__.py`` exposes these operations and the individual connectors.

.. list-table::
   :header-rows: 1
   :widths: 55 45
   :class: wrap-table

   * - Module
     - Motif / linkage
   * - ``beta_O_4.py``
     - β-O-4 and the reverse construction direction, 4-O-β.
   * - ``phenylcoumaran_beta_5.py``
     - Phenylcoumaran (β-5) with ring closure.
   * - ``resinol_beta_beta.py``
     - Resinol (β-β) with both ether ring closures.
   * - ``biphenyl_ether_5_O_4.py``
     - Diaryl ether (5-O-4 / 4-O-5).
   * - ``spirodienone_beta_1.py``
     - Spirodienone (β-1), including checks for the required precursor structure.
   * - ``diarylpropane_diol_beta_1.py``
     - Acyclic diarylpropane diol (β-1), including removal of the departing side chain.
   * - ``dibenzodioxocin_5_5_4_O_beta.py``
     - Dibenzodioxocin with the C5–C5 bond and both ether linkages.

Each chemistry module contains ``connect_*`` for connecting participants,
``edit_*_topology`` for atom and bond changes, and ``place_*`` for spatial
placement. ``place=False`` uses the same chemistry without placement or
optimization.

Shared infrastructure
--------------------------

``BuilderBase.py`` defines the common workflow and XYZ output.
``BuilderMain.py`` runs the builders registered in ``builder_registry.py``.
``template_io.py`` reads labeled XYZ templates and explicit bond tables;
``globalHelpers.py`` handles tasks including JSON validation, RDKit conversion
and UFF optimization. The graph structure itself comes from
``MakroLyzer/graphs.py``.

Additional builders get their own package alongside ``lignin/`` and a factory
in ``builder_registry.py``. They use the same base class; CLI arguments and
packaged data files are added as needed.

Live build progress
-------------------

CLI builds write flushed status lines to stderr automatically. They show search
budgets and best target-fit status, candidate and strand numbers, strand sizes,
retry attempts, growth steps, placement and UFF relaxation, validation and output.
Each line includes elapsed wall time. During long operations a background thread
repeats the current activity approximately every 30 seconds; native calls holding
Python's GIL can delay these heartbeats. Redirect stderr with ``2> progress.log``
to keep a log. Existing running processes do not acquire this feature.

After three growth steps, recent wall time per added unit provides a rough
estimate of remaining growth. Later steps may be slower. This excludes final
UFF, retries and fallback candidates and is not a calibrated whole-run ETA.
Python calls stay quiet unless ``LigninBuilder(..., progress=True).run()`` is used.
The reporter is scoped to the run and changes no seeds, optimizer budgets,
acceptance rules or saved archive fields. The implementation is in
``lignin/progress.py``; ``globalHelpers.optimization_observer()`` observes internal
placement optimizations as well as ordinary growth and final passes.

Local intermediate UFF (experimental)
-------------------------------------

``lignin/relaxation.py`` owns the versioned neighborhood policy. Before each
addition the builder supplies the actual prefix, target ID and all incoming IDs.
The selector detects changed participants from topology differences for each
trial product, includes complete nearby units and closes ring membership.
``globalHelpers.optimization_region()`` scopes this policy around internal
placement trials and the following growth minimization. The shared optimizer
receives graph-node IDs, maps them to RDKit indices, and applies noise and
movement only to the selected atoms. Fixed atoms retain their full interactions.

``geometry.relaxation="local"`` opts automatic/archive inputs in; absence means
``"global"``. Local settings and policy version 1 persist in new archives.
Intermediate traces report local scope and movable/fixed atom counts. Optional
``optimization_trace(timings=True)`` adds wall times for profiling. Ordinary
traces omit timings so deterministic comparisons remain possible.

Final relaxation runs outside the region scope. A constrained minimum cannot
replace the final unrestricted result, and final acceptance rejects local scope.
Step-level recovery, wider retry regions and runtime limits remain future work.
No large-strand acceleration or success rate is promised by this first checkpoint.

Staged placement evaluation
---------------------------

``lignin/placement.py`` centralizes complete trial-product evaluation for resinol,
spirodienone and dibenzodioxocin in both directions. Default full evaluation
retains original candidate order, energy scoring and resinol's two passes.
Optional ``geometry.placement="staged"`` (policy 1) uses 100-iteration screens,
intermediate bond/clash/energy ranking, refinement of two candidates, and widening
when the shortlist remains unsuitable. Resinol's repeat pass is conditional.
``globalHelpers.optimization_phase()`` tags trace calls without resetting seeds.

The winning initial placement is still returned by each connector. The scoped
policy also retains its relaxed complete product. After topology is committed,
``use_relaxed_placement()`` verifies an atom mapping and transfers coordinates
onto a copy before growth relaxation. It never transfers bonds or labels.
Final unrestricted UFF and final validation remain mandatory. Archive settings
and policy versions persist; old inputs default to full. Geometry checks with
``require_final=False`` are for intermediate ranking only, never final acceptance.
