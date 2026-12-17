Lignin Builder
==============

.. note::

   Install MakroLyzer with all builder dependencies, including RDKit, from
   ``polymer_analysis/`` in your activated environment:

   .. code-block:: bash

      python -m pip install -e ".[builder]"

Lignins are complex organic polymers that form structural components of the
supportive tissues of most plants. They provide rigidity and resistance to decay
in plant cell walls. Chemically, lignins are formed by connecting phenolic
precursors called **monolignols**: p-coumaryl alcohol (H), coniferyl alcohol (G)
and sinapyl alcohol (S).

.. figure:: ../figures/builders/01monolignols.png
   :width: 500
   :align: center
   :figclass: extra-space
   :alt: H, G and S monolignols.

Linkers connect monolignol-derived units through covalent bonds at specific
atomic positions, such as beta and O4. Some form cyclic structures with several
interunit bonds. The gallery shows the seven supported structural motifs.

Linker gallery
--------------

Monolignol A is pink, B purple and C orange.
The H/G/S ticks indicate compatible origins when the required sites
are free. Yellow highlights mark the motif. See :ref:`lignin-linker-references` for
structural sources.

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

.. _lignin-automatic-generation:

Build a lignin ensemble
-----------------------

The builder generates a collection (**ensemble**) of H/G/S lignin molecules.
Each **strand** is one connected molecule, including its branches. It searches
for chemically valid structures matching your requested counts and optional
targets, then constructs 3D coordinates and relaxes them with RDKit's Universal
Force Field (UFF) [1]_ [2]_. You can also save theoretical structures first and
build their coordinates later.

Targets describe the whole ensemble; individual strands may differ. The search
is bounded, so a run may miss targets. The report shows which tolerances were met.

.. rubric:: Counts and targets

.. list-table::
   :class: wrap-table
   :header-rows: 1
   :widths: 30 70

   * - Input key
     - Meaning
   * - ``total_units``
     - Required exact total number of monolignol-derived units across all strands.
   * - ``strand_count``
     - Required exact number of molecules, with at least one unit each.
   * - ``composition.H``, ``composition.G``, ``composition.S``
     - Fractions of all units derived from each monolignol (0-1).
   * - ``motif_ratios``
     - Fractions of all final motifs (0-1), using any of the seven gallery names. Each complete motif counts once; forward and reverse names share a category.
   * - ``branching_density``
     - Branch connections beyond a linear chain, per 100 units. After treating cyclic regions as single regions, a junction with three connections contributes one, four contributes two, etc.
   * - ``mean_branch_size``
     - Mean number of units in a primary side branch, including all its nested branches. Depends on the designated main path; undefined without side branches.
   * - ``Mn``
     - Number-average molar mass in g/mol: sum of strand masses divided by strand count.
   * - ``Mw``
     - Weight-average molar mass in g/mol: sum of squared strand masses divided by sum of strand masses.
   * - ``dispersity``
     - Dimensionless ratio Mw/Mn. Only two of Mn, Mw and dispersity are independent.

Optional targets use ``value``, positive ``tolerance`` and optional ``priority``
(default 1; larger values give a deviation more weight). Composition and motif
tolerances are absolute fractions: ``0.05`` means five percentage points.
Mn/Mw tolerances are relative: ``0.05`` means 5% of the requested mass.
Other tolerances are absolute in the target's units. Motif fractions are
undefined without motifs. An undefined requested measurement cannot meet a target.

Obtain the commented example input, edit it, then run:

.. code-block:: bash

   MakroLyzer --lignin-example
   # Edit lignin.toml.
   MakroLyzer -buildLignin lignin.toml --lignin-output-dir my-lignin

``--lignin-example`` creates ``lignin.toml`` without overwriting an existing file;
use ``--lignin-example other.toml`` to choose another name. Delete or comment out
optional targets to leave them unconstrained. ``allowed_monomers`` and
``allowed_motifs`` forbid excluded chemistry completely. The ``search`` section
controls the seed and search budgets; larger ensembles or tighter targets may
need larger budgets. ``--builder-max-iterations`` sets the UFF iteration limit
per minimization (default 1500).

To enforce the free-phenolic forms in `Ralph et al. (2019), Figure 2c,d
<https://doi.org/10.1016/j.copbio.2019.02.019>`_, add this line to the existing
``[request]`` section:

.. code-block:: toml

   [request]
   ralph-rules = true

The default is ``false``. When enabled, the C5-side unit of a 5–O–4 biphenyl
ether and the Cα/Cβ bridge unit of a 5–5/4–O–β dibenzodioxocin must each retain
a free C4–OH group. This applies in both construction directions and blocks
later reactions that consume the protected OH. The setting is saved in
ensemble archives and strand plans. It models these two phenolic restrictions.
The oligomer–oligomer coupling history discussed in Figure 2f is outside this
setting's scope.

For larger ensembles, optionally shorten intermediate placement and growth
relaxations by adding this key to the existing ``[geometry]`` section:

.. code-block:: toml

   [geometry]
   intermediate_iterations = 500

The final relaxation still uses the full ``--builder-max-iterations`` limit;
chemistry and geometry acceptance checks stay unchanged. Omitting the key retains
the original full budget at every step. This changes the optimization path and
can change conformations or retry success; increase the intermediate cap if needed.
The setting is saved in the ensemble archive and reused during replay.

Automatic ensemble builds and archive replay check the relaxed geometry after
each addition. If placement or relaxation fails, the builder retries that
addition once from the last checked structure in memory. An invalid result
never feeds the next addition. If the retry also fails, the configured strand
attempt budget determines whether to start the strand again. If final UFF
returns an invalid geometry or raises an error, the builder retries it once
from the checked complete strand. The final acceptance policy still applies.

Experimental guarded optimization
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Automatic TOML or JSON requests can opt into guarded intermediate UFF:

.. code-block:: toml

   [geometry]
   optimizer = "guarded"
   intermediate_iterations = 500

The default is ``"native"``. Guarded optimization uses SciPy warm starts with
the same UFF interactions. With global relaxation and full placement, a failed
growth relaxation can reuse the winning relaxed placement after chemistry and
geometry checks. If there is no usable placement to reuse, the optimizer falls
back to native UFF. The first
final pass is unrestricted native UFF and, by default, must pass convergence and
geometry checks. Failed finals can trigger a bounded native recovery before the
normal strand retry. Trial and fallback diagnostics are saved in the ensemble
archive. ``--builder-max-iterations`` sets the first final ceiling; for example,
``--builder-max-iterations 12000`` was used in selected 40-unit experiments.
It is a ceiling per minimization, not a guarantee of success or runtime. Guarded
is experimental: conformations, retries and runtimes may differ from native,
and the available tests do not establish equivalent conformational sampling.

Output
------

.. list-table:: Files in ``my-lignin/``
   :class: wrap-table
   :header-rows: 1
   :widths: 30 70

   * - File or folder
     - Contents
   * - ``report.md``
     - Target comparison, ensemble measurements and compact strand summaries with structures, masses, composition and branching. Displayed values have at most three decimal places.
   * - ``structures/``
     - Verified 3D XYZ coordinates, one file per selected strand. XYZ does not store bonds or motif assignments.
   * - ``structure-vis/``
     - Schematic 2D SVG structures with black atom symbols and yellow interunit bonds. These also exist for theoretical runs.
   * - ``construction-histories/ensemble.json``
     - Complete archive with saved atom/bond plans, construction history, targets, statistics, selected coordinates and detailed search/geometry diagnostics. Keep it for later loading or 3D construction.
   * - ``construction-histories/strandX.json``
     - One native construction plan per reported strand (X is its ID), with atoms/bonds, branches, motifs and ordered construction steps. Use directly as builder input.
   * - ``info.txt``
     - Short guide to the output files.

Existing output folders are preserved using numbered suffixes. Without
``--lignin-output-dir``, the default folder is ``lignin``. The report distinguishes
verified 3D results from theoretical structures. A valid 3D result can still miss
a target. Failed geometry writes no XYZ; an exhausted search may have no complete
structures. The CLI saves diagnostics before exiting with an error for these failures.

For automatic builds, a separate ``<run-name>-diagnostics`` folder is created
as soon as search finishes, before 3D construction. It contains the retained
search results, replayable candidate strand plans, and ``events.jsonl`` with
optimizer start and completion times, settings, attempt seeds and failures.
Files named ``attempt-*-final.json`` contain final optimizer coordinates and
geometry details for diagnosis, including the worst bond and contact. These
coordinates can be invalid and are not accepted structures. The final optimizer
result may differ from the geometry selected by the builder. An interrupted
call may have a start event without a completion event. Existing diagnostics
folders get numbered suffixes; the terminal reports the actual folder. If a
run stops during search, these files have not yet been created.

H/G/S strand diagrams
---------------------

Each automatic run also saves ``strand_X_units.svg``
in ``structure-vis``. Circles show H/G/S unit origins; colored connections and a
legend show the final canonical motif types. Multiple atom bonds between the
same units in one motif form one line. Composite motifs retain their actual
unit connections and cycles. A compact layout and bottom legend keep larger
diagrams readable. The diagram shows topology, not a 3D conformation.
The report links these diagrams alongside the atom-level chemical drawings.

Generate diagrams from existing construction histories without search or UFF:

.. code-block:: bash

   MakroLyzer --lignin-diagrams my-lignin/construction-histories
   MakroLyzer --lignin-diagrams my-lignin/construction-histories/strand0.json
   MakroLyzer --lignin-diagrams my-lignin/construction-histories/ensemble.json

A directory reads its ``strand*.json`` plans. An ensemble draws the candidate
shown in its report (the selected candidate or best theoretical fallback).
Images go into the existing run's ``structure-vis`` directory. To select a new
destination, append ``--lignin-output-dir my-diagrams``; files then go in
``my-diagrams/structure-vis``. Existing images get numbered suffixes. Input
histories and previously generated files are preserved. Automatic settings
TOML files must be built first; this command accepts saved plans and archives.

Export starting structures with a convergence warning
----------------------------------------------------

By default, native UFF convergence is required. To keep a starting structure
when final native UFF reaches its iteration limit, use:

.. code-block:: toml

   [geometry]
   require_convergence = false

The build still runs unrestricted final native UFF. Chemistry, finite-coordinate
and energy checks, bond lengths and severe-contact checks must pass. Only native
status 1 (iteration limit) can be accepted without convergence. Other failures
still trigger normal recovery/retries. Guarded optimization skips recovery when
nonconvergence is the only issue and this option permits the result.

The run is completed, with explicit warnings in terminal output, the Markdown
report and each affected XYZ comment. The archive retains the actual UFF status,
energies and iteration limits; loading and replay preserve the policy. Such
structures are **not fully minimized** and may require further relaxation before
use in a simulation. The 25% bond-length cutoff is a builder heuristic for gross
distortion, not a UFF stopping tolerance or a physical accuracy guarantee.
Older archives without this setting retain strict convergence. This option
applies to automatic requests and saved ensemble replay, not standalone plans.

Save theoretical structures and build 3D later
----------------------------------------------

Skip coordinate construction with:

.. code-block:: bash

   MakroLyzer -buildLignin lignin.toml --lignin-topology-only --lignin-output-dir theory

Alternatively, set ``enabled = false`` in the input's ``[geometry]`` section.
This produces ``report.md``, SVG drawings and ``construction-histories/``
containing ``ensemble.json`` and each strand's ``strandX.json``, with no XYZ files.

Build one saved strand directly:

.. code-block:: bash

   MakroLyzer -buildLignin theory/construction-histories/strand0.json --lignin-file strand0.xyz

Build the whole saved ensemble with the same command:

.. code-block:: bash

   MakroLyzer -buildLignin theory/construction-histories/ensemble.json

Add ``--lignin-output-dir built-3d`` to choose the new run folder (default
``lignin``). This builds the saved selected ensemble without repeating the
search. For an archive from a failed 3D run, it retries the best theoretical
ensemble shown in its report. It uses the saved geometry retry settings and
accepts ``--builder-max-iterations`` to change the UFF iteration limit.

The new folder contains verified XYZ files, drawings, a report and construction
histories. Existing folders receive numbered suffixes; the input archive is
preserved. Coordinate construction can still fail, in which case diagnostics
are saved without XYZ files. Archives without a complete candidate cannot be
built. Loading an archive in Python alone still performs validation only.

.. _lignin-linker-references:

Experimental staged placement
------------------------------

Placement effort can be controlled independently of global/local relaxation:

.. code-block:: toml

   [geometry]
   placement = "staged"
   relaxation = "global"  # Or "local" for the experimental local mode.
   intermediate_iterations = 500  # Optional independent ceiling.

The default placement policy is ``"full"``, preserving the original evaluation
of all trial products. Staged policy version 1 screens every resinol,
spirodienone and dibenzodioxocin candidate with at most 100 UFF iterations. It
ranks finite bond/clash quality before energy, refines the best two products and
extends to other candidates if the shortlist remains unsuitable. Resinol's second
refinement pass is conditional on poor geometry or nonconvergence. Existing
intermediate and builder-wide ceilings still apply to every minimization.

Connectors retain their initial-placement protocol. After committing the
complete chemical product, the builder verifies atom/topology correspondence and
reuses the selected relaxed coordinates for growth. The final pass remains
unrestricted with the configured convergence policy and geometry checks. Candidate
selection and conformations may change: this does not establish identical
sampling or experimental structural accuracy.

Automatic archives persist the placement policy/version; older archives retain
full evaluation. Python replay of explicit plans accepts
``LigninBuilder(plan, placement="staged").run()``. Progress and traces label
``screen``, ``refine`` and ``retry`` phases. Staging does not implement retries of
an entire failed growth step or a production wall-time deadline.


Experimental local relaxation
-----------------------------

To test local intermediate UFF, add this setting to the existing geometry table
in your automatic TOML input:

.. code-block:: toml

   [geometry]
   relaxation = "local"
   # intermediate_iterations = 500  # Optional, independently controls the budget.

The default is ``"global"``. Local policy version 1 allows the incoming units,
attachment and chemically changed participants, one bonded unit shell and
whole-unit spatial neighbors within 6 Angstrom of the core to move. Intersecting
rings are completed. Distant atoms remain fixed, including during coordinate
perturbations and strained-bond retries; their force-field interactions remain.
This policy also covers UFF trials inside placement routines.

The final pass always releases the local restrictions and retains the full UFF
budget and normal geometry checks. A converged local result cannot replace it.
The run archive saves the mode and policy version; replay reuses them. Older
archives without these settings retain global behavior. Progress shows the
movable/total atom counts. Python replay of an explicit native or legacy plan can
use ``LigninBuilder(plan, relaxation="local").run()``; automatic requests and
ensemble archives take the mode from their geometry settings.

This is the first experimental implementation checkpoint. Whole-strand retries
still apply; recovery at an individual step, region widening, and runtime limits
are not implemented yet. Fixing atoms does not eliminate the cost of the full
force field. Improvements for large strands, including 140-unit strands, have
not been established. A geometry failure still produces diagnostics and
construction histories without exporting failed XYZ coordinates.


Live build progress
-------------------

CLI builds automatically show status on stderr: search effort and best target
fit, candidate, strand size, retry attempt, growth step, placement and UFF,
validation, output and final status. Each line includes elapsed wall time.
During long operations the current activity repeats approximately every
30 seconds. Native calls holding Python's GIL can delay these heartbeats.
Redirect stderr with ``2> progress.log`` to keep a log.

After three growth steps, recent measured time per added unit gives a rough
estimate of remaining growth. Later steps may be slower. Final UFF, retries and
fallback candidates are excluded; this is not a calibrated whole-run ETA.
Already running processes do not acquire the new messages. Python callers opt
in with ``LigninBuilder(..., progress=True).run()``; they stay quiet by default.


Linker structure references
---------------------------

Structural sources for the seven motifs shown in the gallery.

.. list-table::
   :class: wrap-table
   :header-rows: 1
   :widths: 30 40 30

   * - Linker name
     - Paper
     - Structure shown
   * - ``beta-O-4``
     - `Abu-Omar et al. (2021), Guidelines for performing lignin-first biorefining
       <https://pubs.rsc.org/ee/article/14/1/262/685503/Guidelines-for-performing-lignin-first-biorefining>`_
     - Figure 1: beta-aryl ether connections in model lignins.
   * - ``phenylcoumaran-beta-5``
     - `Abu-Omar et al. (2021), Guidelines for performing lignin-first biorefining
       <https://pubs.rsc.org/ee/article/14/1/262/685503/Guidelines-for-performing-lignin-first-biorefining>`_
     - Figure 1: phenylcoumaran (beta-5) units.
   * - ``resinol-beta-beta``
     - `Abu-Omar et al. (2021), Guidelines for performing lignin-first biorefining
       <https://pubs.rsc.org/ee/article/14/1/262/685503/Guidelines-for-performing-lignin-first-biorefining>`_
     - Figure 1: resinol (beta-beta) units.
   * - ``spirodienone-beta-1``
     - `Elder et al. (2017), Density Functional Theory Study of Spirodienone
       Stereoisomers in Lignin
       <https://research.fs.usda.gov/download/treesearch/54786.pdf#page=1>`_
     - Figure 1: guaiacyl-spirodienone trimer model.
   * - ``biphenyl-ether-5-O-4``
     - `Abu-Omar et al. (2021), Guidelines for performing lignin-first biorefining
       <https://pubs.rsc.org/ee/article/14/1/262/685503/Guidelines-for-performing-lignin-first-biorefining>`_
     - Figure 1, E: diaryl ether (4-O-5) connection between oligomer units.
   * - ``1,2-diarylpropane-1,3-diol-beta-1``
     - `Kuroda et al. (2007), Thermal Behavior of beta-1 Subunits in Lignin:
       Pyrolysis of 1,2-Diarylpropane-1,3-diol-type Lignin Model Compounds
       <https://pubs.acs.org/jafcau/article/55/8/2770/3555743/Thermal-Behavior-of-1-Subunits-in-Lignin-Pyrolysis>`_
     - Diol model compounds 1 and 2; DOI: 10.1021/jf0628126.
   * - ``dibenzodioxocin-5-5/4-O-beta``
     - `Ralph et al. (2004), Lignins: Natural polymers from oxidative coupling
       of 4-hydroxyphenylpropanoids
       <https://research.fs.usda.gov/download/treesearch/22070.pdf#page=9>`_
     - Figure 5 (printed p. 37): 5-5 coupling followed by beta-O-4 coupling
       and alpha-O-4 closure to form the eight-membered dibenzodioxocin ring.

.. [1] Rappé, A. K. et al. UFF, a full periodic table force field for molecular
       mechanics and molecular dynamics simulations. J. Am. Chem. Soc. 1992,
       114, 10024–10035. https://doi.org/10.1021/ja00051a040.
.. [2] RDKit: Open-source cheminformatics. https://www.rdkit.org.
