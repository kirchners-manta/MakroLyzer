Lignin Builder
==============

Construct chemically checked H/G/S lignin strands, including branches, without
coordinates first. Save the theoretical plan, then build and relax its 3D
structure with RDKit's Universal Force Field (UFF) [1]_ [2]_.

.. note::

   **Available now:** explicit strand growth, connection queries, branched-plan
   save/load and verified 3D replay. **Planned:** automatic ensemble generation,
   target fitting and fallback between candidate structures; see
   :ref:`lignin-automatic-generation`.

Install the builder dependencies from ``polymer_analysis/`` in your MakroLyzer
environment: ``python -m pip install -e ".[builder]"``. See
:doc:`Installation details </01_Installation>`.

``H``, ``G`` and ``S`` denote p-coumaryl, coniferyl and sinapyl alcohol origins.
Each monolignol-derived unit keeps its own ID, including units inside composite
motifs. A **strand** is one connected molecule, including all its branches.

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
     - Read a native plan or legacy linear JSON recipe. No structure/trajectory input is needed.
   * - ``--lignin-file FILE``
     - Output XYZ path; default ``lignin.xyz``. Existing outputs receive a numbered filename.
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

.. _lignin-automatic-generation:

Planned automatic generation
-----------------------------

The planned generator will build and rank coordinate-independent **ensembles**
before attempting 3D construction. The **total monomer count** and **strand
count** will be exact. Optional targets will have explicit tolerances and
user-defined priorities; omitted targets will be unconstrained.

.. list-table:: Planned optional ensemble targets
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
composition. Users will also be able to restrict allowed monomer types and
motifs. Seeded search will have bounded attempts, retain several ranked
candidates and initially halve branch-initiation weight per existing branch
depth, with a configurable factor. Search will belong to the growth model.

Reports will compare requested and produced values, deviations and tolerance
status for the ensemble actually realized. If 3D construction fails, the builder
will try another ranked theoretical candidate. These target-input, fitting,
ensemble-reporting and candidate-fallback features are not implemented yet.

.. [1] Rappé, A. K. et al. UFF, a full periodic table force field for molecular
       mechanics and molecular dynamics simulations. J. Am. Chem. Soc. 1992,
       114, 10024–10035. DOI: 10.1021/ja00051a040.
.. [2] RDKit: Open-source cheminformatics. https://www.rdkit.org.
       DOI: 10.5281/zenodo.591637.
.. [3] Elder, T. et al. Density Functional Theory Study of Spirodienone
       Stereoisomers in Lignin. ACS Sustainable Chem. Eng. 2017, 5, 7188–7194.
       DOI: 10.1021/acssuschemeng.7b01373. Its reference model truncates the
       third aryl partner; MakroLyzer retains complete H/G/S unit templates.
