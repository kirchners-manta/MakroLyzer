Lignin Builder
==============

.. note::

   Builders in MakroLyzer require RDKit. Activate your MakroLyzer environment and install MakroLyzer with its builder
   dependencies using ``python -m pip install ".[builder]"`` from the
   ``polymer_analysis`` directory. For more details see the :doc:`Installation details </01_Installation>`.

Lignins are complex organic polymers that form the main structural components of the supportive tissues of most plants. 
They are important in the formation of cell walls in wood, as they provide rigidity and are resistant to decay. 
Chemically, lignins are polymers formed by the cross-linking of phenolic precursors also called monolignols. 
The three **monolignols** are shown in the image below. 

.. figure:: ../figures/builders/01monolignols.png
   :width: 500
   :align: center
   :alt: Monolignols


These monolignols are connected via different linkers.

Linkers
--------------

* ``beta-O-4``
* phenylcoumaran-``beta-5``
* resinol-``beta-beta``
* dibenzodioxocin-``5-5/4-O-beta``
* biphenyl-ether-``5-O-4``
* spirodienone-``beta-1``
* 1,2-diarylpropane-1,3-diol-``beta-1``

Linker names use the following convention:

* **First position** = incoming monolignol (usually β)
* **Second position** = existing lignin chain (usually O-4 or C5)

In MakroLyzer, the user specifies a monolignol sequence and a corresponding linker sequence.
The builder constructs the lignin strand from left to right. Each step adds one
monolignol, except dibenzodioxocin, which adds two as described below.
After each addition, the structure is optimized using the Universal Force Field (UFF) [1]_ implemented in RDKit [2]_.

Use the arrows to browse the linker structures and their requirements.
Purple labels identify the incoming unit, pink labels the chain unit, and
orange labels the third unit: the existing beta-O-4 partner in spirodienone
or Incoming A (the added C5 partner) in dibenzodioxocin. Incoming B is
the purple alpha/beta bridge.
The drawings show specific H/G/S examples, while the tables describe the allowed
unit types when the required sites are available.

.. container:: linker-gallery

   .. raw:: html

      <div class="linker-gallery-controls" hidden>
        <button type="button" class="linker-previous" aria-label="Previous linker">&#8592;</button>
        <span class="linker-current" role="status" aria-live="polite" aria-atomic="true"></span>
        <button type="button" class="linker-next" aria-label="Next linker">&#8594;</button>
      </div>

   .. figure:: linkerVisualization/pics/beta-O-4.svg
      :figclass: linker-slide
      :width: 100%
      :alt: Beta-O-4 structure, with all H/G/S types allowed on both sides; incoming beta and free chain phenolic OH are required.

      ``beta-O-4``

   .. figure:: linkerVisualization/pics/phenylcoumaran-beta-5.svg
      :figclass: linker-slide
      :width: 100%
      :alt: Phenylcoumaran beta-5 structure; incoming H/G/S and chain H/G are allowed, requiring incoming beta and chain C5 and free phenolic OH.

      ``phenylcoumaran-beta-5``

   .. figure:: linkerVisualization/pics/resinol-beta-beta.svg
      :figclass: linker-slide
      :width: 100%
      :alt: Resinol beta-beta structure; both units allow H/G/S and require an alpha-beta double bond and a free gamma OH.

      ``resinol-beta-beta``

   .. figure:: linkerVisualization/pics/beta-O-4_spirodienone-beta-1.svg
      :figclass: linker-slide
      :width: 100%
      :alt: Spirodienone beta-1 trimer; all H/G/S types are allowed, with a preceding beta-O-4 precursor bearing free alpha and phenolic OH groups.

      ``spirodienone-beta-1``

   .. figure:: linkerVisualization/pics/1,2-diarylpropane-1,3-diol-beta-1.svg
      :figclass: linker-slide
      :width: 100%
      :alt: Acyclic beta-1 diol with incoming S and retained chain H ring; all H/G/S combinations are allowed, requiring incoming alpha-beta double bond and an isolated removable chain tail. Coproducts are omitted.

      ``1,2-diarylpropane-1,3-diol-beta-1``

   .. figure:: linkerVisualization/pics/biphenyl-ether-5-O-4.svg
      :figclass: linker-slide
      :width: 100%
      :alt: Biphenyl ether 5-O-4 with incoming G and chain S; incoming H/G and chain H/G/S are allowed, requiring free incoming C5-H and chain phenolic O4-H.

      ``biphenyl-ether-5-O-4``

   .. figure:: linkerVisualization/pics/dibenzodioxocin-5-5_4-O-beta.svg
      :figclass: linker-slide
      :width: 100%
      :alt: Dibenzodioxocin G/G/S trimer with its complete eight-membered ring highlighted. Chain and Incoming A require H/G with free C5-H and phenolic OH; Incoming B allows H/G/S with an alpha-beta double bond and becomes the next chain end.

      ``dibenzodioxocin-5-5/4-O-beta``

Dibenzodioxocin construction
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use ``dibenzodioxocin-5-5/4-O-beta`` to add two monolignols in one step.
Supply the incoming choices as ``[C5 partner, alpha/beta bridge]`` in the
corresponding ``monomer`` entry. For example, this builds a G/G/S trimer
and then extends it with a beta-O-4-linked G unit:

.. code-block:: json

   {
     "monomer": ["G", ["G", "S"], "G"],
     "linker": ["dibenzodioxocin-5-5/4-O-beta", "beta-O-4"]
   }

The existing chain unit and the first added unit must be H/G, with free
C5-H and phenolic O4-H sites. Their C5 atoms become directly bonded.
The second added unit may be H/G/S and needs its alpha--beta double bond.
Its alpha carbon bonds to chain O4; its beta carbon bonds to the first
added unit's O4. The alpha ether closure is part of the complete motif,
although it is implicit in the short linker name. See
:doc:`linker-references` for the reference structure.

Construction removes two C5 hydrogens and two phenolic hydrogens, retains
both ether oxygens, and reduces the bridge's alpha--beta bond to single.
A G/G/G trimer therefore has formula C30H32O9. The bridge becomes the next
recipe target because it retains its free phenolic OH; its beta position
is occupied. Subsequent steps still require their usual free sites.
Both added units receive their own monomer identities.

Placement aligns the aromatic ring planes and seeds the first added C5
at chain H5. It turns that ring within the plane in 20-degree increments
from -40 to +40 degrees and compares both ring-normal orientations.
The bridge's Cbeta--Cgamma direction is made parallel to Calpha--C1.
Its alpha--beta pair follows the O4--O4 gap, offset outward in the plane
so that the carbons do not overlap the oxygens. Candidates are ranked by
nonbonded clashes and compared by relaxed complete-product UFF energy;
the winning initial placement is then used for builder optimization.
This produces a model geometry without selecting a native stereoisomer.

Diaryl ether 5-O-4 construction
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use ``biphenyl-ether-5-O-4`` to connect the incoming unit's C5 to the chain unit's
existing phenolic O4. Incoming H/G units are allowed; S has no free C5-H.
The chain unit can be H, G or S, provided its phenolic O4-H is still free.
Construction removes incoming C5-H and chain O4-H, keeping both side chains
and all aromatic bond orders. For example:

.. code-block:: json

   {"monomer": ["S", "G"], "linker": ["biphenyl-ether-5-O-4"]}

Placement initially aligns ring normals, places C5 one ether bond length
beyond O4 along the chain C4-to-O4 direction, and searches rotations about
the new bond to reduce close contacts. UFF then relaxes the product.
This constructs a diaryl ether product using the current directional recipe
workflow; native oligomer coupling and provider-role changes remain future work.
See the :doc:`structural references <linker-references>` for the diaryl ether
context in model lignins.

Direct acyclic beta-1 construction
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Use ``1,2-diarylpropane-1,3-diol-beta-1`` to construct the retained acyclic
diol structure. This replaces the selected chain unit's three-carbon side
chain with a bond to the incoming unit's beta carbon and adds an alpha OH
to the incoming unit. All H/G/S combinations are supported.

This is direct product construction, not a simulation of spirodienone
acidolysis. The removed side-chain atoms are omitted from the output;
coproducts are not generated. Removal is allowed only when the side-chain
branch contains no other lignin units. In a linear recipe, this linker can
be the first entry or follow ``4-O-beta`` or ``biphenyl-ether-5-O-4``. Other preceding linkers are
rejected to avoid deleting existing units or breaking a cyclic motif.
The incoming beta position is occupied afterward, but its free ring sites
can support further ``beta-O-4`` or ``phenylcoumaran-beta-5`` additions
when their usual requirements are met.

Command Line Input
------------------
.. line-block::
  ``-buildLignin``
  ``--buildLigninFile``
  ``--lignin``
      Build a lignin strand from a JSON recipe specifying the monolignol and linker sequences.
      No structure or trajectory input file is required for a builder-only run.

  ``--lignin-file``
      Output XYZ filename for the constructed lignin strand.
      *Default: lignin.xyz*

  ``--builder-max-iterations``
      Maximum number of iterations per UFF minimization, including placement trials.
      Must be a positive integer.
      *Default: 1500*

Example
~~~~~~~

Create a file named ``recipe.json`` with the following contents:

.. code-block:: json

   {
     "monomer": ["G", "H", "S"],
     "linker": ["4-O-beta", "4-O-beta"]
   }

The monolignols are specified as ``H``, ``G``, or ``S``.
The linker sequence must contain exactly one fewer entry than the ``monomer``
list. A dibenzodioxocin pair occupies one entry but counts as two lignin units.

Build the strand with the default settings, or specify an output filename and optimization iteration limit:

.. code-block:: bash

   MakroLyzer -buildLignin recipe.json
   MakroLyzer -buildLignin recipe.json --lignin-file myLignin.xyz --builder-max-iterations 3000

Spirodienone beta-1
~~~~~~~~~~~~~~~~~~~

``spirodienone-beta-1`` names the complete trimer in MakroLyzer: a two-unit
beta-1/alpha-O-alpha core together with its beta-O-4-linked partner [3]_.
All three monolignol-derived units are specified explicitly in the recipe.
The spirodienone step completes an existing beta-O-4 precursor by adding
one monolignol, so it must immediately follow ``beta-O-4``:

.. code-block:: json

   {
     "monomer": ["G", "G", "S"],
     "linker": ["beta-O-4", "spirodienone-beta-1"]
   }

Here the first G unit supplies O-4, the middle G unit supplies beta and its
alpha OH, and the S unit is added last. Its beta carbon bonds to the middle
unit's C1, and its alpha carbon bonds to the oxygen of the middle unit's
existing alpha OH. The middle ring becomes a dienone, losing its phenolic
hydrogen, while the alpha OH loses its hydrogen to become the cyclic ether.
The beta-O-4 connection is retained; no beta OH or additional oxygen is added.
The middle alpha--beta bond is already single, and only the incoming unit's
alpha--beta double bond is reduced.

Placement trials on both sides of the precursor ring are relaxed and compared
by UFF energy. The lower-energy initial placement is used for the subsequent
builder optimization to reduce trapping in a strained geometry.

The next addition can use a compatible free ring site on the last unit;
its beta position has been consumed. A recipe starting with
``spirodienone-beta-1`` lacks the required precursor and is rejected.

The former ``beta-1`` name and its beta-hydroxyl dimer construction have been
replaced. For the conventional acyclic variant, use the direct
``1,2-diarylpropane-1,3-diol-beta-1`` construction described above.
These recipes provide no stereoisomer selection; the
placement and UFF relaxation produce a model geometry, without assigning
the stereochemistry occurring in native lignin.

.. [1]  Rappé, A. K.; Casewit, C. J.; Colwell, K. S.; Goddard, W. A., III; Skiff, W. M. UFF, a full periodic table force field for molecular mechanics and molecular dynamics simulations J. Am. Chem. Soc. 1992, 114, 10024-10035.
       DOI: 10.1021/ja00051a040
.. [2]  RDKit: Open-source cheminformatics. https://www.rdkit.org
       DOI: 10.5281/zenodo.591637
.. [3]  Elder, T.; Berstis, L.; Beckham, G. T.; Crowley, M. F. Density Functional
        Theory Study of Spirodienone Stereoisomers in Lignin.
        ACS Sustainable Chem. Eng. 2017, 5, 7188-7194.
        DOI: 10.1021/acssuschemeng.7b01373. Figure 1 includes a truncated third
        aryl partner; MakroLyzer retains the complete H/G/S unit templates.
