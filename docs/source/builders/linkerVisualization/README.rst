:orphan:

Linker drawings
===============

Regenerate the seven cards and the overview slide from the repository root,
using an environment with RDKit (MakroLyzer's ``builder`` extra):

.. code-block:: bash

   python docs/source/builders/linkerVisualization/draw_linker.py --all

This writes ``pics/*.svg``, including ``pics/linkers-overview.svg``. The overview
reuses the exact molecular groups from the individual cards, without their
requirement tables. Regenerate one card, or choose another output path, with:

.. code-block:: bash

   python docs/source/builders/linkerVisualization/draw_linker.py
   python docs/source/builders/linkerVisualization/draw_linker.py input.xyz -o drawing.svg

Without arguments, the script reads ``beta-O-4.xyz`` beside itself. Otherwise,
the default output is ``pics/<input-name>.svg`` relative to the XYZ directory.
The overview is updated by ``--all``.

Input and chemical scope
-------------------------

XYZ inputs contain one complete neutral, closed-shell molecule, including all
hydrogens, with coordinates in angstroms. RDKit infers bonds and bond orders
before removing carbon-bound hydrogens for skeletal drawings. Inspect chemistry
before adding a new input; see RDKit's `bond inference documentation
<https://www.rdkit.org/docs/source/rdkit.Chem.rdDetermineBonds.html>`_.

Connectivity queries in ``MOTIFS`` identify the seven supplied motifs. Yellow
highlights cover their characteristic paths or complete cyclic cores, including
ether closures; spirodienone also includes its beta-O-4 partner. Acyclic diol
highlights cover its retained ring C1 and diol backbone. Specific H/G/S
substituents are preserved. Coordinates provide no experimental stereoisomer
assignment, so drawings omit stereochemistry and lone-pair dots.

Participants and panels
-------------------------

Every card uses the same neutral participant labels, independent of construction
direction:

* **Monolignol A:** pink (``#DC267F``).
* **Monolignol B:** purple (``#785EF0``).
* **Monolignol C:** orange (``#FE6100``), for three-unit motifs.

For beta-O-4, phenylcoumaran and diaryl ether, A supplies the phenolic side and B
the other participant. In the diol, A supplies the retained ring and B the diol
backbone. Resinol's two halves are symmetric; the first matched half is A.
In spirodienone, A is the dienone precursor, B supplies alpha/beta, and C is A's
existing beta-O-4 partner. In dibenzodioxocin, A and C are the C5/phenolic ring
partners and B is the alpha/beta bridge. These letters are local figure roles,
not monomer IDs. Primes remain local atom-position labels.

``PANEL_CONTENT`` stores titles, H/G/S availability, required sites and special
conditions. Column colours match atom-position labels; atom symbols remain
black. Sites describe the providers before completing the motif. The spirodienone
C column identifies an existing ether connection rather than a free phenol.
Supported growth directions and ordered incoming tuples are documented in
:doc:`../01Lignin`.

Keep complete statements in the panel data; the renderer wraps them and adds
one bullet per statement when several are present. All cards use a shared
920 x 690 pixel canvas, Arial/Helvetica/sans-serif text, centred panels and
reproducible pen-like table rules. The seven-structure overview uses a taller
920 x 1040 pixel canvas with two columns and tightly fitted molecular drawings
to keep the motifs readable.

The gallery is embedded in ``../01Lignin.rst``. Its CSS and JavaScript live under
``docs/source/_static/`` and are registered in ``conf.py``. Buttons and arrow
keys navigate with wraparound; Home opens the overview and End the last card.
Without JavaScript and in print, every slide remains visible in sequence.
RDKit is required to regenerate the SVGs, but not to display or build the docs.
