General Input Parameters [1]_
=============================

To run MakroLyzer, a structure or trajectory in **XYZ**, **LAMMPS**, or a supported **GROMACS** format is required.
The structure can be provided via the command line using the ``-xyz`` or ``-lmp`` flag, respectively.

.. code-block:: bash

   MakroLyzer -xyz <trajectory.xyz>
   MakroLyzer -lmp <trajectory.lmp>

Use ``-o DIR`` or ``--output-dir DIR`` to save analysis and modification
results in a directory of your choice. MakroLyzer creates the directory if
needed. Relative output filenames are interpreted within that directory,
and absolute output filenames are used as supplied. The default is the
current working directory.

.. code-block:: bash

   MakroLyzer -xyz trajectory.xyz -Rg --output-dir results/run1


GROMACS input (MDAnalysis)
--------------------------

GRO structures, PDB structures (including multiple models), and TRR/XTC trajectories are read with MDAnalysis >= 2.8. TRR/XTC files require a TPR,
GRO, or PDB topology with the same atom count and ordering:

.. code-block:: bash

   MakroLyzer -gro structure.gro 
   MakroLyzer -pdb structure.pdb 
   MakroLyzer -trr trajectory.trr -tpr topol.tpr 
   MakroLyzer -xtc trajectory.xtc --topology structure.gro 

.. note::
  MakroLyzer still constructs bonds from distances, so TPR bonds are not imported.
  Periodic box dimensions are not automatically used: supply ``-bs`` in Ångström for the existing cubic-box handling.

MakroLyzer then reads in the structure file and creates a graph representation of the macromolecular structure.
Covalent bonds are identified using a distance criterion defined as the sum of the covalent radii of the two atoms multiplied by a factor of 1.15 to account for lattice vibrations. 
This factor can be adjusted using the ``-vf`` flag followed by a floating point number.
A table with all atom types available in MakroLyzer and their corresponding properties is provided below.

.. figure:: ../figures/00molecularGraph.png
   :width: 700
   :align: center
   :alt: Dihedral plot


By default, structure and dynamic analysis build the graph once, using the first
analyzed frame. Later frames update atom coordinates while keeping the same bonds
and molecule selections. No topology option is needed. Atom count and ordering
must stay fixed while a graph is reused.

For changing connectivity, use ``--rebuild-topology-every N`` to reconstruct the
graph and refresh molecule selections every N analyzed frames. ``N`` must be a
positive integer; ``N=1`` rebuilds at every analyzed frame. The interval counts
frames after applying ``-startStep``, ``-endStep`` and ``-nth``, starting with the
first analyzed frame. For example, selecting frames 5, 8, 11, 14 and 17 with an
interval of 2 rebuilds at frames 5, 11 and 17.

.. code-block:: bash

   MakroLyzer -xyz trajectory.xyz -Rg
   MakroLyzer -xyz trajectory.xyz -Rg --rebuild-topology-every 10

.. note::
    Structure modification always rebuilds its graph for every processed frame,
    independently of the analysis topology options. Dynamic analyses such as
    MSD and RMSD still require the same selected atom identities across frames,
    including when topology is rebuilt.

If only specific molecules of the structure should be considered during the analysis or modification, the user can select them using the ``-sel`` flag followed by a selection string.
Molecules can either be selected by exact formula or an element set. An exact composition includes digits (e.g. C2H6, CH4, C1H4), while an element set only contains element symbols without digits (e.g. CHO, CNH).
The first selection would select all molecules with exactly 2 carbon and 6 hydrogen atoms, while the second selection would select all molecules that contain only carbon, hydrogen, and oxygen atoms in any ratio.
Multiple selections can be provided separated by space (e.g. ``-sel C2H6 CH4 CHO``).

In case the user does not want to analyze the structure at each frame, the ``-nth`` flag can be used, followed by an integer number to analyze every n-th frame of the trajectory.
``-startStep`` (default: 0), and ``-endStep`` (default: through the end of the trajectory) can be used to define the frames to be analyzed. 
Frame indices are zero-based, rather than simulation timestep numbers or physical times.
Both indices must be non-negative, the end must be at least the start, and ``-nth`` must be at least 1.
The stride starts at the selected start frame: ``--startStep 5 --endStep 11 -nth 3`` selects frames 5, 8, and 11.
These settings apply to structural analysis, dynamic analysis, and structure modification.
RMSD uses the first selected frame as its reference.

In one MakroLyzer run, as many methods as desired can be called. 

Backbone determination
======================
For some structure analysis, such as dihedral angle calculation along the backbone of a macromolecule, the backbone of each connected subgraph needs to be determined.
It is determined by MakroLyzer in two distinct ways, depending on whether the specific polymer is a chain or forms a cycle. 
When the subgraph is a chain, the backbone is determined by first removing all nodes with a degree equal to one, i.e., the atoms with a single covalent bond. 
These nodes are typically hydrogen atoms or double-bonded oxygen atoms and are not considered part of the backbone by definition. 
Then, depth-first searches are conducted starting at atoms that now have a degree of one to identify the longest path, which corresponds to the backbone of the polymer strand. 
When the strand forms a cycle, the Paton algorithm for finding a fundamental set of cycles within a graph is applied, as implemented in the NetworkX Python package. 
The program automatically identifies whether a strand is a cycle or a chain. 
Therefore, users do not need to provide this detail. [3]_

.. note::
  For more complex cases like cross-linked or branched polymers, MakroLyzer cannot currently determine the "correct" backbone.

Atom Parameters
===========================
The following table lists all element types currently available in MakroLyzer, along with their atomic mass, van der Waals (vdW) radius [1]_, and covalent radius [2]_.

.. list-table::
   :widths: 25 25 25 25
   :header-rows: 1

   * - Element type
     - Mass [u]
     - vdW radius [Å]
     - Covalent radius [Å]
   * - H
     - 1.008
     - 1.20
     - 0.31
   * - C
     - 12.011
     - 1.70
     - 0.76
   * - N
     - 14.007
     - 1.55
     - 0.71
   * - O
     - 15.999
     - 1.52
     - 0.66
   * - F
     - 18.998
     - 1.47
     - 0.57
   * - P
     - 30.974
     - 1.80
     - 1.07
   * - S
     - 32.065
     - 1.80
     - 1.05
   * - Li
     - 6.941
     - 1.81
     - 1.28
   * - Na
     - 22.990
     - 2.27
     - 1.66
   * - K
     - 39.098
     - 2.75
     - 2.03
   * - Mg
     - 24.305
     - 1.73
     - 1.41
   * - Ca
     - 40.078
     - 2.31
     - 1.76
   * - B
     - 10.811
     - 1.65
     - 0.84
   * - Ag
     - 107.868
     - 1.72
     - 1.45
   * - Au
     - 196.967
     - 1.66
     - 1.36
   * - D
     - 0.00
     - 0.00
     - 0.00
   * - X
     - 1.00
     - 0.00
     - 0.00



.. [1] A. Bondi, van der Waals Volumes and Radii, J. Phys. Chem. 68 (3) (1964) 441-451.
       DOI: doi.org/10.1021/j100785a001
.. [2] B. Cordero, V. Gómez, A. Platero-Prats, M. Revés, J. Echeverría, E. Cremades, F. Barragán, S. Alvarez, Covalent radii revisited, Journal of the Chemical Society. Dalton Transactions (2008), 2832–2838
       DOI: doi.org/10.1039/b801115j
.. [3]  Jonas, K.; Dawer, Y.; Zaby, P.; Buchmüller, K.; Dick, L.; Mutzel, P.; Hollóczki, O.; Kirchner, B. MakroLyzer: A Graph-Based Software to Comb through Molecular Hairballs Using the Example of Nanoplastics. J. Phys. Chem. B 2025
       DOI: 10.1021/acs.jpcb.5c06175
