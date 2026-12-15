DNA midpoint centerline
=======================

Export an approximate DNA centerline as a multi-frame XYZ file, with one point
per residue pair in each analyzed frame. Load it alongside the DNA trajectory
to visualize bending and motion. Coordinates are in Ångström; the ``C`` labels
represent curve points.

Command line
------------

.. code-block:: bash

   MakroLyzer -xtc dna.xtc -tpr dna.pdb --dnaAxis -o results
   MakroLyzer -gro dna.gro --dnaAxis axis.xyz \
       --dna-strands "resindex 0:19" "resindex 20:39"

``--dnaAxis [FILE]`` defaults to ``dna_axis.xyz``. Relative paths respect
``-o/--output-dir``; existing files are preserved using numbered filenames.
Frame selection with ``-startStep``, ``-endStep`` and ``-nth`` is supported.
XYZ comments record the original zero-based frame indices.

Use GRO/PDB structures, multi-model PDB files, or XTC/TRR trajectories with a
TPR, GRO or PDB topology supplied through ``-tpr/--topology``. XYZ and LAMMPS
inputs lack the required residue identities.

Strand selection
----------------

The analyzer uses MDAnalysis to identify nucleic residues and two strands from
their chain IDs (within each segment), or segment IDs when chain IDs are absent.
Solvent and protein atoms are ignored.

If automatic identification fails, supply ``--dna-strands STRAND1 STRAND2``
with two quoted `MDAnalysis selections
<https://docs.mdanalysis.org/stable/documentation_pages/selections.html>`_.
Use topology selections such as ``chainID``, ``segid`` or ``resindex``.
Each selection must contain whole, nonoverlapping nucleic residues, with equal
residue counts on both strands. ``resindex`` is zero-based and unique across
the topology; ``resid`` can repeat between chains. Nonstandard residue names
may require renaming to be recognized by MDAnalysis.

Use one fully paired, antiparallel duplex without gaps or overhangs. Residues
are paired in topology order, reversing the second strand; pairing is assumed
rather than detected. For multiple duplexes, select one explicitly per run.
The global ``-sel`` selection does not restrict this analyzer.

Calculation and limitations
---------------------------

For each residue pair, calculate the midpoint between the two whole-residue
centers of mass. Smooth these points along the duplex using a moving average
with reflected ends and a window of 10 pairs, reduced for shorter duplexes.
Frames are processed independently. The result is a midpoint curve, not a local
helical axis derived from base reference frames.

Keep the entire duplex together in one consistent periodic image before
analysis: the analyzer does not reconstruct periodic boundaries or align frames.
Omit ``-bs`` to preserve preprocessed coordinates, since that option applies
MakroLyzer's graph-coordinate wrapping/compacting behavior.

References
----------

MDAnalysis provides topology and trajectory reading and atom selections:

* Michaud-Agrawal et al. (2011), *MDAnalysis: A toolkit for the analysis of
  molecular dynamics simulations*. `doi:10.1002/jcc.21787
  <https://doi.org/10.1002/jcc.21787>`_.
* Gowers et al. (2016), *MDAnalysis: A Python package for the rapid analysis of
  molecular dynamics simulations*. `doi:10.25080/Majora-629e541a-00e
  <https://doi.org/10.25080/Majora-629e541a-00e>`_.
