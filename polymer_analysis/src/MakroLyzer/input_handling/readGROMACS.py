"""Read GROMACS coordinates into the same frame format as the XYZ reader."""

from functools import partial
import warnings
import MDAnalysis as mda
from MDAnalysis.transformations.nojump import NoJump
from MDAnalysis.exceptions import NoDataError

import pandas as pd
import numpy as np


def _dna_atom_metadata(universe, strand_selections=None):
    """Return per-atom residue indices, strand labels and masses for one duplex.

    Explicit MDAnalysis selections must contain whole, disjoint nucleic residues.
    Otherwise two nonempty chain IDs or segment IDs identify the strands. Keep
    topology residue order: residue numbers can restart on the second strand.
    This only selects topology data; coordinate calculations belong to analyzers.
    """
    nucleic = universe.select_atoms('nucleic')
    if not len(nucleic):
        raise ValueError('DNA axis requires nucleic residues recognized by MDAnalysis.')
    if strand_selections is not None:
        if len(strand_selections) != 2:
            raise ValueError('--dna-strands requires exactly two selections.')
        strands = [universe.select_atoms(selection) for selection in strand_selections]
    else:
        strands = None
        try:
            chains = nucleic.chainIDs
        except NoDataError:
            chains = np.full(len(nucleic), '')
        segments = nucleic.segids
        # Chain names can repeat in different segments. Combining both prevents
        # multiple duplexes from silently becoming one pair of oversized strands.
        if any(str(chain).strip() for chain in chains):
            labels = list(zip(segments, chains))
            identified = all(str(chain).strip() for chain in chains)
        else:
            labels = list(segments)
            identified = all(str(segment).strip() for segment in segments)
        names = list(dict.fromkeys(labels))
        if identified and len(names) == 2:
            strands = [nucleic[np.array([label == name for label in labels])]
                       for name in names]
        if strands is None:
            raise ValueError('Cannot identify two DNA strands; supply --dna-strands '
                             'with two whole-residue MDAnalysis selections.')

    first, second = [set(strand.indices) for strand in strands]
    if not first or not second or first & second:
        raise ValueError('DNA strand selections must be nonempty and disjoint.')
    nucleic_ids = set(nucleic.indices)
    for strand in strands:
        if not set(strand.indices) <= nucleic_ids:
            raise ValueError('DNA strands must contain only recognized nucleic residues.')
        if set(strand.residues.atoms.indices) != set(strand.indices):
            raise ValueError('DNA strand selections must contain whole residues.')
    if set(strands[0].resindices) & set(strands[1].resindices):
        raise ValueError('A DNA residue cannot belong to both strands.')
    if len(strands[0].residues) != len(strands[1].residues):
        raise ValueError('DNA strands must have the same number of residues.')

    # Unselected solvent/protein atoms stay in the frame for other analyzers.
    labels = np.full(len(universe.atoms), -1, dtype=int)
    for number, strand in enumerate(strands):
        labels[strand.indices] = number
    masses = universe.atoms.masses
    selected_masses = masses[labels >= 0]
    if not np.all(np.isfinite(selected_masses)) or np.any(selected_masses <= 0):
        raise ValueError('DNA axis requires finite, positive atom masses in the topology.')
    return {'residue_index': universe.atoms.resindices.copy(),
            'dna_strand': labels, 'mass': masses.copy()}


def readGROMACS(topology_path: str, trajectory_path: str = None, unwrap: bool = False,
                *, dna_axis=False, strand_selections=None):
    """Yield independent frames with element labels and coordinates in Ångström.

    GRO/PDB files can be read alone; TRR/XTC files require a topology with
    matching atom order. Missing elements are guessed from atom names by
    MDAnalysis. Bonds and periodic boxes are still handled by MakroLyzer.
    dna_axis adds residue/strand metadata for the graph-based DNA analyzer;
    strand_selections optionally identifies two strands with MDAnalysis syntax.
    """

    paths = (str(topology_path),) if trajectory_path is None else (
        str(topology_path), str(trajectory_path)
    )
    universe = mda.Universe(*paths, convert_units=True)
    try:
        if unwrap:
            universe.trajectory.add_transformations(NoJump())
        try:
            elements = universe.atoms.elements
            needs_guess = any(not str(element).strip() for element in elements)
        except NoDataError:
            needs_guess = True
        if needs_guess:
            warnings.warn(
                "Missing element information: MDAnalysis is guessing elements from "
                "atom names. Check these assignments, especially for nonstandard "
                "names or coarse-grained systems.",
                UserWarning,
                stacklevel=2,
            )
            universe.guess_TopologyAttrs(to_guess=['elements'])
        elements = [str(element).strip().capitalize() for element in universe.atoms.elements]
        if any(not element for element in elements):
            raise ValueError("Could not determine all elements. Supply a topology with element information.")

        metadata = _dna_atom_metadata(universe, strand_selections) if dna_axis else {}
        for timestep in universe.trajectory:
            # Readers reuse their coordinate buffers; retained frames must own their data.
            frame = pd.DataFrame(timestep.positions.copy(), columns=['x', 'y', 'z'])
            frame.insert(0, 'atom', elements)
            frame['index'] = universe.atoms.indices
            for name, values in metadata.items():
                frame[name] = values
            yield frame
    finally:
        universe.trajectory.close()


def readGROMACS_trr(tpr_path: str, trr_path: str):
    """Yield frames from a topology and TRR trajectory."""
    yield from readGROMACS(tpr_path, trr_path)


def readGROMACS_gro(gro_path: str):
    """Yield the structure in a GRO file (MDAnalysis reads its first frame)."""
    yield from readGROMACS(gro_path)


def readGROMACS_pdb(pdb_path: str):
    """Yield each model in a PDB file."""
    yield from readGROMACS(pdb_path)


def input_reader(args):
    """Return the input path and reader for either processing pipeline."""
    options = {}
    if args.get('dnaAxis') is not None:
        options = {'dna_axis': True, 'strand_selections': args.get('dna_strands')}
    for key in ('groFile', 'pdbFile'):
        if args.get(key):
            return args[key], partial(readGROMACS, **options) if options else readGROMACS
    for key in ('trrFile', 'xtcFile'):
        if args.get(key):
            topology = args.get('topologyFile')
            if not topology:
                raise ValueError('TRR/XTC input requires -tpr/--topology.')
            return args[key], partial(readGROMACS, topology, **options)
    raise ValueError('No supported input file was provided.')
