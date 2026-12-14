# Module of Maxim Varenicja
"""Approximate a duplex centerline from paired residue centers of mass."""

import numpy as np

from MakroLyzer.structure_modules.structureBase import StructureAnalyzer


class DNAAxisAnalyzer(StructureAnalyzer):
    """Compute and export a smoothed midpoint curve for one antiparallel duplex.

    Graph nodes require residue_index, dna_strand (0/1, or -1 for solvent) and
    mass metadata from the topology reader. Pair residues in topology order on
    strand 0 with reverse topology order on strand 1. This assumes a fully paired
    duplex without gaps; it does not infer hydrogen bonds or local base frames.
    Coordinates and returned (base_pairs, 3) arrays use Ångström.
    """

    # Strand selection is topology-based; global formula selections must not
    # remove atoms from individual residues before their centers are calculated.
    requires_full_graph = True

    def __init__(self, output_handler=None, window=10):
        """Set the output handler and positive spatial smoothing window.

        window is measured in base pairs, not trajectory frames. Short duplexes
        use at most their own length; window=1 returns unsmoothed midpoints.
        """
        super().__init__(output_handler)
        if isinstance(window, bool) or not isinstance(window, int) or window < 1:
            raise ValueError('DNA smoothing window must be a positive integer.')
        self.window = window

    def compute(self, graph):
        """Return the spatially smoothed residue-pair midpoints for this graph.

        Uses only graph node attributes, leaving coordinates and topology intact.
        Non-DNA atoms are ignored. Selected strands must retain whole residues;
        CLI strand selections enforce this before the graph is constructed.
        """
        if not graph or any('dna_strand' not in data for _, data in graph.nodes(data=True)):
            raise ValueError('DNA axis requires residue/strand metadata from a GRO/PDB topology.')
        strands = [{}, {}]
        for node, data in graph.nodes(data=True):
            strand = data['dna_strand']
            if strand in (0, 1):
                strands[strand].setdefault(data['residue_index'], []).append(node)
        if not strands[0] or len(strands[0]) != len(strands[1]):
            raise ValueError('DNA axis requires two nonempty strands with equal residue counts.')

        centers = []
        for strand in strands:
            strand_centers = []
            # Unique topology residue indices remain ordered even when user-facing
            # residue IDs restart or are not consecutive on the second chain.
            for residue in sorted(strand):
                nodes = strand[residue]
                masses = np.array([graph.nodes[node]['mass'] for node in nodes], dtype=float)
                positions = np.array([graph.get_coordinates(node) for node in nodes])
                if (not np.all(np.isfinite(positions)) or not np.all(np.isfinite(masses))
                        or np.any(masses <= 0)):
                    raise ValueError('DNA axis requires finite coordinates and positive finite masses.')
                strand_centers.append(np.average(positions, weights=masses, axis=0))
            centers.append(np.array(strand_centers))
        midpoints = 0.5 * (centers[0] + centers[1][::-1])
        return self.smooth_axis(midpoints)

    def smooth_axis(self, points):
        """Average neighboring points with reflected ends, returning the same shape.

        For even windows, the extra neighbor is on the lower-index side, matching
        the historical branch convention. Clip the window for short duplexes so
        no empty averages occur. No temporal smoothing or arbitrary offset is used.
        """
        window = min(self.window, len(points))
        if window == 1:
            return points.copy()
        left = window // 2
        padded = np.pad(points, ((left, window - 1 - left), (0, 0)), mode='reflect')
        return np.array([padded[i:i + window].mean(axis=0) for i in range(len(points))])

    def render_output(self, data, frame_idx):
        """Write one XYZ block, streaming or collecting with the shared handler."""
        lines = [str(len(data)), f'DNA midpoint centerline frame {frame_idx}; coordinates in Angstrom']
        lines.extend(f'C {x:.6f} {y:.6f} {z:.6f}' for x, y, z in data)
        block = '\n'.join(lines)
        if self.output_handler.mode == 'streaming' and not self.output_handler._initialized:
            # Initialize with the first complete frame, avoiding a blank XYZ header.
            # The shared handler chooses a new filename if one already exists.
            self.output_handler.initialize_file(block)
        else:
            self.output_handler.append_row(block)
