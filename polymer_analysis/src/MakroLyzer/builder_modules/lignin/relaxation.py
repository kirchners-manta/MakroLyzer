"""Select chemically complete neighborhoods for intermediate lignin UFF passes."""

import networkx as nx
import numpy as np
from scipy.spatial import cKDTree


LOCAL_POLICY_VERSION = 1
LOCAL_RADIUS = 6.0  # Angstrom; a mobility neighborhood, not an interaction cutoff.


class LocalRegion:
    """Select movable atoms for one explicit addition and all its trial products.

    The immutable prefix identifies changed/removed atoms and bonds. Every query
    uses the actual trial coordinates and returns graph-node IDs, never RDKit
    indices. Entire units and intersecting interunit rings move together.
    """

    def __init__(self, prefix, target_id, incoming_ids):
        """Snapshot prefix bonds/owners and the explicit participating unit IDs."""
        self.owners = nx.get_node_attributes(prefix, 'monomer_id')
        self.bonds = {frozenset((a, b)): data['bond_order']
                      for a, b, data in prefix.edges(data=True)}
        self.core = frozenset((target_id, *incoming_ids))

    def __call__(self, graph):
        """Return the complete movable region for a chemically edited trial graph.

        Include changed participants, one bonded unit shell and spatial contacts
        within 6 Angstrom of the core. Spatial expansion is performed once, so
        nearby contacts do not recursively flood the strand. Close ring membership
        afterward to avoid fixing part of a cyclic motif across the region edge.
        """
        owners = nx.get_node_attributes(graph, 'monomer_id')
        core = set(self.core)
        bonds = {frozenset((a, b)): data['bond_order']
                 for a, b, data in graph.edges(data=True)}
        for bond in self.bonds.keys() | bonds.keys():
            if self.bonds.get(bond) != bonds.get(bond):
                core.update(owners.get(node, self.owners.get(node)) for node in bond)
        # Removed atoms can identify an existing provider even when no surviving
        # changed bond names it. New atoms belong to complete selected units.
        core.update(self.owners[node] for node in self.owners.keys() - owners.keys())
        selected = set(core)
        for left, right in graph.edges():
            a, b = owners[left], owners[right]
            if a in core:
                selected.add(b)
            if b in core:
                selected.add(a)
        nodes = list(graph)
        positions = np.array([[graph.nodes[n][key] for key in ('x', 'y', 'z')]
                              for n in nodes], dtype=float)
        if not np.isfinite(positions).all():
            raise ValueError('Local relaxation requires finite coordinates.')
        core_positions = positions[[owners[node] in core for node in nodes]]
        if not len(core_positions):
            raise ValueError('Local relaxation has no participating atoms in the product.')
        neighbors = cKDTree(positions).query_ball_point(core_positions, LOCAL_RADIUS)
        selected.update(owners[nodes[index]] for group in neighbors for index in group)
        # Cycle-basis closure handles fused cyclic motifs too. Acyclic ether
        # motifs do not propagate selection through the entire strand.
        rings = [set(owners[node] for node in cycle) for cycle in nx.cycle_basis(graph)]
        while True:
            expanded = selected.union(*(ring for ring in rings if ring & selected))
            if expanded == selected:
                break
            selected = expanded
        return frozenset(node for node in nodes if owners[node] in selected)
