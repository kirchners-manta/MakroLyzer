"""
Dibenzodioxocin 5-5/4-O-beta connector, topology edits and placement.
"""

import numpy as np
from scipy.spatial.transform import Rotation
import networkx as nx
from MakroLyzer import dictionaries
from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.ligninHelpers import (
    _coordinates,
    _find_attachment_atom,
    alignment_rotation,
    branch_nodes,
    clash_score,
    ring_normal,
    rotate_nodes,
    unit_vector,
)


def connect_dibenzodioxocin_5_5_4_O_beta(
        chain, monomerA, monomerB, chain_monomer_id, *, max_iterations=1500):
    """
    scaffold:
    - chain_C5 -- monomerA_C5.
    - chain_O4 -- monomerB_Ca.
    - monomerA_O4 -- monomerB_Cb.

    Find corresponding atoms, place new monomer at the right position of the chain and
    add/remove edges.
    """
    if set(chain).intersection(monomerA):
        raise ValueError("Chain and incoming monomer must have disjoint node IDs.")
    if set(chain).intersection(monomerB):
        raise ValueError("Chain and incoming monomer must have disjoint node IDs.")
    if set(monomerB).intersection(monomerA):
        raise ValueError("Incoming monomers must have disjoint node IDs.")
    chain, monomerA, monomerB = chain.copy(), monomerA.copy(), monomerB.copy()
    incoming_idsA = {data['monomer_id'] for _, data in monomerA.nodes(data=True)}
    incoming_idsB = {data['monomer_id'] for _, data in monomerB.nodes(data=True)}
    if len(incoming_idsA) != 1 or len(incoming_idsB) != 1:
        raise ValueError("Incoming graph must contain exactly one monomer.")
    incoming_idA = incoming_idsA.pop()
    incoming_idB = incoming_idsB.pop()
    if incoming_idA == incoming_idB:
        raise ValueError("Incoming monomers must have distinct monomer IDs.")
    if any(data['monomer_id'] == incoming_idA for _, data in chain.nodes(data=True)):
        raise ValueError("Incoming monomer ID must not already occur in the chain.")
    if any(data['monomer_id'] == incoming_idB for _, data in chain.nodes(data=True)):
        raise ValueError("Incoming monomer ID must not already occur in the chain.")

    # chain: C5 and O4
    chain_C5 = _find_attachment_atom(chain, 'C_5', chain_monomer_id)
    chain_O4 = _find_attachment_atom(chain, 'O_4', chain_monomer_id)
    # monomerA: C5 and O4
    monomerA_C5 = _find_attachment_atom(monomerA, 'C_5', incoming_idA)
    monomerA_O4 = _find_attachment_atom(monomerA, 'O_4', incoming_idA)
    # monomerB: Ca and Cb
    monomerB_Ca = _find_attachment_atom(monomerB, 'C_a', incoming_idB)
    monomerB_Cb = _find_attachment_atom(monomerB, 'C_b', incoming_idB)

    # Place monomers at the right positions near the chain monomer
    place_dibenzodioxocin_5_5_4_O_beta(
        chain, monomerA, monomerB, chain_C5, chain_O4,
        monomerA_C5, monomerA_O4, monomerB_Ca, monomerB_Cb,
        max_iterations=max_iterations,
    )
    edit_dibenzodioxocin_5_5_4_O_beta_topology(
        chain, monomerA, monomerB, chain_C5, chain_O4,
        monomerA_C5, monomerA_O4, monomerB_Ca, monomerB_Cb,
    )

    # Add nodes and new edges
    result = chain.copy()
    result.add_nodes_from(monomerA.nodes(data=True))
    result.add_edges_from(monomerA.edges(data=True))
    result.add_nodes_from(monomerB.nodes(data=True))
    result.add_edges_from(monomerB.edges(data=True))

    result.add_edge(chain_C5, monomerA_C5, bond_order=1, linkage='dibenzodioxocin-5-5/4-O-beta')
    result.add_edge(chain_O4, monomerB_Ca, bond_order=1, linkage='dibenzodioxocin-5-5/4-O-beta')
    result.add_edge(monomerA_O4, monomerB_Cb, bond_order=1, linkage='dibenzodioxocin-5-5/4-O-beta')

    for node, degree in result.degree():
        result.nodes[node]['degree'] = degree
    return result


def place_dibenzodioxocin_5_5_4_O_beta(
        chain, monomerA, monomerB, chain_C5, chain_O4, monomerA_C5,
        monomerA_O4, monomerB_Ca, monomerB_Cb, *, max_iterations=1500):
    """
    - Align monomerA's ring with the chain ring; place monomerA_C5 at chain_H5.
    - Try both ring-normal signs and in-plane turns from -40 to +40 degrees,
      in 20-degree steps.
    - Make monomerB_Cb->monomerB_Cg parallel to monomerB_Ca->monomerB_C1.
    - Align monomerB's ring normal with the chain normal, testing both signs.
    - Place monomerB_Ca--monomerB_Cb parallel to chain_O4--monomerA_O4,
      offset outward in the plane to seed both ether bonds.
    - Rank seeds by clashes; select by relaxed full-product UFF energy.
    - Keep the winning initial coordinates; leave the chain and topology unchanged.
    """
    # Validate the chemistry first and score only the atoms in the product.
    scoring_chain, scoring_A, scoring_B = chain.copy(), monomerA.copy(), monomerB.copy()
    edit_dibenzodioxocin_5_5_4_O_beta_topology(
        scoring_chain, scoring_A, scoring_B, chain_C5, chain_O4,
        monomerA_C5, monomerA_O4, monomerB_Ca, monomerB_Cb,
    )
    chain_id = chain.nodes[chain_C5]['monomer_id']
    first_id = monomerA.nodes[monomerA_C5]['monomer_id']
    second_id = monomerB.nodes[monomerB_Ca]['monomer_id']
    chain_H5 = _find_attachment_atom(chain, 'H_5', chain_id)
    target = _coordinates(chain, chain_H5)
    across = unit_vector(target - _coordinates(chain, chain_C5))
    normal = ring_normal(chain, chain_id)

    joined = nx.compose_all((scoring_chain, scoring_A, scoring_B))
    for left, right in ((chain_C5, monomerA_C5), (chain_O4, monomerB_Ca),
                        (monomerA_O4, monomerB_Cb)):
        joined.add_edge(left, right, bond_order=1)
    # Exempt bonded neighbors through all three new connections, including
    # the ring closure; ordinary cross-monomer nonbonded contacts still count.
    exclusions = {
        (fixed, moving)
        for fixed in joined
        for moving in nx.single_source_shortest_path_length(joined, fixed, cutoff=3)
        if joined.nodes[fixed]['monomer_id'] != joined.nodes[moving]['monomer_id']
    }

    # Bend only the gamma branch, keeping its internal geometry intact.
    # Its Cb--Cg vector should point alongside the Ca--C1 vector, as requested.
    prepared_B = monomerB.copy()
    monomerB_Cg = _find_attachment_atom(prepared_B, 'C_g', second_id)
    monomerB_C1 = _find_attachment_atom(prepared_B, 'C_1', second_id)
    rotate_nodes(
        prepared_B, branch_nodes(prepared_B, monomerB_Cb, monomerB_Cg),
        alignment_rotation(_coordinates(prepared_B, monomerB_Cg) - _coordinates(prepared_B, monomerB_Cb),
                           _coordinates(prepared_B, monomerB_C1) - _coordinates(prepared_B, monomerB_Ca)),
        _coordinates(prepared_B, monomerB_Cb),
    )

    def frame(axis, ring_axis):
        """
        Return an orthonormal frame with an attachment axis and ring normal.
        """
        along = unit_vector(axis)
        perpendicular = unit_vector(ring_axis - np.dot(ring_axis, along) * along)
        return np.column_stack((along, np.cross(perpendicular, along), perpendicular))

    monomerA_H5 = _find_attachment_atom(monomerA, 'H_5', first_id)
    source_A = frame(_coordinates(monomerA, monomerA_H5) - _coordinates(monomerA, monomerA_C5),
                     ring_normal(monomerA, first_id))
    nodes_A, nodes_B = list(monomerA), list(monomerB)
    original_A = np.array([_coordinates(monomerA, node) for node in nodes_A]) - _coordinates(monomerA, monomerA_C5)
    midpoint_B = (_coordinates(prepared_B, monomerB_Ca) + _coordinates(prepared_B, monomerB_Cb)) / 2
    original_B = np.array([_coordinates(prepared_B, node) for node in nodes_B]) - midpoint_B
    source_B = frame(_coordinates(prepared_B, monomerB_Cb) - _coordinates(prepared_B, monomerB_Ca),
                     ring_normal(prepared_B, second_id))
    trials = []
    # In-plane turns leave the ring normals aligned while allowing an
    # attached precursor to clear the new biphenyl partner and ether bridge.
    for sign_A, angle in ((sign, angle) for sign in (1, -1) for angle in range(-40, 41, 20)):
        turn = Rotation.from_rotvec(normal * np.deg2rad(angle)).as_matrix()
        positions_A = original_A @ (turn @ frame(-across, sign_A * normal) @ source_A.T).T + target
        candidate_A = scoring_A.copy()
        for node, position in zip(nodes_A, positions_A):
            if node in candidate_A:
                candidate_A.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
        monomerA_O4_position = _coordinates(candidate_A, monomerA_O4)
        chain_O4_position = _coordinates(chain, chain_O4)
        gap = monomerA_O4_position - chain_O4_position
        midpoint = (monomerA_O4_position + chain_O4_position) / 2
        # Place the carbon pair beyond the oxygens, away from the biphenyl
        # rings. The perpendicular offset completes the two ether bonds;
        # their along-axis components come from the unequal O--O/Ca--Cb spans.
        along_gap = unit_vector(gap)
        outward = midpoint - (target + _coordinates(chain, chain_C5)) / 2
        outward = unit_vector(outward - np.dot(outward, along_gap) * along_gap)
        ether_length = dictionaries.dictBondDistances()[('C-O', 'ether')]
        carbon_span = np.linalg.norm(_coordinates(prepared_B, monomerB_Cb)
                                     - _coordinates(prepared_B, monomerB_Ca))
        axial_offset = (np.linalg.norm(gap) - carbon_span) / 2
        if abs(axial_offset) >= ether_length:
            # This orientation separates the oxygens too far to bridge with
            # two ether bonds and the intact alpha--beta carbon pair.
            continue
        height = np.sqrt(ether_length ** 2 - axial_offset ** 2)
        midpoint += height * outward
        for sign_B in (1, -1):
            positions_B = original_B @ (frame(gap, sign_B * normal) @ source_B.T).T + midpoint
            candidate_B = scoring_B.copy()
            for node, position in zip(nodes_B, positions_B):
                candidate_B.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
            score = (clash_score(scoring_chain, candidate_A, excluded_pairs=exclusions)
                     + clash_score(scoring_chain, candidate_B, excluded_pairs=exclusions)
                     + clash_score(candidate_A, candidate_B, excluded_pairs=exclusions))
            trials.append((score, positions_A, positions_B, candidate_A, candidate_B))
    if not trials:
        raise ValueError("Cannot place dibenzodioxocin: no bridgeable O4--O4 gap.")
    # The clash score omits bonded strain and cannot tell which side of an
    # attached precursor lets the ring relax. Compare complete products,
    # as for resinol/spirodienone, while retaining the winning planar seed.
    best_energy, best_positions = float('inf'), None
    for _, positions_A, positions_B, candidate_A, candidate_B in sorted(trials, key=lambda trial: trial[0]):
        candidate = joined.copy()
        for graph in (candidate_A, candidate_B):
            for node, data in graph.nodes(data=True):
                candidate.nodes[node].update(data)
        relaxed = globalHelpers.optimize_structure(candidate, max_iterations=max_iterations)
        energy = relaxed.graph['uff_optimization']['final_energy']
        if energy < best_energy:
            best_energy, best_positions = energy, (positions_A, positions_B)
    for graph, nodes, positions in zip((monomerA, monomerB), (nodes_A, nodes_B), best_positions):
        for node, position in zip(nodes, positions):
            graph.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))


def edit_dibenzodioxocin_5_5_4_O_beta_topology(
        chain, monomerA, monomerB, chain_C5, chain_O4, monomerA_C5,
        monomerA_O4, monomerB_Ca, monomerB_Cb):
    """
    chain: remove chain_H5 and chain_HO4; retain chain_O4.
    monomerA: remove monomerA_H5 and monomerA_HO4; retain monomerA_O4.
    monomerB: reduce monomerB_Ca--monomerB_Cb to single; retain its hydrogens.
    """
    removals = []
    for graph, unit_C5, unit_O4 in ((chain, chain_C5, chain_O4),
                                  (monomerA, monomerA_C5, monomerA_O4)):
        identity = graph.nodes[unit_C5]['monomer_id']
        if graph.nodes[unit_C5]['monomer_type'] not in {'H', 'G'}:
            raise ValueError("Dibenzodioxocin requires H/G at both C5 sites; S has no free C5-H.")
        try:
            unit_H5 = _find_attachment_atom(graph, 'H_5', identity)
            unit_HO4 = _find_attachment_atom(graph, 'H_O4', identity)
            unit_C4 = _find_attachment_atom(graph, 'C_4', identity)
        except ValueError as exc:
            raise ValueError("Dibenzodioxocin requires free C5-H and phenolic O4-H sites.") from exc
        if (not graph.has_edge(unit_C5, unit_H5) or graph.degree(unit_C5) != 3
                or graph.edges[unit_C5, unit_H5].get('bond_order') != 1
                or sum(graph.edges[unit_C5, other].get('bond_order', 0) for other in graph[unit_C5]) != 4):
            raise ValueError("Dibenzodioxocin requires a free aromatic C5-H site.")
        if (set(graph[unit_O4]) != {unit_C4, unit_HO4}
                or graph.edges[unit_O4, unit_C4].get('bond_order') != 1
                or graph.edges[unit_O4, unit_HO4].get('bond_order') != 1):
            raise ValueError("Dibenzodioxocin requires a free phenolic O4-H site.")
        removals.append((graph, (unit_H5, unit_HO4)))
    if (not monomerB.has_edge(monomerB_Ca, monomerB_Cb)
            or monomerB.edges[monomerB_Ca, monomerB_Cb].get('bond_order') != 2):
        raise ValueError("Dibenzodioxocin requires an incoming C_a--C_b double bond.")
    for graph, hydrogens in removals:
        graph.remove_nodes_from(hydrogens)
    monomerB.edges[monomerB_Ca, monomerB_Cb]['bond_order'] = 1
    for graph in (chain, monomerA, monomerB):
        for node, degree in graph.degree():
            graph.nodes[node]['degree'] = degree
