"""Dibenzodioxocin 5-5/4-O-beta connector, topology edits and placement."""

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
    """Return an unrelaxed dibenzodioxocin product without changing inputs.

    ``chain_monomer_id`` selects the existing H/G unit. Its C5 bonds to
    monomerA.C5 (H/G); its O4 bonds to monomerB.Ca (H/G/S). MonomerA.O4
    bonds to monomerB.Cb, closing the eight-membered ring. MonomerB retains
    its phenolic OH and is the default target for subsequent recipe growth.
    Both added graphs must contain one unit with distinct, fresh atom and
    monomer IDs. Reject unavailable sites before placing the monomers.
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
    chain_C_5 = _find_attachment_atom(chain, 'C_5', chain_monomer_id)
    chain_O_4 = _find_attachment_atom(chain, 'O_4', chain_monomer_id)
    # monomerA: C5 and O4
    monomerA_C_5 = _find_attachment_atom(monomerA, 'C_5', incoming_idA)
    monomerA_O_4 = _find_attachment_atom(monomerA, 'O_4', incoming_idA)
    # monomerB: Ca and Cb
    monomerB_C_a = _find_attachment_atom(monomerB, 'C_a', incoming_idB)
    monomerB_C_b = _find_attachment_atom(monomerB, 'C_b', incoming_idB)

    # Place monomers at the right positions near the chain monomer
    place_dibenzodioxocin_5_5_4_O_beta(
        chain, monomerA, monomerB, chain_C_5, chain_O_4,
        monomerA_C_5, monomerA_O_4, monomerB_C_a, monomerB_C_b,
        max_iterations=max_iterations,
    )
    edit_dibenzodioxocin_5_5_4_O_beta_topology(
        chain, monomerA, monomerB, chain_C_5, chain_O_4,
        monomerA_C_5, monomerA_O_4, monomerB_C_a, monomerB_C_b,
    )

    # Add nodes and new edges
    result = chain.copy()
    result.add_nodes_from(monomerA.nodes(data=True))
    result.add_edges_from(monomerA.edges(data=True))
    result.add_nodes_from(monomerB.nodes(data=True))
    result.add_edges_from(monomerB.edges(data=True))

    result.add_edge(chain_C_5, monomerA_C_5, bond_order=1, linkage='dibenzodioxocin-5-5/4-O-beta')
    result.add_edge(chain_O_4, monomerB_C_a, bond_order=1, linkage='dibenzodioxocin-5-5/4-O-beta')
    result.add_edge(monomerA_O_4, monomerB_C_b, bond_order=1, linkage='dibenzodioxocin-5-5/4-O-beta')

    for node, degree in result.degree():
        result.nodes[node]['degree'] = degree
    return result


def place_dibenzodioxocin_5_5_4_O_beta(
        chain, monomerA, monomerB, chain_C_5, chain_O_4, monomerA_C_5,
        monomerA_O_4, monomerB_C_a, monomerB_C_b, *, max_iterations=1500):
    """Seed the two added monomers in the chain ring's plane, in place.

    Align A's ring normal with the chain normal and put A.C5 at chain H5.
    Rank ring orientations by product-aware clashes, then compare their
    relaxed complete-product UFF energies using ``max_iterations`` per trial.
    For B, make Cb--Cg parallel to Ca--C1, align its ring plane, and put
    Ca--Cb parallel to the O4--O4 gap and approximately to C5--C5.
    Offset B outward in the plane by one ether-bond distance: placing its
    carbons directly on the O4 segment would nearly superimpose C and O.
    Coordinates are in angstroms. This is a planar starting geometry; UFF
    must subsequently relax the strained C5 distance and cyclic ether bonds.
    The chain and all topology are unchanged, including chain H5, which is
    omitted only from temporary scoring copies.
    """
    # Validate the chemistry first and score only the atoms in the product.
    scoring_chain, scoring_A, scoring_B = chain.copy(), monomerA.copy(), monomerB.copy()
    edit_dibenzodioxocin_5_5_4_O_beta_topology(
        scoring_chain, scoring_A, scoring_B, chain_C_5, chain_O_4,
        monomerA_C_5, monomerA_O_4, monomerB_C_a, monomerB_C_b,
    )
    chain_id = chain.nodes[chain_C_5]['monomer_id']
    first_id = monomerA.nodes[monomerA_C_5]['monomer_id']
    second_id = monomerB.nodes[monomerB_C_a]['monomer_id']
    hydrogen = _find_attachment_atom(chain, 'H_5', chain_id)
    target = _coordinates(chain, hydrogen)
    across = unit_vector(target - _coordinates(chain, chain_C_5))
    normal = ring_normal(chain, chain_id)

    joined = nx.compose_all((scoring_chain, scoring_A, scoring_B))
    for left, right in ((chain_C_5, monomerA_C_5), (chain_O_4, monomerB_C_a),
                        (monomerA_O_4, monomerB_C_b)):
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
    gamma = _find_attachment_atom(prepared_B, 'C_g', second_id)
    carbon1 = _find_attachment_atom(prepared_B, 'C_1', second_id)
    rotate_nodes(
        prepared_B, branch_nodes(prepared_B, monomerB_C_b, gamma),
        alignment_rotation(_coordinates(prepared_B, gamma) - _coordinates(prepared_B, monomerB_C_b),
                           _coordinates(prepared_B, carbon1) - _coordinates(prepared_B, monomerB_C_a)),
        _coordinates(prepared_B, monomerB_C_b),
    )

    def frame(axis, ring_axis):
        """Return an orthonormal frame with an attachment axis and ring normal."""
        along = unit_vector(axis)
        perpendicular = unit_vector(ring_axis - np.dot(ring_axis, along) * along)
        return np.column_stack((along, np.cross(perpendicular, along), perpendicular))

    first_hydrogen = _find_attachment_atom(monomerA, 'H_5', first_id)
    source_A = frame(_coordinates(monomerA, first_hydrogen) - _coordinates(monomerA, monomerA_C_5),
                     ring_normal(monomerA, first_id))
    nodes_A, nodes_B = list(monomerA), list(monomerB)
    original_A = np.array([_coordinates(monomerA, node) for node in nodes_A]) - _coordinates(monomerA, monomerA_C_5)
    midpoint_B = (_coordinates(prepared_B, monomerB_C_a) + _coordinates(prepared_B, monomerB_C_b)) / 2
    original_B = np.array([_coordinates(prepared_B, node) for node in nodes_B]) - midpoint_B
    source_B = frame(_coordinates(prepared_B, monomerB_C_b) - _coordinates(prepared_B, monomerB_C_a),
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
        oxygen_A = _coordinates(candidate_A, monomerA_O_4)
        oxygen_chain = _coordinates(chain, chain_O_4)
        gap = oxygen_A - oxygen_chain
        midpoint = (oxygen_A + oxygen_chain) / 2
        # Place the carbon pair beyond the oxygens, away from the biphenyl
        # rings. The perpendicular offset completes the two ether bonds;
        # their along-axis components come from the unequal O--O/Ca--Cb spans.
        along_gap = unit_vector(gap)
        outward = midpoint - (target + _coordinates(chain, chain_C_5)) / 2
        outward = unit_vector(outward - np.dot(outward, along_gap) * along_gap)
        ether_length = dictionaries.dictBondDistances()[('C-O', 'ether')]
        carbon_span = np.linalg.norm(_coordinates(prepared_B, monomerB_C_b)
                                     - _coordinates(prepared_B, monomerB_C_a))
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
        chain, monomerA, monomerB, chain_C_5, chain_O_4, monomerA_C_5,
        monomerA_O_4, monomerB_C_a, monomerB_C_b):
    """Prepare dibenzodioxocin participants in place, without coordinates.

    Chain and A each lose H5 and phenolic H_O4; retain both O4 atoms for
    the two ethers. B's Ca--Cb double bond becomes single; its original
    hydrogens remain. Add no atoms. Validate every site before any mutation;
    the connector supplies the C5--C5, O4--Ca and O4--Cb single bonds.
    """
    removals = []
    for graph, carbon5, oxygen in ((chain, chain_C_5, chain_O_4),
                                  (monomerA, monomerA_C_5, monomerA_O_4)):
        identity = graph.nodes[carbon5]['monomer_id']
        if graph.nodes[carbon5]['monomer_type'] not in {'H', 'G'}:
            raise ValueError("Dibenzodioxocin requires H/G at both C5 sites; S has no free C5-H.")
        try:
            hydrogen5 = _find_attachment_atom(graph, 'H_5', identity)
            phenolic_hydrogen = _find_attachment_atom(graph, 'H_O4', identity)
            carbon4 = _find_attachment_atom(graph, 'C_4', identity)
        except ValueError as exc:
            raise ValueError("Dibenzodioxocin requires free C5-H and phenolic O4-H sites.") from exc
        if (not graph.has_edge(carbon5, hydrogen5) or graph.degree(carbon5) != 3
                or graph.edges[carbon5, hydrogen5].get('bond_order') != 1
                or sum(graph.edges[carbon5, other].get('bond_order', 0) for other in graph[carbon5]) != 4):
            raise ValueError("Dibenzodioxocin requires a free aromatic C5-H site.")
        if (set(graph[oxygen]) != {carbon4, phenolic_hydrogen}
                or graph.edges[oxygen, carbon4].get('bond_order') != 1
                or graph.edges[oxygen, phenolic_hydrogen].get('bond_order') != 1):
            raise ValueError("Dibenzodioxocin requires a free phenolic O4-H site.")
        removals.append((graph, (hydrogen5, phenolic_hydrogen)))
    if (not monomerB.has_edge(monomerB_C_a, monomerB_C_b)
            or monomerB.edges[monomerB_C_a, monomerB_C_b].get('bond_order') != 2):
        raise ValueError("Dibenzodioxocin requires an incoming C_a--C_b double bond.")
    for graph, hydrogens in removals:
        graph.remove_nodes_from(hydrogens)
    monomerB.edges[monomerB_C_a, monomerB_C_b]['bond_order'] = 1
    for graph in (chain, monomerA, monomerB):
        for node, degree in graph.degree():
            graph.nodes[node]['degree'] = degree
