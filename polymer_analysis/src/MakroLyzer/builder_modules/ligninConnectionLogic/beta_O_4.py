"""Beta-O-4 and reverse 4-O-beta connectors, topology edits and placement."""

import numpy as np
from scipy.spatial.transform import Rotation
import networkx as nx
from MakroLyzer import dictionaries
from MakroLyzer.builder_modules.ligninHelpers import (
    _coordinates,
    _find_attachment_atom,
    alignment_rotation,
    clash_score,
    ring_normal,
)


def connect_4_O_beta(chain, monomer, chain_monomer_id):
    """Scaffold: chain beta carbon connects to incoming monomer O-4.

    Find corresponding two atoms, place new monomer at the right position of the chain and
    add/remove edges.
    """

    if set(chain).intersection(monomer):
        raise ValueError("Chain and incoming monomer must have disjoint node IDs.")
    chain = chain.copy()
    monomer = monomer.copy()
    # The incoming graph represents one new monomer, with an identity not
    # already present in the chain. Node IDs and monomer IDs serve different roles.
    incoming_ids = {data['monomer_id'] for _, data in monomer.nodes(data=True)}
    if len(incoming_ids) != 1:
        raise ValueError("Incoming graph must contain exactly one monomer.")
    incoming_id = incoming_ids.pop()  # Extract the single ID from the set.

    # beta belongs to the preceding recipe monomer.
    # O_4 belongs to the incoming monomer.
    # These variables hold node IDs, not atom data.
    chain_Cb = _find_attachment_atom(chain, 'C_b', chain_monomer_id)
    monomer_O4 = _find_attachment_atom(monomer, 'O_4', incoming_id)

    # Place new monomer at the correct position near the existing chain
    place_4_O_beta(chain, monomer, chain_Cb, monomer_O4)
    edit_4_O_beta_topology(chain, monomer, chain_Cb, monomer_O4)

    # Add nodes and edges from the incomming monomer to the chain
    result = chain.copy()
    result.add_nodes_from(monomer.nodes(data=True))
    result.add_edges_from(monomer.edges(data=True))
    # Add the new 4-O-beta bond connecting chain and new monomer
    result.add_edge(chain_Cb, monomer_O4, bond_order=1, linkage='4-O-beta')

    # update degree
    for node, degree in result.degree():
        result.nodes[node]['degree'] = degree

    return result


def place_4_O_beta(chain, monomer, chain_Cb, monomer_O4):
    """
    Place incoming monomer with its O_4 above C_b along the six-ring
    normal of the "C_b" monomer.

    Rigidly rotate O_4 - C_4 onto that normal, giving C_b - O_4 - C_4
    an initial angle of 180 degrees.
    Try both ring-normal signs and 20-degree rotations about the new bond.
    Choose the least-overlapping candidate, including the new alpha hydroxyl.
    This is an initial placement search, not a guarantee of clash-free geometry.
    """
    chain_id = chain.nodes[chain_Cb]['monomer_id']
    incoming_id = monomer.nodes[monomer_O4]['monomer_id']

    normal = ring_normal(chain, chain_id)

    # get C-O bond vector of incomming monomer
    monomer_C4 = _find_attachment_atom(monomer, 'C_4', incoming_id)
    origin = _coordinates(monomer, monomer_O4)
    direction = _coordinates(monomer, monomer_C4) - origin
    length = np.linalg.norm(direction)

    direction /= length
    bond_length = dictionaries.dictBondDistances()[('C-O', 'ether')]
    nodes = list(monomer)
    # Shift coordinates to O_4 as origin so rotations pivot about that atom.
    # Preserve this starting array so trials do not accumulate rotation errors.
    original = np.array([_coordinates(monomer, node) for node in nodes]) - origin
    best_score = float('inf')
    best_positions = None

    # Outer loop: attach above or below the preceding monomer's ring plane,
    #             above the C_b of the "old" monomer
    for sign in (1, -1):
        outward = sign * normal
        # Rotate O_4->C_4 onto the chosen outward direction. The cross product
        # gives the rotation axis; atan2(sine, cosine) gives its angle in radians.
        rotation = alignment_rotation(direction, outward)
        aligned = rotation.apply(original)
        # Translation puts O_4 one dictionary bond length away from C_b.
        target = _coordinates(chain, chain_Cb) + bond_length * outward

        # Inner loop: twist the aligned monomer about the new C_b--O_4 axis. (Like a spindle)
        # This changes its orientation without changing the attachment distance.
        for angle in range(0, 360, 20):
            twist = Rotation.from_rotvec(outward * np.deg2rad(angle))
            positions = twist.apply(aligned) + target
            # Trial copies let us edit topology for scoring without altering
            # the original chain or the next trial's starting monomer.
            candidate = monomer.copy()
            for node, position in zip(nodes, positions):
                candidate.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
            # Score the actual edited atoms: omit H_O4 and include O_a/H_Oa.
            candidate_chain = chain.copy()
            edit_4_O_beta_topology(candidate_chain, candidate, chain_Cb, monomer_O4)
            # Linker-specific exemptions: graph distances across the new bond
            # of at most three bonds (1-2, 1-3, and 1-4 pairs).
            chain_depth = nx.single_source_shortest_path_length(candidate_chain, chain_Cb, cutoff=2)
            monomer_depth = nx.single_source_shortest_path_length(candidate, monomer_O4, cutoff=2)
            # Each pair is (chain atom ID, incoming atom ID).
            # A depth is the number of existing bonds from the attachment atom.
            # Add 1 for the proposed C_b--O_4 bond between the two graphs.
            # Example: C_a -> C_b -> O_4 -> C_4 spans 1 + 1 + 1 = 3 bonds,
            # so that particular pair is exempt; other contacts still count.
            excluded_pairs = {
                (chain_atom, incoming_atom)
                for chain_atom, chain_distance in chain_depth.items()
                for incoming_atom, incoming_distance in monomer_depth.items()
                if chain_distance + 1 + incoming_distance <= 3
            }
            score = clash_score(candidate_chain, candidate, excluded_pairs=excluded_pairs)
            if score < best_score:
                best_score, best_positions = score, positions.copy()
            # Zero is the lowest possible score; no later rotation can improve it.
            if best_score == 0:
                break
        if best_score == 0:
            break

    # Commit only the winning coordinates. connect_4_O_beta applies the actual
    # topology edits afterward; the edits above were only on scoring copies.
    for node, position in zip(nodes, best_positions):
        monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
    if best_score > 0:
        import warnings
        warnings.warn(
            "All 4-O-beta placements have close nonbonded contacts; "
            "using the least-overlapping candidate before optimization.",
            RuntimeWarning, stacklevel=2,
        )


def edit_beta_ether_topology(beta_graph, phenol_graph, beta_Cb, phenol_O4):
    """Apply the beta-side and O_4-side edits in place.

    Reduce C_a - C_b to order 1 and add O_a - H_Oa while retaining H_a.
    Seed the hydroxyl opposite the new C_b -> O_4 attachment direction.
    The first graph contains C_b; the second contains O_4. Template bonds are trusted.
    """
    # Restrict alpha-side edits to the same monomer as the selected beta carbon.
    monomer_id = beta_graph.nodes[beta_Cb]['monomer_id']
    beta_Ca = _find_attachment_atom(beta_graph, 'C_a', monomer_id)

    # Resolve the phenolic hydrogen within the selected O_4-side monomer.
    oxygen_monomer_id = phenol_graph.nodes[phenol_O4]['monomer_id']
    phenol_HO4 = _find_attachment_atom(phenol_graph, 'H_O4', oxygen_monomer_id)

    # Require the expected starting bond before changing the topology.
    if (
        not beta_graph.has_edge(beta_Ca, beta_Cb)
        or beta_graph.edges[beta_Ca, beta_Cb].get('bond_order') != 2
    ):
        raise ValueError("Expected a C_a--C_b double bond before beta-ether edits.")

    # Get coordinates for OH, which will be added to alpha carbon of the beta-side monomer
    beta_Oa = max(max(beta_graph.nodes), max(phenol_graph.nodes)) + 1
    beta_HOa = beta_Oa + 1
    monomer_type = beta_graph.nodes[beta_Ca]['monomer_type']
    beta_Ca_position = _coordinates(beta_graph, beta_Ca)
    # Keep H_a in place and point OH away from the O_4 side.
    hydroxyl_direction = (
        _coordinates(beta_graph, beta_Cb) - _coordinates(phenol_graph, phenol_O4)
    )
    direction_length = np.linalg.norm(hydroxyl_direction)
    if direction_length < 1e-10:
        raise ValueError("Cannot place hydroxyl: C_b and O_4 coordinates coincide.")
    hydroxyl_direction /= direction_length
    bond_distances = dictionaries.dictBondDistances()
    carbon_oxygen_distance = bond_distances[('C-O', 'alcohol')]
    oxygen_hydrogen_distance = bond_distances[('O-H', 'alcohol')]
    beta_Oa_position = beta_Ca_position + carbon_oxygen_distance * hydroxyl_direction
    beta_HOa_position = beta_Oa_position + oxygen_hydrogen_distance * hydroxyl_direction

    # Adjust bond order between alpha and beta carbons of the beta-side monomer
    beta_graph.edges[beta_Ca, beta_Cb]['bond_order'] = 1

    # Remove H_O4 from the O_4-side monomer
    phenol_graph.remove_node(phenol_HO4)

    # Add OH nodes and edges to the beta-side monomer
    for node, label, element, position in (
        (beta_Oa, 'O_a', 'O', beta_Oa_position),
        (beta_HOa, 'H_Oa', 'H', beta_HOa_position),
    ):
        beta_graph.add_node(
            node, index=node, element=element, atom_label=label,
            template_label=label, monomer_id=monomer_id,
            monomer_type=monomer_type,
            x=float(position[0]), y=float(position[1]), z=float(position[2]),
        )
    # Form the alpha hydroxyl group: C_a - O_a - H_Oa.
    beta_graph.add_edge(beta_Ca, beta_Oa, bond_order=1)
    beta_graph.add_edge(beta_Oa, beta_HOa, bond_order=1)
    for node, degree in beta_graph.degree():
        beta_graph.nodes[node]['degree'] = degree
    for node, degree in phenol_graph.degree():
        phenol_graph.nodes[node]['degree'] = degree


def edit_4_O_beta_topology(chain, monomer, chain_Cb, monomer_O4):
    """Add alpha OH on the chain and remove H_O4 from the incoming monomer."""
    edit_beta_ether_topology(
        beta_graph=chain, phenol_graph=monomer,
        beta_Cb=chain_Cb, phenol_O4=monomer_O4,
    )


def connect_beta_O_4(chain, monomer, chain_monomer_id):
    """Scaffold: chain O-4 connects to incoming monomer beta carbon.

    Find corresponding two atoms, place new monomer at the right position of the chain and
    add/remove edges.
    """

    if set(chain).intersection(monomer):
        raise ValueError("Chain and incoming monomer must have disjoint node IDs.")
    chain = chain.copy()
    monomer = monomer.copy()
    # The incoming graph represents one new monomer, with an identity not
    # already present in the chain. Node IDs and monomer IDs serve different roles.
    incoming_ids = {data['monomer_id'] for _, data in monomer.nodes(data=True)}
    if len(incoming_ids) != 1:
        raise ValueError("Incoming graph must contain exactly one monomer.")
    incoming_id = incoming_ids.pop()  # Extract the single ID from the set.

    # beta belongs to the preceding imcomming monomer.
    # O_4 belongs to the recipe monomer.
    # These variables hold node IDs, not atom data.
    chain_O4 = _find_attachment_atom(chain, 'O_4', chain_monomer_id)
    monomer_Cb = _find_attachment_atom(monomer, 'C_b', incoming_id)

    # Place new monomer at the correct position near the existing chain
    place_beta_O_4(chain, monomer, monomer_Cb, chain_O4)
    edit_beta_O_4_topology(chain, monomer, monomer_Cb, chain_O4)

    # Add nodes and edges from the incomming monomer to the chain
    result = chain.copy()
    result.add_nodes_from(monomer.nodes(data=True))
    result.add_edges_from(monomer.edges(data=True))
    # Add the new beta-O-4 bond connecting chain and new monomer
    result.add_edge(monomer_Cb, chain_O4, bond_order=1, linkage='beta-O-4')

    # update degree
    for node, degree in result.degree():
        result.nodes[node]['degree'] = degree

    return result


def place_beta_O_4(chain, monomer, monomer_Cb, chain_O4):
    """
    Place the incoming monomer's C_b above the chain's O_4.

    Position C_b one ether bond length from O_4, opposite C_4,
    giving C_b--O_4--C_4 an initial angle of 180 degrees.
    Rigidly rotate the incoming monomer so its ring normal is
    parallel to the existing O_4--C_4 bond.

    Try both ring-normal signs and 20-degree rotations about the
    new bond. Choose the least-overlapping candidate, including
    the incoming monomer's new alpha hydroxyl.
    """
    chain_id = chain.nodes[chain_O4]['monomer_id']
    incoming_id = monomer.nodes[monomer_Cb]['monomer_id']

    normal = ring_normal(monomer, incoming_id)

    # Get the C4-O bond of the "old" monomer
    chain_C4 = _find_attachment_atom(chain, 'C_4', chain_id)
    origin = _coordinates(chain, chain_O4)
    direction = _coordinates(chain, chain_C4) - origin
    length = np.linalg.norm(direction)

    direction /= length

    bond_length = dictionaries.dictBondDistances()[('C-O', 'ether')]
    target = origin - bond_length * direction # target position of C_b

    nodes = list(monomer)
    monomer_Cb_position = _coordinates(monomer, monomer_Cb)
    original = np.array([_coordinates(monomer, node) for node in nodes]) - monomer_Cb_position

    best_score = float('inf')
    best_positions = None

    for sign in (1, -1):
        source = sign * normal
        rotation = alignment_rotation(source, direction)

        aligned = rotation.apply(original)

        for angle in range(0, 360, 20):
            twist = Rotation.from_rotvec(direction * np.deg2rad(angle))
            positions = twist.apply(aligned) + target

            candidate = monomer.copy()
            for node, position in zip(nodes, positions):
                candidate.nodes[node].update(
                    zip(('x', 'y', 'z'), map(float, position))
                )

            candidate_chain = chain.copy()
            edit_beta_O_4_topology(
                candidate_chain, candidate, monomer_Cb, chain_O4
            )

            # The chain attachment is O_4; the incoming attachment is C_b.
            chain_depth = nx.single_source_shortest_path_length(candidate_chain, chain_O4, cutoff=2)
            monomer_depth = nx.single_source_shortest_path_length(candidate, monomer_Cb, cutoff=2)
            excluded_pairs = {
                (chain_node, incoming_node)
                for chain_node, chain_distance in chain_depth.items()
                for incoming_node, incoming_distance in monomer_depth.items()
                if chain_distance + 1 + incoming_distance <= 3
            }

            score = clash_score(
                candidate_chain, candidate, excluded_pairs=excluded_pairs
            )
            if score < best_score:
                best_score = score
                best_positions = positions.copy()

            if best_score == 0:
                break
        if best_score == 0:
            break

    for node, position in zip(nodes, best_positions):
        monomer.nodes[node].update(
            zip(('x', 'y', 'z'), map(float, position))
        )

    if best_score > 0:
        import warnings
        warnings.warn(
            "All beta-O-4 placements have close nonbonded contacts; "
            "using the least-overlapping candidate before optimization.",
            RuntimeWarning, stacklevel=2,
        )


def edit_beta_O_4_topology(chain, monomer, monomer_Cb, chain_O4):
    """Add alpha OH on the incoming monomer and remove H_O4 from the chain."""
    edit_beta_ether_topology(
        beta_graph=monomer, phenol_graph=chain,
        beta_Cb=monomer_Cb, phenol_O4=chain_O4,
    )
