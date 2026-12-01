"""Phenylcoumaran beta-5 connector, topology edits and placement."""

import numpy as np
from scipy.spatial.transform import Rotation
import networkx as nx
from MakroLyzer.builder_modules.ligninHelpers import (
    _coordinates,
    _find_attachment_atom,
    alignment_rotation,
    branch_nodes,
    clash_score,
    ring_center,
    ring_normal,
    rotate_nodes,
    unit_vector,
)


def connect_phenylcoumaran_beta_5(chain, monomer, chain_monomer_id):
    """Scaffold: chain C5 connects to incoming monomer beta carbon.
                 chains C4 and incoming monomer C_a form an ether.
                 -> We keep the chain monomers O4 for the ether.

    Find corresponding atoms, place new monomer at the right position of the chain and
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

    # imcomming monomer : C_a, C_5
    # chain monomer : C_5, O_C4
    # These variables hold node IDs, not atom data.
    monomer_Ca = _find_attachment_atom(monomer, 'C_a', incoming_id)
    monomer_Cb = _find_attachment_atom(monomer, 'C_b', incoming_id)
    chain_C5 = _find_attachment_atom(chain, 'C_5', chain_monomer_id)
    chain_O4 = _find_attachment_atom(chain, 'O_4', chain_monomer_id)

    # Place new monomer at the correct position near the existing chain
    place_phenylcoumaran_beta_5(chain, monomer, chain_C5, chain_O4, monomer_Ca, monomer_Cb)
    edit_phenylcoumaran_beta_5_topology(chain, monomer, chain_C5, monomer_Ca, monomer_Cb)

    # Add nodes and edges from the incomming monomer to the chain
    result = chain.copy()
    result.add_nodes_from(monomer.nodes(data=True))
    result.add_edges_from(monomer.edges(data=True))
    # Add the two new bonds connecting chain and new monomer
    result.add_edge(monomer_Cb, chain_C5, bond_order=1, linkage='phenylcoumaran-beta-5')
    result.add_edge(monomer_Ca, chain_O4, bond_order=1, linkage='phenylcoumaran-beta-5')

    # update degree
    for node, degree in result.degree():
        result.nodes[node]['degree'] = degree

    return result


def place_phenylcoumaran_beta_5(chain, monomer, chain_C5, chain_O4, monomer_Ca, monomer_Cb):
    """
    Place incomming monomer in the same layer as the chain monomer.
    This is done by adjusting the ring normal of the incomming monomer such, that is is parallel
    to the one of the chain monomer.

    Make C_b-C_g bond of the incomming monomer parallel to its C_a-Cb bond to avoid clashes.
    Align the C_a-C_b bond of the incomming monomer parallel to C_4-C_5 bond of the chain monomer
    with a distance of 1.3*C-C bond lenth.
    Compare both ring-normal signs and retain the less-clashing orientation.
    """
    # get monomer IDs
    monomer_id = monomer.nodes[monomer_Cb]['monomer_id']
    chain_id = chain.nodes[chain_C5]['monomer_id']
    # get chain - C_4 and monomer C_g
    chain_C4 = _find_attachment_atom(chain, 'C_4', chain_id)
    monomer_Cg = _find_attachment_atom(monomer, 'C_g', monomer_id)

    # 1. Rotate the incoming ring normal onto the chain ring normal.
    normal = ring_normal(chain, chain_id)
    incoming_normal = ring_normal(monomer, monomer_id)
    rotate_nodes(
        monomer, list(monomer),
        alignment_rotation(incoming_normal, normal),
        ring_center(monomer, monomer_id),
    )

    # Keep the attachment bond in that plane. Templates can have a small
    # out-of-plane component; bend only the beta-side group to remove it.
    monomer_Ca_position = _coordinates(monomer, monomer_Ca)
    direction = _coordinates(monomer, monomer_Cb) - monomer_Ca_position
    in_plane = direction - np.dot(direction, normal) * normal
    rotate_nodes(
        monomer, branch_nodes(monomer, monomer_Ca, monomer_Cb),
        alignment_rotation(direction, in_plane), monomer_Ca_position,
    )

    # 2. Point C_b->C_g along C_a->C_b, keeping the gamma group rigid.
    # This deliberately changes the C_a--C_b--C_g angle to 180 degrees.
    monomer_Cb_position = _coordinates(monomer, monomer_Cb)
    direction = monomer_Cb_position - monomer_Ca_position
    rotate_nodes(
        monomer, branch_nodes(monomer, monomer_Cb, monomer_Cg),
        alignment_rotation(_coordinates(monomer, monomer_Cg) - monomer_Cb_position, direction), monomer_Cb_position,
    )

    # 3. Rotate within the common ring plane to align C_a->C_b with C_4->C_5.
    chain_C4_position = _coordinates(chain, chain_C4)
    chain_C5_position = _coordinates(chain, chain_C5)
    edge = chain_C5_position - chain_C4_position
    edge_in_plane = unit_vector(edge - np.dot(edge, normal) * normal)
    direction = unit_vector(direction)
    angle = np.arctan2(np.dot(normal, np.cross(direction, edge_in_plane)),
                       np.dot(direction, edge_in_plane))
    rotate_nodes(monomer, list(monomer), Rotation.from_rotvec(angle * normal), monomer_Ca_position)

    # Translate outside the C_4--C_5 edge at 1.3 times its C--C length.
    # The ring normals are already aligned, so both planes share this normal.
    # Their centers locate each plane along that normal (its "height").
    incoming_center = ring_center(monomer, monomer_id)
    chain_center = ring_center(chain, chain_id)

    # Start halfway between the incoming attachment atoms C_a and C_b.
    midpoint = (_coordinates(monomer, monomer_Ca) + _coordinates(monomer, monomer_Cb)) / 2
    # dot(midpoint - center, normal) is the signed height above the ring plane.
    # Subtract that height along the unit normal to project onto the plane.
    # This projected midpoint is the incoming reference point we will move.
    anchor = midpoint - np.dot(midpoint - incoming_center, normal) * normal

    # Likewise, project the chain's C_4--C_5 midpoint onto its ring plane.
    # Both reference points now lie in their respective ring planes, so moving
    # anchor onto a point in the chain plane makes the parallel planes coincide.
    target = (chain_C4_position + chain_C5_position) / 2
    target -= np.dot(target - chain_center, normal) * normal

    # Crossing the plane normal with the edge direction gives a direction
    # within the plane, perpendicular to C_4--C_5. Normalize it to unit length.
    outward = unit_vector(np.cross(normal, edge_in_plane))
    # There are two perpendicular directions. Choose the one pointing away
    # from the chain ring center toward the edge, rather than into the ring.
    if np.dot(outward, target - chain_center) < 0:
        outward = -outward

    # The desired anchor position is beyond the edge by 1.3 * its bond length.
    # Destination minus current anchor gives the required translation vector.
    # This offset sets the separation of the projected bond midpoints; it does
    # not set either of the two new attachment bond lengths directly.
    shift = target + 1.3 * np.linalg.norm(edge) * outward - anchor
    # Apply the same shift to every incoming atom: internal geometry and
    # orientation stay unchanged, and the existing chain stays fixed.
    for node in monomer:
        position = _coordinates(monomer, node) + shift
        monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))

    # Score the product atoms using copies; remove hydrogens only on these copies.
    scoring_chain = chain.copy()
    scoring_monomer = monomer.copy()
    edit_phenylcoumaran_beta_5_topology(scoring_chain, scoring_monomer, chain_C5, monomer_Ca, monomer_Cb)
    # Include both new bonds when calculating graph distances.
    joined = nx.compose(scoring_chain, scoring_monomer)
    joined.add_edge(monomer_Cb, chain_C5, bond_order=1)
    joined.add_edge(monomer_Ca, chain_O4, bond_order=1)
    # Skip cross-monomer pairs within three bonds: their proximity is expected.
    excluded_pairs = {
        (fixed, moving)
        for fixed in scoring_chain
        for moving in nx.single_source_shortest_path_length(joined, fixed, cutoff=3)
        if moving in scoring_monomer
    }
    # Preserve the current orientation as the first candidate.
    nodes = list(monomer)
    original = np.array([_coordinates(monomer, node) for node in nodes])
    # Flip the incoming ring to the other side of the C_a--C_b axis.
    pivot = _coordinates(monomer, monomer_Ca)
    axis = unit_vector(_coordinates(monomer, monomer_Cb) - pivot)
    flipped = Rotation.from_rotvec(np.pi * axis).apply(original - pivot) + pivot
    # Small template deviations can put the axis slightly above the ring
    # plane. Restore the common plane height after flipping.
    flipped_center = Rotation.from_rotvec(np.pi * axis).apply(
        ring_center(monomer, monomer_id) - pivot
    ) + pivot
    flipped -= np.dot(flipped_center - chain_center, normal) * normal
    # Compare both orientations and keep the one with less nonbonded overlap.
    best_score = float('inf')
    best_positions = original
    for positions in (original, flipped):
        candidate = scoring_monomer.copy()
        for node, position in zip(nodes, positions):
            candidate.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
        score = clash_score(scoring_chain, candidate, excluded_pairs=excluded_pairs)
        if score < best_score:
            best_score, best_positions = score, positions
    # Commit only the winning coordinates; actual topology edits happen later.
    for node, position in zip(nodes, best_positions):
        monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))


def edit_phenylcoumaran_beta_5_topology(chain, monomer, chain_C5, monomer_Ca, monomer_Cb):
    """
    incoming monomer: reduce C_a - C_b bond order
    chain: remove H5 (H or G), remove H_O4
    """
    # get monomer IDs
    monomer_id = monomer.nodes[monomer_Cb]['monomer_id']
    chain_monomer_id = chain.nodes[chain_C5]['monomer_id']

    ### incoming monomer ###
    # C_a-C_b bond order
    if (
        not monomer.has_edge(monomer_Ca, monomer_Cb)
        or monomer.edges[monomer_Ca, monomer_Cb].get('bond_order') != 2
    ):
        raise ValueError("Expected a C_a--C_b double bond before beta-ether edits.")
    monomer.edges[monomer_Ca, monomer_Cb]['bond_order'] = 1

    ### chain monomer ###
    # remove H5
    chain_H5 = _find_attachment_atom(chain, 'H_5', chain_monomer_id)
    chain.remove_node(chain_H5)
    # H_O4
    chain_HO4 = _find_attachment_atom(chain, 'H_O4', chain_monomer_id)
    chain.remove_node(chain_HO4)

    for node, degree in chain.degree():
        chain.nodes[node]['degree'] = degree
    for node, degree in monomer.degree():
        monomer.nodes[node]['degree'] = degree
