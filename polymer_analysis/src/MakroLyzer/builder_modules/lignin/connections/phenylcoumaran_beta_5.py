"""
Phenylcoumaran beta-5 and reverse 5-beta connectors, topology edits and placement.
"""

import numpy as np
from scipy.spatial.transform import Rotation
import networkx as nx
from MakroLyzer.builder_modules.lignin.helpers import (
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


def connect_phenylcoumaran_beta_5(chain, monomer, chain_monomer_id, *, place=True):
    """
    scaffold:
    - chain_C5 -- monomer_Cb.
    - chain_O4 -- monomer_Ca.

    Find corresponding atoms, place new monomer at the right position of the chain and
    add/remove edges.
    Set place=False to apply the complete chemical edits without coordinates
    or geometry optimization. Inputs are copied before editing.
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
    if any(data['monomer_id'] == incoming_id for _, data in chain.nodes(data=True)):
        raise ValueError("Incoming monomer ID must not already occur in the chain.")

    # Incoming monomer: C_a, C_b; chain monomer: C_5, O_4.
    # These variables hold node IDs, not atom data.
    monomer_Ca = _find_attachment_atom(monomer, 'C_a', incoming_id)
    monomer_Cb = _find_attachment_atom(monomer, 'C_b', incoming_id)
    chain_C5 = _find_attachment_atom(chain, 'C_5', chain_monomer_id)
    chain_O4 = _find_attachment_atom(chain, 'O_4', chain_monomer_id)

    # Reject consumed sites before the placement routine bends any groups.
    _validate_phenylcoumaran_sites(monomer, chain, monomer_Ca, monomer_Cb, chain_C5)

    # Place new monomer at the correct position near the existing chain
    if place:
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
    - Align ring planes; project monomer_Ca--monomer_Cb into the common plane.
    - Straighten monomer_Ca--monomer_Cb--monomer_Cg, carrying the gamma group.
    - Align monomer_Ca->monomer_Cb with chain_C4->chain_C5.
    - Separate their projected midpoints outward by 1.3 times the chain C4--C5 length.
    - Compare both incoming ring faces and keep the least-clashing seed.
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


def _validate_phenylcoumaran_sites(beta_graph, phenol_graph, beta_Ca, beta_Cb, phenol_C5):
    """
    Check the selected beta and ring sites without modifying either graph.

    Return the ring participant's C5 and phenolic hydrogens to remove.
    The chemical roles are independent of which graph is the existing chain.
    """
    if (
        not beta_graph.has_edge(beta_Ca, beta_Cb)
        or beta_graph.edges[beta_Ca, beta_Cb].get('bond_order') != 2
    ):
        raise ValueError("Phenylcoumaran requires a C_a--C_b double bond on the beta participant.")

    phenol_id = phenol_graph.nodes[phenol_C5]['monomer_id']
    if phenol_graph.nodes[phenol_C5]['monomer_type'] == 'S':
        raise ValueError("Phenylcoumaran requires H or G at C5; S has no free 5 position.")
    phenol_C4 = _find_attachment_atom(phenol_graph, 'C_4', phenol_id)
    phenol_O4 = _find_attachment_atom(phenol_graph, 'O_4', phenol_id)
    try:
        phenol_H5 = _find_attachment_atom(phenol_graph, 'H_5', phenol_id)
        phenol_HO4 = _find_attachment_atom(phenol_graph, 'H_O4', phenol_id)
    except ValueError as error:
        raise ValueError("Phenylcoumaran requires free C5-H and phenolic O4-H sites.") from error

    # Labels alone do not establish that the hydrogen is still attached or
    # that O4 is a free phenol rather than an ether or altered carbonyl.
    if (not phenol_graph.has_edge(phenol_C5, phenol_H5)
            or phenol_graph.edges[phenol_C5, phenol_H5].get('bond_order') != 1
            or phenol_graph.degree(phenol_C5) != 3
            or set(phenol_graph[phenol_O4]) != {phenol_C4, phenol_HO4}
            or phenol_graph.edges[phenol_C4, phenol_O4].get('bond_order') != 1
            or phenol_graph.edges[phenol_O4, phenol_HO4].get('bond_order') != 1):
        raise ValueError("Phenylcoumaran requires free C5-H and phenolic O4-H sites.")
    return phenol_H5, phenol_HO4


def edit_phenylcoumaran_topology(beta_graph, phenol_graph, beta_Ca, beta_Cb, phenol_C5):
    """
    beta_graph: reduce beta_Ca--beta_Cb to single.
    phenol_graph: remove phenol_H5 and phenol_HO4; retain phenol_O4.
    Validate both selected participants before editing either graph in place.
    """
    phenol_H5, phenol_HO4 = _validate_phenylcoumaran_sites(
        beta_graph, phenol_graph, beta_Ca, beta_Cb, phenol_C5,
    )
    beta_graph.edges[beta_Ca, beta_Cb]['bond_order'] = 1
    phenol_graph.remove_nodes_from((phenol_H5, phenol_HO4))
    for graph in (beta_graph, phenol_graph):
        for node, degree in graph.degree():
            graph.nodes[node]['degree'] = degree


def edit_phenylcoumaran_beta_5_topology(chain, monomer, chain_C5, monomer_Ca, monomer_Cb):
    """
    chain: remove chain_H5 and chain_HO4; retain chain_O4.
    monomer: reduce monomer_Ca--monomer_Cb to single.
    """
    edit_phenylcoumaran_topology(
        beta_graph=monomer, phenol_graph=chain,
        beta_Ca=monomer_Ca, beta_Cb=monomer_Cb, phenol_C5=chain_C5,
    )

#-----------------------------------------------------------------------------------------

def connect_phenylcoumaran_5_beta(chain, monomer, chain_monomer_id, *, place=True):
    """
    scaffold:
    - chain_Cb -- monomer_C5.
    - chain_Ca -- monomer_O4.

    Find corresponding atoms, place new monomer at the right position of the chain and
    add/remove edges.
    Set place=False to apply the complete chemical edits without coordinates
    or geometry optimization. Inputs are copied before editing.
    """
    if set(chain).intersection(monomer):
        raise ValueError("Chain and incoming monomer must have disjoint node IDs.")
    chain, monomer = chain.copy(), monomer.copy()
    incoming_ids = {data['monomer_id'] for _, data in monomer.nodes(data=True)}
    if len(incoming_ids) != 1:
        raise ValueError("Incoming graph must contain exactly one monomer.")
    incoming_id = incoming_ids.pop()
    if any(data['monomer_id'] == incoming_id for _, data in chain.nodes(data=True)):
        raise ValueError("Incoming monomer ID must not already occur in the chain.")

    chain_Ca = _find_attachment_atom(chain, 'C_a', chain_monomer_id)
    chain_Cb = _find_attachment_atom(chain, 'C_b', chain_monomer_id)
    monomer_C5 = _find_attachment_atom(monomer, 'C_5', incoming_id)
    monomer_O4 = _find_attachment_atom(monomer, 'O_4', incoming_id)
    _validate_phenylcoumaran_sites(chain, monomer, chain_Ca, chain_Cb, monomer_C5)

    if place:
        place_phenylcoumaran_5_beta(chain, monomer, chain_Ca, chain_Cb, monomer_C5, monomer_O4)
    edit_phenylcoumaran_5_beta_topology(chain, monomer, chain_Ca, chain_Cb, monomer_C5)
    result = chain.copy()
    result.add_nodes_from(monomer.nodes(data=True))
    result.add_edges_from(monomer.edges(data=True))
    # Growth direction changes the participants, not the chemical motif label.
    result.add_edge(chain_Cb, monomer_C5, bond_order=1, linkage='phenylcoumaran-beta-5')
    result.add_edge(chain_Ca, monomer_O4, bond_order=1, linkage='phenylcoumaran-beta-5')
    for node, degree in result.degree():
        result.nodes[node]['degree'] = degree
    return result


def place_phenylcoumaran_5_beta(chain, monomer, chain_Ca, chain_Cb, monomer_C5, monomer_O4):
    """
    - Straighten chains Ca--Cb--Cg
    - Align ring planes of chain and monomer, by aligning normal vectors
    - Place monomer's C5-C4 parallel to chains Cb-Ca
    - Separate their projected midpoints outward by 1.3 times the chain C4--C5 length.
    - Compare both incoming ring faces and keep the least-clashing seed.
    """

    chain_id = chain.nodes[chain_Cb]['monomer_id']
    monomer_id = monomer.nodes[monomer_C5]['monomer_id']
    chain_Cg = _find_attachment_atom(chain, 'C_g', chain_id)
    chain_C4 = _find_attachment_atom(chain, 'C_4', chain_id)
    chain_C5 = _find_attachment_atom(chain, 'C_5', chain_id)
    monomer_C4 = _find_attachment_atom(monomer, 'C_4', monomer_id)
    normal = ring_normal(chain, chain_id)

    # 1. Bend only the selected beta-side group into the existing ring plane.
    # Carry every attached atom with its group so existing bond lengths stay
    # unchanged. The chain ring, alpha carbon and upstream units stay fixed.
    chain_Ca_position = _coordinates(chain, chain_Ca)
    direction = _coordinates(chain, chain_Cb) - chain_Ca_position
    in_plane = direction - np.dot(direction, normal) * normal
    rotate_nodes(
        chain, branch_nodes(chain, chain_Ca, chain_Cb),
        alignment_rotation(direction, in_plane), chain_Ca_position,
    )
    chain_Cb_position = _coordinates(chain, chain_Cb)
    direction = chain_Cb_position - chain_Ca_position
    rotate_nodes(
        chain, branch_nodes(chain, chain_Cb, chain_Cg),
        alignment_rotation(_coordinates(chain, chain_Cg) - chain_Cb_position, direction),
        chain_Cb_position,
    )

    # 2. Rotate the incoming monomer onto the chain's ring plane. All global
    # alignment, translation and face trials act on the incoming graph only.
    rotate_nodes(
        monomer, list(monomer),
        alignment_rotation(ring_normal(monomer, monomer_id), normal),
        ring_center(monomer, monomer_id),
    )

    # 3. Align C4->C5 with Ca->Cb (equivalently C5->C4 with Cb->Ca).
    # Compare projections because the template rings need not be exactly flat.
    edge = _coordinates(monomer, monomer_C5) - _coordinates(monomer, monomer_C4)
    source = unit_vector(edge - np.dot(edge, normal) * normal)
    along = unit_vector(direction)
    angle = np.arctan2(np.dot(normal, np.cross(source, along)), np.dot(source, along))
    rotate_nodes(
        monomer, list(monomer), Rotation.from_rotvec(angle * normal),
        _coordinates(monomer, monomer_C5),
    )

    # 4. Match the projected edge midpoints with an outward in-plane offset.
    # Use the chain C4--C5 length for the 1.3 scale, as in the placement recipe;
    # this sets the midpoint separation, not either new bond length directly.
    chain_center = ring_center(chain, chain_id)
    monomer_center = ring_center(monomer, monomer_id)
    target = (chain_Ca_position + chain_Cb_position) / 2
    target -= np.dot(target - chain_center, normal) * normal
    anchor = (_coordinates(monomer, monomer_C4) + _coordinates(monomer, monomer_C5)) / 2
    anchor -= np.dot(anchor - monomer_center, normal) * normal
    outward = unit_vector(np.cross(normal, along))
    if np.dot(outward, target - chain_center) < 0:
        outward = -outward
    offset = 1.3 * np.linalg.norm(_coordinates(chain, chain_C5) - _coordinates(chain, chain_C4))
    shift = target + offset * outward - anchor
    for node in monomer:
        position = _coordinates(monomer, node) + shift
        monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))

    # 5. Score only product atoms on temporary copies. Include both new bonds
    # when exempting the close contacts expected within three graph bonds.
    scoring_chain, scoring_monomer = chain.copy(), monomer.copy()
    edit_phenylcoumaran_5_beta_topology(
        scoring_chain, scoring_monomer, chain_Ca, chain_Cb, monomer_C5,
    )
    joined = nx.compose(scoring_chain, scoring_monomer)
    joined.add_edge(chain_Cb, monomer_C5, bond_order=1)
    joined.add_edge(chain_Ca, monomer_O4, bond_order=1)
    excluded_pairs = {
        (fixed, moving)
        for fixed in scoring_chain
        for moving in nx.single_source_shortest_path_length(joined, fixed, cutoff=3)
        if moving in scoring_monomer
    }
    nodes = list(monomer)
    original = np.array([_coordinates(monomer, node) for node in nodes])
    # A half-turn about the incoming C4--C5 edge presents its other ring face
    # while keeping the aligned edge in place. Correct only its plane height
    # for the small out-of-plane deviations in the starting template.
    pivot = _coordinates(monomer, monomer_C4)
    axis = unit_vector(_coordinates(monomer, monomer_C5) - pivot)
    flip = Rotation.from_rotvec(np.pi * axis)
    flipped = flip.apply(original - pivot) + pivot
    flipped_center = flip.apply(ring_center(monomer, monomer_id) - pivot) + pivot
    flipped -= np.dot(flipped_center - chain_center, normal) * normal
    best_score, best_positions = float('inf'), original
    for positions in (original, flipped):
        candidate = scoring_monomer.copy()
        for node, position in zip(nodes, positions):
            if node in candidate:
                candidate.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
        score = clash_score(scoring_chain, candidate, excluded_pairs=excluded_pairs)
        if score < best_score:
            best_score, best_positions = score, positions
    for node, position in zip(nodes, best_positions):
        monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))


def edit_phenylcoumaran_5_beta_topology(chain, monomer, chain_Ca, chain_Cb, monomer_C5):
    """
    chain: reduce chain_Ca--chain_Cb to single.
    monomer: remove monomer_H5 and monomer_HO4; retain monomer_O4.
    """
    edit_phenylcoumaran_topology(
        beta_graph=chain, phenol_graph=monomer,
        beta_Ca=chain_Ca, beta_Cb=chain_Cb, phenol_C5=monomer_C5,
    )
