"""Resinol beta-beta connector, topology edits and placement."""

import numpy as np
import networkx as nx
from MakroLyzer import dictionaries
from MakroLyzer.builder_modules import globalHelpers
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


def connect_resinol_beta_beta(chain, monomer, chain_monomer_id, *, max_iterations=1500):
    """Scaffold: chain C_b connects to incoming monomer C_b.
                 chains O_g connects to incoming monomer C_a.
                 Incoming monomers O_g connects to chains C_a.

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

    # imcomming monomer : C_b, C_a, O_g
    # chain monomer : C_b, C_a, O_g
    # These variables hold node IDs, not atom data.
    monomer_Ca = _find_attachment_atom(monomer, 'C_a', incoming_id)
    monomer_Cb = _find_attachment_atom(monomer, 'C_b', incoming_id)
    monomer_Og = _find_attachment_atom(monomer, 'O_g', incoming_id)
    chain_Ca = _find_attachment_atom(chain, 'C_a', chain_monomer_id)
    chain_Cb = _find_attachment_atom(chain, 'C_b', chain_monomer_id)
    chain_Og = _find_attachment_atom(chain, 'O_g', chain_monomer_id)

    # Place new monomer at the correct position near the existing chain
    place_resinol_beta_beta(chain, monomer, chain_Ca, chain_Cb, chain_Og, monomer_Ca, monomer_Cb, monomer_Og,
                    max_iterations=max_iterations)
    edit_resinol_beta_beta_topology(chain, monomer, chain_Ca, chain_Cb, monomer_Ca, monomer_Cb)

    # Add nodes and edges from the incomming monomer to the chain
    result = chain.copy()
    result.add_nodes_from(monomer.nodes(data=True))
    result.add_edges_from(monomer.edges(data=True))
    # Add the three new bonds connecting chain and new monomer
    result.add_edge(monomer_Cb, chain_Cb, bond_order=1, linkage='resinol-beta-beta')
    result.add_edge(monomer_Ca, chain_Og, bond_order=1, linkage='resinol-beta-beta')
    result.add_edge(chain_Ca, monomer_Og, bond_order=1, linkage='resinol-beta-beta')

    # update degree
    for node, degree in result.degree():
        result.nodes[node]['degree'] = degree

    return result


def place_resinol_beta_beta(chain, monomer, chain_Ca, chain_Cb, chain_Og, monomer_Ca, monomer_Cb, monomer_Og,
                    *, max_iterations=1500):
    """
    Place incoming monomer in the same layer as the chain monomer, similar to phenylcoumaran-beta-5.
    Make C_1-C_3 vactors of incoming and chain monomer parallel.
    Make C_a-C_b-C_g linear and parallel to C_1-C_3, in the ring layer. -> For incoming monomer and
    chain monomer individually.
    Make C_b's lay on one line perpendicular to C1-C3 vectors with a distance of C-C "single" to each other.
    Rank eight orientations by relaxed product energy (two UFF passes per trial).
    Commit the starting coordinates of the winning trial; relaxation copies
    do not change the requested initial alignment.
    """
    # Select the two monomers and use the existing ring normal as reference.
    chain_id = chain.nodes[chain_Ca]['monomer_id']
    monomer_id = monomer.nodes[monomer_Ca]['monomer_id']
    normal = ring_normal(chain, chain_id)

    def ring_direction(graph, identity, ring_axis):
        unit_C1_position = _coordinates(graph, _find_attachment_atom(graph, 'C_1', identity))
        unit_C3_position = _coordinates(graph, _find_attachment_atom(graph, 'C_3', identity))
        # Project C_1->C_3 onto the fitted ring plane: real templates can
        # deviate slightly from a perfectly flat ring. Keep only its direction.
        direction = unit_C3_position - unit_C1_position
        return unit_vector(direction - np.dot(direction, ring_axis) * ring_axis)

    def straighten(graph, identity, unit_Ca, unit_Cb, direction):
        # Bend the complete downstream groups, retaining their bond lengths.
        # Moving only C_b or C_g would leave their hydrogens behind.
        unit_Cg = _find_attachment_atom(graph, 'C_g', identity)
        origin = _coordinates(graph, unit_Ca)
        # Parallel includes opposite directions: point away from this ring.
        if np.dot(direction, origin - ring_center(graph, identity)) < 0:
            direction = -direction
        # Pivot at C_a and rotate the complete beta-side group onto the axis.
        rotate_nodes(graph, branch_nodes(graph, unit_Ca, unit_Cb),
                     alignment_rotation(_coordinates(graph, unit_Cb) - origin, direction), origin)
        # Pivot at the new C_b position and align the gamma-side group too.
        # C_a->C_b and C_b->C_g now point along the same line.
        origin = _coordinates(graph, unit_Cb)
        rotate_nodes(graph, branch_nodes(graph, unit_Cb, unit_Cg),
                     alignment_rotation(_coordinates(graph, unit_Cg) - origin, direction), origin)

    # 3: make C_a--C_b--C_g linear and parallel to C_1--C_3
    # for both monomers. Do this locally before aligning the two rings.
    # Straighten each side chain along its own ring's projected C_1->C_3 axis.
    along = ring_direction(chain, chain_id, normal)
    straighten(chain, chain_id, chain_Ca, chain_Cb, along)
    incoming_normal = ring_normal(monomer, monomer_id)
    incoming_along = ring_direction(monomer, monomer_id, incoming_normal)
    straighten(monomer, monomer_id, monomer_Ca, monomer_Cb, incoming_along)

    # Preparation of steps 1 and 2: each frame contains an in-plane axis,
    # its perpendicular in-plane axis, and the ring normal. Matching frames
    # therefore aligns both the ring planes and the C_1--C_3 directions.
    source_frame = np.column_stack((incoming_along,
                                    np.cross(incoming_normal, incoming_along), incoming_normal))
    nodes = list(monomer)
    # Put incoming C_b at the origin so trial rotations leave it fixed.
    monomer_Cb_position = _coordinates(monomer, monomer_Cb)
    original = np.array([_coordinates(monomer, node) for node in nodes]) - monomer_Cb_position
    chain_Cb_position = _coordinates(chain, chain_Cb)
    # 4 direction: within the ring plane, perpendicular to C_1--C_3.
    across = unit_vector(np.cross(normal, along))
    distances = dictionaries.dictBondDistances()
    cc_length = distances[('C-C', 'single')]

    # Use the product topology for exemptions through any of the three bonds.
    # Remove both H_Og atoms and reduce the double bonds on temporary copies.
    scoring_chain, scoring_monomer = chain.copy(), monomer.copy()
    edit_resinol_beta_beta_topology(scoring_chain, scoring_monomer,
                            chain_Ca, chain_Cb, monomer_Ca, monomer_Cb)
    joined = nx.compose(scoring_chain, scoring_monomer)
    for left, right in ((chain_Cb, monomer_Cb), (chain_Og, monomer_Ca),
                        (chain_Ca, monomer_Og)):
        joined.add_edge(left, right, bond_order=1)
    # Pairs separated by up to three bonds are intentionally close; skip
    # them in the nonbonded clash score, including paths through ether bonds.
    excluded_pairs = {
        (fixed, moving)
        for fixed in scoring_chain
        for moving in nx.single_source_shortest_path_length(joined, fixed, cutoff=3)
        if moving in scoring_monomer
    }
    best_score, best_positions = float('inf'), None
    trials = []
    # Parallel axes may point in either direction. Test both, both normal
    # signs, and both sides of the beta atom to avoid overlapping the rings.
    for direction_sign in (1, -1):
        for normal_sign in (1, -1):
            target_along, target_normal = direction_sign * along, normal_sign * normal
            target_frame = np.column_stack((target_along,
                                            np.cross(target_normal, target_along), target_normal))
            # Protocol steps 1 and 2: rotate the entire incoming monomer.
            # Normals and C_1--C_3 axes become parallel (either sign is allowed).
            rotated = original @ (target_frame @ source_frame.T).T
            for side in (1, -1):
                # Protocol step 4: put incoming C_b one single C--C length
                # from chain C_b along the perpendicular in-plane direction.
                # This brings the ring layers together; small template heights
                # above their fitted planes can leave a slight plane offset.
                positions = rotated + chain_Cb_position + side * cc_length * across
                candidate = scoring_monomer.copy()
                for node, position in zip(nodes, positions):
                    if node not in candidate:  # H_Og is absent from the product.
                        continue
                    candidate.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
                # Clash scoring cannot assess strained bonded contacts, which
                # are excluded above. Keep its ranking, then compare the actual
                # relaxed products rather than tuning arbitrary closure weights.
                score = clash_score(scoring_chain, candidate, excluded_pairs=excluded_pairs)
                trials.append((score, positions.copy(), candidate))

    # Additional selection after the protocol: compare all eight complete
    # product geometries, because a clash score omits bonded strain.
    # Evaluate both normal signs even when one has a slightly worse clash score.
    # A short ether closure can otherwise trap UFF in a distorted local minimum.
    for _, positions, candidate in sorted(trials, key=lambda trial: trial[0]):
        product = nx.compose(scoring_chain, candidate)
        for left, right in ((chain_Cb, monomer_Cb), (chain_Og, monomer_Ca),
                            (chain_Ca, monomer_Og)):
            product.add_edge(left, right, bond_order=1)
        relaxed = globalHelpers.optimize_structure(product, max_iterations=max_iterations)
        # A second relaxation can escape a stalled first pass. Compare the
        # lower energy of the two passes for this candidate.
        retried = globalHelpers.optimize_structure(relaxed, max_iterations=max_iterations)
        score = min(relaxed.graph['uff_optimization']['final_energy'],
                    retried.graph['uff_optimization']['final_energy'])
        if score < best_score:
            # Commit the initial placement, preserving the requested straight
            # side chains. The builder performs its normal optimization later.
            best_score, best_positions = score, positions
    # Write back the winning initial placement, not the relaxed trial geometry.
    for node, position in zip(nodes, best_positions):
        monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))


def edit_resinol_beta_beta_topology(chain, monomer, chain_Ca, chain_Cb, monomer_Ca, monomer_Cb):
    """
    incoming monomer: reduce C_a - C_b bond order, remove H_Og
    chain monomer: : reduce C_a - C_b bond order, remove H_Og
    """
    # get monomer IDs
    monomer_id = monomer.nodes[monomer_Ca]['monomer_id']
    chain_monomer_id = chain.nodes[chain_Ca]['monomer_id']

    ### incoming monomer ###
    # C_a-C_b bond order
    if (
        not monomer.has_edge(monomer_Ca, monomer_Cb)
        or monomer.edges[monomer_Ca, monomer_Cb].get('bond_order') != 2
    ):
        raise ValueError("Expected a C_a--C_b double bond before beta-ether edits.")
    monomer.edges[monomer_Ca, monomer_Cb]['bond_order'] = 1
    # remove H_Og
    monomer_HOg = _find_attachment_atom(monomer, 'H_Og', monomer_id)
    monomer.remove_node(monomer_HOg)

    ### chain monomer ###
    # C_a-C_b bond order
    if (
        not chain.has_edge(chain_Ca, chain_Cb)
        or chain.edges[chain_Ca, chain_Cb].get('bond_order') != 2
    ):
        raise ValueError("Expected a C_a--C_b double bond before beta-ether edits.")
    chain.edges[chain_Ca, chain_Cb]['bond_order'] = 1
    # remove H_Og
    chain_HOg = _find_attachment_atom(chain, 'H_Og', chain_monomer_id)
    chain.remove_node(chain_HOg)

    for node, degree in chain.degree():
        chain.nodes[node]['degree'] = degree
    for node, degree in monomer.degree():
        monomer.nodes[node]['degree'] = degree
