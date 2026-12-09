"""
Beta-O-4 and reverse 4-O-beta connectors, topology edits and placement.
"""

import numpy as np
from scipy.spatial.transform import Rotation
import networkx as nx
from MakroLyzer import dictionaries
from MakroLyzer.builder_modules.lignin.helpers import (
    _coordinates,
    _find_attachment_atom,
    alignment_rotation,
    attachment_tilts,
    clash_score,
    ring_normal,
    unit_vector,
)


def connect_4_O_beta(chain, monomer, chain_monomer_id, *, place=True):
    """
    scaffold:
    - chain_Cb -- monomer_O4.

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

    # beta belongs to the preceding recipe monomer.
    # O_4 belongs to the incoming monomer.
    # These variables hold node IDs, not atom data.
    chain_Cb = _find_attachment_atom(chain, 'C_b', chain_monomer_id)
    monomer_O4 = _find_attachment_atom(monomer, 'O_4', incoming_id)

    # Place new monomer at the correct position near the existing chain
    if place:
        place_4_O_beta(chain, monomer, chain_Cb, monomer_O4)
    edit_4_O_beta_topology(chain, monomer, chain_Cb, monomer_O4, seed_coordinates=place)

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
    - Place monomer_O4 above chain_Cb along the chain ring normal.
    - Align monomer_O4->monomer_C4 with that normal; seed a linear Cb--O4--C4 angle.
    - Set chain_Cb--monomer_O4 to one ether-bond length.
    - Try both normal signs and 20-degree twists about the new bond.
    - Keep the least-clashing seed, scoring the product including chain alpha OH.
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


def edit_beta_ether_topology(beta_graph, phenol_graph, beta_Cb, phenol_O4,
                             *, seed_coordinates=True):
    """
    beta_graph: reduce beta_Ca--beta_Cb to single; add beta_Ca--beta_Oa--beta_HOa.
    phenol_graph: remove phenol_HO4.
    Retain the original carbon hydrogens. With seed_coordinates=False, create
    atoms and bonds without reading or writing coordinates. Otherwise seed the
    new OH along phenol_O4->beta_Cb for the existing placement workflows.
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

    # Allocate beyond both participants, including atoms later removed.
    beta_Oa = max(max(beta_graph.nodes), max(phenol_graph.nodes)) + 1
    beta_HOa = beta_Oa + 1
    monomer_type = beta_graph.nodes[beta_Ca]['monomer_type']

    # Adjust bond order between alpha and beta carbons of the beta-side monomer
    beta_graph.edges[beta_Ca, beta_Cb]['bond_order'] = 1

    # Remove H_O4 from the O_4-side monomer
    phenol_graph.remove_node(phenol_HO4)

    # Add OH nodes and edges to the beta-side monomer
    for node, label, element in (
        (beta_Oa, 'O_a', 'O'),
        (beta_HOa, 'H_Oa', 'H'),
    ):
        beta_graph.add_node(
            node, index=node, element=element, atom_label=label,
            template_label=label, monomer_id=monomer_id,
            monomer_type=monomer_type,
        )
    # Form the alpha hydroxyl group: C_a - O_a - H_Oa.
    beta_graph.add_edge(beta_Ca, beta_Oa, bond_order=1)
    beta_graph.add_edge(beta_Oa, beta_HOa, bond_order=1)
    if seed_coordinates:
        direction = _coordinates(beta_graph, beta_Cb) - _coordinates(phenol_graph, phenol_O4)
        seed_alpha_hydroxyl(beta_graph, beta_Ca, direction)
    for node, degree in beta_graph.degree():
        beta_graph.nodes[node]['degree'] = degree
    for node, degree in phenol_graph.degree():
        phenol_graph.nodes[node]['degree'] = degree


def seed_alpha_hydroxyl(graph, unit_Ca, direction):
    """Seed an existing alpha OH along direction at alcohol lengths in angstroms.

    The chemical editor has already added O_a and H_Oa. Only their coordinates
    are changed; this geometry helper is never needed for theoretical growth.
    """
    identity = graph.nodes[unit_Ca]['monomer_id']
    unit_Oa = _find_attachment_atom(graph, 'O_a', identity)
    unit_HOa = _find_attachment_atom(graph, 'H_Oa', identity)
    direction = unit_vector(direction)
    distances = dictionaries.dictBondDistances()
    oxygen = _coordinates(graph, unit_Ca) + distances[('C-O', 'alcohol')] * direction
    hydrogen = oxygen + distances[('O-H', 'alcohol')] * direction
    for node, position in ((unit_Oa, oxygen), (unit_HOa, hydrogen)):
        graph.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))


def edit_4_O_beta_topology(chain, monomer, chain_Cb, monomer_O4, *, seed_coordinates=True):
    """
    chain: reduce chain_Ca--chain_Cb to single; add chain_Ca--chain_Oa--chain_HOa.
    monomer: remove monomer_HO4.
    Set seed_coordinates=False for coordinate-independent edits.
    """
    edit_beta_ether_topology(
        beta_graph=chain, phenol_graph=monomer,
        beta_Cb=chain_Cb, phenol_O4=monomer_O4,
        seed_coordinates=seed_coordinates,
    )

#-----------------------------------------------------------------------------------------

def connect_beta_O_4(chain, monomer, chain_monomer_id, *, place=True):
    """
    scaffold:
    - chain_O4 -- monomer_Cb.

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

    # beta belongs to the preceding imcomming monomer.
    # O_4 belongs to the recipe monomer.
    # These variables hold node IDs, not atom data.
    chain_O4 = _find_attachment_atom(chain, 'O_4', chain_monomer_id)
    monomer_Cb = _find_attachment_atom(monomer, 'C_b', incoming_id)

    # Place new monomer at the correct position near the existing chain
    if place:
        place_beta_O_4(chain, monomer, monomer_Cb, chain_O4)
    edit_beta_O_4_topology(chain, monomer, monomer_Cb, chain_O4, seed_coordinates=place)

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
    - Place monomer_Cb beyond chain_O4, opposite chain_C4, at one ether-bond length.
    - Align the incoming ring normal with chain_O4->chain_C4.
    - Try both normal signs and 20-degree twists about the new bond.
    - If every twist clashes, tilt about chain_O4 by 30/60 degrees in six directions.
    - Preserve the new bond length and incoming distances; UFF sets final angles.
    - Keep the least-clashing seed, scoring the product including monomer alpha OH.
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

    # Preserve the original two-sign twist search before trying extra tilts.
    # Bend the new ether angle at chain O4 without stretching its bond to Cb.
    for tilt in attachment_tilts(direction, ring_normal(chain, chain_id)):
        for sign in (1, -1):
            source = sign * normal
            rotation = alignment_rotation(source, direction)

            aligned = rotation.apply(original)

            for angle in range(0, 360, 20):
                twist = Rotation.from_rotvec(direction * np.deg2rad(angle))
                positions = twist.apply(aligned) + target
                if tilt.magnitude() > 0:
                    positions = tilt.apply(positions - origin) + origin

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


def edit_beta_O_4_topology(chain, monomer, monomer_Cb, chain_O4, *, seed_coordinates=True):
    """
    chain: remove chain_HO4.
    monomer: reduce monomer_Ca--monomer_Cb to single; add monomer_Ca--monomer_Oa--monomer_HOa.
    Set seed_coordinates=False for coordinate-independent edits.
    """
    edit_beta_ether_topology(
        beta_graph=monomer, phenol_graph=chain,
        beta_Cb=monomer_Cb, phenol_O4=chain_O4,
        seed_coordinates=seed_coordinates,
    )
