"""
Biphenyl ether 5-O-4 and reverse 4-O-5 connectors, topology edits and placement.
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
    ring_center,
    ring_normal,
    rotate_nodes,
    unit_vector,
)


def connect_biphenyl_ether_5_O_4(chain, monomer, chain_monomer_id, *, place=True):
    """
    scaffold:
    - chain_O4 -- monomer_C5.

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
    monomer_C5 = _find_attachment_atom(monomer, 'C_5', incoming_id)
    chain_C4 = _find_attachment_atom(chain, 'C_4', chain_monomer_id)
    chain_O4 = _find_attachment_atom(chain, 'O_4', chain_monomer_id)

    # Validate and remove the two consumed hydrogens on private copies.
    # Placement then scores exactly the retained atoms of the product.
    edit_biphenyl_ether_5_O_4_topology(chain, monomer, monomer_C5, chain_C4, chain_O4)
    if place:
        place_biphenyl_ether_5_O_4(chain, monomer, monomer_C5, chain_C4, chain_O4)
    result = chain.copy()
    result.add_nodes_from(monomer.nodes(data=True))
    result.add_edges_from(monomer.edges(data=True))
    result.add_edge(chain_O4, monomer_C5, bond_order=1, linkage='biphenyl-ether-5-O-4')
    for node, degree in result.degree():
        result.nodes[node]['degree'] = degree
    return result


def place_biphenyl_ether_5_O_4(chain, monomer, monomer_C5, chain_C4, chain_O4):
    """
    - Align ring normals; point incoming C5's outward direction toward chain_O4.
    - Place monomer_C5 beyond chain_O4 along chain_C4->chain_O4,
      at one ether-bond length.
    - Try 20-degree twists about the new bond; keep the least-clashing seed.
    - Keep chain coordinates and incoming internal distances unchanged.
    """
    chain_id = chain.nodes[chain_O4]['monomer_id']
    incoming_id = monomer.nodes[monomer_C5]['monomer_id']
    normal = ring_normal(chain, chain_id)
    direction = unit_vector(_coordinates(chain, chain_O4) - _coordinates(chain, chain_C4))
    rotate_nodes(monomer, list(monomer),
                 alignment_rotation(ring_normal(monomer, incoming_id), normal),
                 ring_center(monomer, incoming_id))

    # Ring normals leave an in-plane angle free. Aim C5's outward direction
    # back toward the chain, keeping the incoming ring beyond the new bond.
    outward = _coordinates(monomer, monomer_C5) - ring_center(monomer, incoming_id)
    source = unit_vector(outward - np.dot(outward, normal) * normal)
    target = -unit_vector(direction - np.dot(direction, normal) * normal)
    angle = np.arctan2(np.dot(normal, np.cross(source, target)), np.dot(source, target))
    rotate_nodes(monomer, list(monomer), Rotation.from_rotvec(angle * normal),
                 _coordinates(monomer, monomer_C5))
    origin = _coordinates(monomer, monomer_C5)
    attachment = (_coordinates(chain, chain_O4)
                  + dictionaries.dictBondDistances()[('C-O', 'ether')] * direction)
    nodes = list(monomer)
    original = np.array([_coordinates(monomer, node) for node in nodes]) - origin

    # Also support placement on unedited templates without scoring the two
    # hydrogens that will be removed. The caller's graph remains untouched.
    fixed, moving = chain.copy(), monomer.copy()
    for graph, identity, label in ((fixed, chain_id, 'H_O4'), (moving, incoming_id, 'H_5')):
        graph.remove_nodes_from([node for node, data in graph.nodes(data=True)
                                 if data['monomer_id'] == identity
                                 and data['template_label'] == label])
    chain_depth = nx.single_source_shortest_path_length(fixed, chain_O4, cutoff=2)
    incoming_depth = nx.single_source_shortest_path_length(moving, monomer_C5, cutoff=2)
    # Bonded 1-2, 1-3 and 1-4 pairs span at most three bonds across the new
    # O4--C5 bond. Only these pairs are exempt; unrelated contacts still count.
    excluded = {(left, right) for left, dl in chain_depth.items()
                for right, dr in incoming_depth.items() if dl + 1 + dr <= 3}
    best_score, best_positions = float('inf'), None
    for degrees in range(0, 360, 20):
        rotation = Rotation.from_rotvec(direction * np.deg2rad(degrees))
        positions = rotation.apply(original) + attachment
        for node, position in zip(nodes, positions):
            if node in moving:
                moving.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
        score = clash_score(fixed, moving, excluded_pairs=excluded)
        if score < best_score:
            best_score, best_positions = score, positions.copy()
        if best_score == 0:
            break
    for node, position in zip(nodes, best_positions):
        monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
    if best_score > 0:
        import warnings
        warnings.warn(
            "All 5-O-4 placements have close nonbonded contacts; using the "
            "least-overlapping candidate before optimization.", RuntimeWarning, stacklevel=2,
        )


def edit_biphenyl_ether_5_O_4_topology(chain, monomer, monomer_C5, chain_C4, chain_O4):
    """
    chain: remove chain_HO4; retain chain_O4.
    monomer: remove monomer_H5; retain aromatic bonds and the side chain.
    """
    edit_biphenyl_ether_topology(monomer, chain, monomer_C5, chain_C4, chain_O4)


def edit_biphenyl_ether_topology(aryl_graph, phenol_graph, aryl_C5, phenol_C4, phenol_O4):
    """
    aryl_graph: remove aryl_H5; retain aromatic bonds and the side chain.
    phenol_graph: remove phenol_HO4; retain phenol_O4.

    Validate both selected participants before editing either graph in place.
    Retain coordinates and update degree metadata.
    """
    aryl_id = aryl_graph.nodes[aryl_C5]['monomer_id']
    phenol_id = phenol_graph.nodes[phenol_O4]['monomer_id']
    if aryl_graph.nodes[aryl_C5]['monomer_type'] == 'S':
        raise ValueError("Biphenyl ether requires H or G at C5; S has no free 5 position.")
    aryl_H5 = _find_attachment_atom(aryl_graph, 'H_5', aryl_id)
    if (not aryl_graph.has_edge(aryl_C5, aryl_H5)
            or aryl_graph.edges[aryl_C5, aryl_H5].get('bond_order') != 1
            or aryl_graph.degree(aryl_C5) != 3):
        raise ValueError("Biphenyl ether requires a free C5-H site.")
    # Etherified O4 and spirodienone carbonyl O4 are both ineligible.
    phenol_HO4_candidates = [
        node for node in phenol_graph.neighbors(phenol_O4)
        if phenol_graph.nodes[node].get('template_label') == 'H_O4'
        and phenol_graph.nodes[node]['monomer_id'] == phenol_id
    ]
    if (len(phenol_HO4_candidates) != 1 or set(phenol_graph[phenol_O4]) != {phenol_C4, phenol_HO4_candidates[0]}
            or phenol_graph.edges[phenol_C4, phenol_O4].get('bond_order') != 1
            or phenol_graph.edges[phenol_O4, phenol_HO4_candidates[0]].get('bond_order') != 1):
        raise ValueError("Biphenyl ether requires a free phenolic O4-H; site is already occupied or altered.")
    aryl_graph.remove_node(aryl_H5)
    phenol_graph.remove_node(phenol_HO4_candidates[0])
    for graph in (phenol_graph, aryl_graph):
        for node, degree in graph.degree():
            graph.nodes[node]['degree'] = degree


def connect_biphenyl_ether_4_O_5(chain, monomer, chain_monomer_id, *, place=True):
    """
    scaffold:
    - chain_C5 -- monomer_O4.

    Find corresponding atoms, remove consumed hydrogens, place the new monomer
    and return the combined graph on copies of the inputs.

    Chain H/G supplies C5-H; incoming H/G/S supplies phenolic O4-H.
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
    chain_C5 = _find_attachment_atom(chain, 'C_5', chain_monomer_id)
    monomer_C4 = _find_attachment_atom(monomer, 'C_4', incoming_id)
    monomer_O4 = _find_attachment_atom(monomer, 'O_4', incoming_id)

    # Remove consumed hydrogens on private copies before placement, matching
    # the forward connector's contract for scoring retained product atoms.
    edit_biphenyl_ether_4_O_5_topology(chain, monomer, chain_C5, monomer_C4, monomer_O4)
    if place:
        place_biphenyl_ether_4_O_5(chain, monomer, chain_C5, monomer_C4, monomer_O4)
    result = chain.copy()
    result.add_nodes_from(monomer.nodes(data=True))
    result.add_edges_from(monomer.edges(data=True))
    # Growth direction changes, but the diaryl ether motif label stays shared.
    result.add_edge(chain_C5, monomer_O4, bond_order=1, linkage='biphenyl-ether-5-O-4')
    for node, degree in result.degree():
        result.nodes[node]['degree'] = degree
    return result


def place_biphenyl_ether_4_O_5(chain, monomer, chain_C5, monomer_C4, monomer_O4):
    """
    - Align ring normals; point incoming O4's outward direction toward chain_C5.
    - Place monomer_O4 beyond chain_C5 along chain_C2->chain_C5,
      at one ether-bond length.
    - Try 20-degree twists about the new bond.
    - If every twist clashes, tilt about chain_C5 by 30/60 degrees in six directions.
    - Keep the least-clashing seed; UFF determines the final attachment angles.
    - Keep chain coordinates and incoming internal distances unchanged.
    """
    chain_id = chain.nodes[chain_C5]['monomer_id']
    incoming_id = monomer.nodes[monomer_O4]['monomer_id']
    chain_C2 = _find_attachment_atom(chain, 'C_2', chain_id)
    normal = ring_normal(chain, chain_id)
    # C2 is opposite C5: this diagonal gives an outward attachment axis
    # without needing H5, which the topology editor has already removed.
    direction = unit_vector(_coordinates(chain, chain_C5) - _coordinates(chain, chain_C2))
    rotate_nodes(monomer, list(monomer),
                 alignment_rotation(ring_normal(monomer, incoming_id), normal),
                 ring_center(monomer, incoming_id))

    # Ring-normal alignment leaves an in-plane angle free. Aim C4->O4
    # back toward C5, keeping the incoming ring beyond the new ether bond.
    outward = _coordinates(monomer, monomer_O4) - _coordinates(monomer, monomer_C4)
    source = unit_vector(outward - np.dot(outward, normal) * normal)
    target = -unit_vector(direction - np.dot(direction, normal) * normal)
    angle = np.arctan2(np.dot(normal, np.cross(source, target)), np.dot(source, target))
    rotate_nodes(monomer, list(monomer), Rotation.from_rotvec(angle * normal),
                 _coordinates(monomer, monomer_O4))
    origin = _coordinates(monomer, monomer_O4)
    attachment = (_coordinates(chain, chain_C5)
                  + dictionaries.dictBondDistances()[('C-O', 'ether')] * direction)
    nodes = list(monomer)
    original = np.array([_coordinates(monomer, node) for node in nodes]) - origin

    # Also support placement on unedited templates without scoring the two
    # hydrogens that will be removed. The caller's graph remains untouched.
    fixed, moving = chain.copy(), monomer.copy()
    for graph, identity, label in ((fixed, chain_id, 'H_5'), (moving, incoming_id, 'H_O4')):
        graph.remove_nodes_from([node for node, data in graph.nodes(data=True)
                                 if data['monomer_id'] == identity
                                 and data['template_label'] == label])
    chain_depth = nx.single_source_shortest_path_length(fixed, chain_C5, cutoff=2)
    incoming_depth = nx.single_source_shortest_path_length(moving, monomer_O4, cutoff=2)
    # Bonded 1-2, 1-3 and 1-4 pairs span at most three bonds across the new
    # C5--O4 bond. Only these pairs are exempt; unrelated contacts still count.
    excluded = {(left, right) for left, dl in chain_depth.items()
                for right, dr in incoming_depth.items() if dl + 1 + dr <= 3}
    best_score, best_positions = float('inf'), None
    # Twists cannot move an axial O4/C4 away from a nearby branch. If they
    # all clash, tilt about fixed C5 while preserving the C5--O4 bond length.
    for tilt in attachment_tilts(direction, normal):
        for degrees in range(0, 360, 20):
            rotation = Rotation.from_rotvec(direction * np.deg2rad(degrees))
            positions = rotation.apply(original) + attachment
            if tilt.magnitude() > 0:
                pivot = _coordinates(chain, chain_C5)
                positions = tilt.apply(positions - pivot) + pivot
            for node, position in zip(nodes, positions):
                if node in moving:
                    moving.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
            score = clash_score(fixed, moving, excluded_pairs=excluded)
            if score < best_score:
                best_score, best_positions = score, positions.copy()
            if best_score == 0:
                break
        if best_score == 0:
            break
    for node, position in zip(nodes, best_positions):
        monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
    if best_score > 0:
        import warnings
        warnings.warn(
            "All 4-O-5 placements have close nonbonded contacts; using the "
            "least-overlapping candidate before optimization.", RuntimeWarning, stacklevel=2,
        )



def edit_biphenyl_ether_4_O_5_topology(chain, monomer, chain_C5, monomer_C4, monomer_O4):
    """
    chain: remove chain_H5; retain aromatic bonds and the side chain.
    monomer: remove monomer_HO4; retain monomer_O4.

    Validate both selected participants before editing either graph in place.
    Retain coordinates and update degree metadata through the shared editor.
    """
    edit_biphenyl_ether_topology(chain, monomer, chain_C5, monomer_C4, monomer_O4)
