"""
Acyclic diarylpropane diol beta-1 and reverse 1-beta connectors and topology edits.
"""

import numpy as np
import networkx as nx
from scipy.spatial.transform import Rotation
from MakroLyzer import dictionaries
from .beta_O_4 import seed_alpha_hydroxyl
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


def connect_diarylpropane_diol_beta_1(chain, monomer, chain_monomer_id, *, place=True):
    """
    scaffold:
    - chain_C1 -- monomer_Cb.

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
    monomer_Cb = _find_attachment_atom(monomer, 'C_b', incoming_id)
    chain_C1 = _find_attachment_atom(chain, 'C_1', chain_monomer_id)

    # Validate both edits before moving atoms; the old alpha position is the
    # placement anchor and must still exist when the placement runs.
    _validate_diarylpropane_diol_sites(chain, monomer, chain_C1, monomer_Cb)
    if place:
        place_diarylpropane_diol_beta_1(chain, monomer, chain_C1, monomer_Cb)
    edit_diarylpropane_diol_beta_1_topology(chain, monomer, chain_C1, monomer_Cb, seed_coordinates=place)
    result = chain.copy()
    result.add_nodes_from(monomer.nodes(data=True))
    result.add_edges_from(monomer.edges(data=True))
    result.add_edge(monomer_Cb, chain_C1, bond_order=1,
                    linkage='1,2-diarylpropane-1,3-diol-beta-1')
    for node, degree in result.degree():
        result.nodes[node]['degree'] = degree
    return result


def place_diarylpropane_diol_beta_1(chain, monomer, chain_C1, monomer_Cb):
    """
    - Align ring normals and orient the incoming ring away from the chain ring.
    - Make monomer_Cb->monomer_Cg parallel and codirectional with monomer_C1->monomer_Ca,
      carrying the gamma group and preserving its bond lengths.
    - Place monomer_Cb at the old chain_Ca position.
    - Keep chain coordinates and both graphs' topology unchanged.
    """
    chain_id = chain.nodes[chain_C1]['monomer_id']
    incoming_id = monomer.nodes[monomer_Cb]['monomer_id']
    normal = ring_normal(chain, chain_id)
    monomer_C1 = _find_attachment_atom(monomer, 'C_1', incoming_id)
    monomer_Ca = _find_attachment_atom(monomer, 'C_a', incoming_id)
    monomer_Cg = _find_attachment_atom(monomer, 'C_g', incoming_id)
    chain_Ca = _find_attachment_atom(chain, 'C_a', chain_id)
    rotate_nodes(monomer, list(monomer),
                 alignment_rotation(ring_normal(monomer, incoming_id), normal),
                 ring_center(monomer, incoming_id))

    # The normal alignment leaves one in-plane rotation free. Point the
    # incoming side chain toward the old ring so its own ring stays outside.
    outward = _coordinates(chain, chain_Ca) - _coordinates(chain, chain_C1)
    target = -unit_vector(outward - np.dot(outward, normal) * normal)
    direction = _coordinates(monomer, monomer_Ca) - _coordinates(monomer, monomer_C1)
    direction = unit_vector(direction - np.dot(direction, normal) * normal)
    angle = np.arctan2(np.dot(normal, np.cross(direction, target)),
                       np.dot(direction, target))
    rotate_nodes(monomer, list(monomer), Rotation.from_rotvec(angle * normal),
                 _coordinates(monomer, monomer_Cb))

    # Bend only the terminal branch around beta, carrying all substituents.
    desired = _coordinates(monomer, monomer_Ca) - _coordinates(monomer, monomer_C1)
    rotation = alignment_rotation(
        _coordinates(monomer, monomer_Cg) - _coordinates(monomer, monomer_Cb), desired,
    )
    rotate_nodes(monomer, branch_nodes(monomer, monomer_Cb, monomer_Cg), rotation,
                 _coordinates(monomer, monomer_Cb))
    shift = _coordinates(chain, chain_Ca) - _coordinates(monomer, monomer_Cb)
    for node in monomer:
        position = _coordinates(monomer, node) + shift
        monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))


def _diarylpropane_diol_tail(chain, chain_C1):
    """
    Return an isolated removable tail; reject loss of other lignin units.
    """
    identity = chain.nodes[chain_C1]['monomer_id']
    chain_Ca = _find_attachment_atom(chain, 'C_a', identity)
    # A saturated spiro carbon is not an aromatic substitution site. This
    # direct constructor starts from a monolignol-derived aromatic ring.
    ring_neighbors = [_find_attachment_atom(chain, label, identity)
                      for label in ('C_2', 'C_6')]
    if (set(chain[chain_C1]) != set(ring_neighbors + [chain_Ca])
            or sum(chain.edges[chain_C1, node]['bond_order'] for node in ring_neighbors) != 3):
        raise ValueError("Diarylpropane diol requires an aromatic C_1 with a removable tail.")
    tail = branch_nodes(chain, chain_C1, chain_Ca)
    if any(chain.nodes[node]['monomer_id'] != identity for node in tail):
        raise ValueError("Diarylpropane diol tail removal would delete other lignin units.")
    return tail


def edit_diarylpropane_diol_beta_1_topology(chain, monomer, chain_C1, monomer_Cb,
                                           *, seed_coordinates=True):
    """
    chain: remove the isolated tail attached to chain_C1.
    monomer: reduce monomer_Ca--monomer_Cb to single; add monomer_Ca--monomer_Oa--monomer_HOa
        optionally seeded along the ring normal. Coproducts are omitted.
    Set seed_coordinates=False for coordinate-independent edits.
    """
    edit_diarylpropane_diol_topology(
        chain, monomer, chain_C1, monomer_Cb, seed_coordinates=seed_coordinates,
    )


def _validate_diarylpropane_diol_sites(ring_graph, beta_graph, ring_C1, beta_Cb):
    """Return the removable ring-provider tail after validating both sites.

    Graphs and selected atom IDs identify the C1 and beta providers. Neither
    graph is changed; occupied beta sites and tails containing other units
    are rejected before placement or topology editing.
    """
    tail = _diarylpropane_diol_tail(ring_graph, ring_C1)
    identity = beta_graph.nodes[beta_Cb]['monomer_id']
    beta_Ca = _find_attachment_atom(beta_graph, 'C_a', identity)
    if (not beta_graph.has_edge(beta_Ca, beta_Cb)
            or beta_graph.edges[beta_Ca, beta_Cb].get('bond_order') != 2):
        raise ValueError("Diarylpropane diol requires an unconsumed C_a--C_b double bond.")
    return tail


def edit_diarylpropane_diol_topology(ring_graph, beta_graph, ring_C1, beta_Cb,
                                    *, seed_coordinates=True):
    """
    ring_graph: remove the isolated tail attached to ring_C1.
    beta_graph: reduce beta_Ca--beta_Cb to single; add beta_Ca--beta_Oa--beta_HOa
        optionally seeded along the ring normal. Coproducts are omitted.

    Validate both sites before editing either graph in place. New OH atom
    IDs are allocated beyond both graphs; degree metadata is refreshed.
    Set seed_coordinates=False to avoid reading or creating coordinates.
    """
    identity = beta_graph.nodes[beta_Cb]['monomer_id']
    beta_Ca = _find_attachment_atom(beta_graph, 'C_a', identity)
    tail = _validate_diarylpropane_diol_sites(ring_graph, beta_graph, ring_C1, beta_Cb)

    # Allocate beyond BOTH graphs before deletion so merging cannot overwrite
    # an existing atom, even when input node IDs have gaps or interleave.
    beta_Oa = max(max(ring_graph), max(beta_graph)) + 1
    beta_HOa = beta_Oa + 1
    ring_graph.remove_nodes_from(tail)
    beta_graph.edges[beta_Ca, beta_Cb]['bond_order'] = 1
    for node, label, element in (
        (beta_Oa, 'O_a', 'O'),
        (beta_HOa, 'H_Oa', 'H'),
    ):
        beta_graph.add_node(
            node, index=node, element=element, atom_label=label,
            template_label=label, monomer_id=identity,
            monomer_type=beta_graph.nodes[beta_Ca]['monomer_type'],
        )
    beta_graph.add_edge(beta_Ca, beta_Oa, bond_order=1)
    beta_graph.add_edge(beta_Oa, beta_HOa, bond_order=1)
    if seed_coordinates:
        seed_alpha_hydroxyl(beta_graph, beta_Ca, ring_normal(beta_graph, identity))
    for graph in (ring_graph, beta_graph):
        for node, degree in graph.degree():
            graph.nodes[node]['degree'] = degree


def connect_diarylpropane_diol_1_beta(chain, monomer, chain_monomer_id, *, place=True):
    """
    scaffold:
    - chain_Cb -- monomer_C1.

    Find corresponding atoms, place the incoming monomer, edit topology and
    return the combined graph on copies of the inputs. Chain H/G/S supplies
    an unconsumed alpha--beta double bond; incoming H/G/S supplies C1 and an
    isolated removable tail.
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
    chain_Cb = _find_attachment_atom(chain, 'C_b', chain_monomer_id)
    monomer_C1 = _find_attachment_atom(monomer, 'C_1', incoming_id)

    # Keep the incoming tail available as a placement anchor. Validate first,
    # place on private copies, and only then remove the tail and add alpha OH.
    _validate_diarylpropane_diol_sites(monomer, chain, monomer_C1, chain_Cb)
    if place:
        place_diarylpropane_diol_1_beta(chain, monomer, chain_Cb, monomer_C1)
    edit_diarylpropane_diol_1_beta_topology(chain, monomer, chain_Cb, monomer_C1, seed_coordinates=place)
    result = chain.copy()
    result.add_nodes_from(monomer.nodes(data=True))
    result.add_edges_from(monomer.edges(data=True))
    # The recipe direction changes, while the chemical motif label is shared.
    result.add_edge(chain_Cb, monomer_C1, bond_order=1,
                    linkage='1,2-diarylpropane-1,3-diol-beta-1')
    for node, degree in result.degree():
        result.nodes[node]['degree'] = degree
    return result


def place_diarylpropane_diol_1_beta(chain, monomer, chain_Cb, monomer_C1):
    """
    - Align ring normals and orient the incoming ring away from the chain ring.
    - Make chain_Cb->chain_Cg parallel and codirectional with chain_C1->chain_Ca,
      carrying the gamma group and preserving its bond lengths.
    - Place monomer_Ca at the chain_Cb position.
    - Try 20-degree gamma-group twists about chain_Cb->chain_Cg;
      retain the least-clashing product seed without changing that direction.
    - Keep chain coordinates outside the gamma group and both graphs' topology unchanged.
    """
    chain_id = chain.nodes[chain_Cb]['monomer_id']
    incoming_id = monomer.nodes[monomer_C1]['monomer_id']
    chain_C1 = _find_attachment_atom(chain, 'C_1', chain_id)
    chain_Ca = _find_attachment_atom(chain, 'C_a', chain_id)
    chain_Cg = _find_attachment_atom(chain, 'C_g', chain_id)
    monomer_Ca = _find_attachment_atom(monomer, 'C_a', incoming_id)
    normal = ring_normal(chain, chain_id)
    rotate_nodes(monomer, list(monomer),
                 alignment_rotation(ring_normal(monomer, incoming_id), normal),
                 ring_center(monomer, incoming_id))

    # Aim the incoming tail back toward the existing ring. Once its alpha
    # anchor coincides with chain beta, the incoming ring lies beyond beta.
    outward = _coordinates(chain, chain_Ca) - _coordinates(chain, chain_C1)
    target = -unit_vector(outward - np.dot(outward, normal) * normal)
    direction = _coordinates(monomer, monomer_Ca) - _coordinates(monomer, monomer_C1)
    direction = unit_vector(direction - np.dot(direction, normal) * normal)
    angle = np.arctan2(np.dot(normal, np.cross(direction, target)),
                       np.dot(direction, target))
    rotate_nodes(monomer, list(monomer), Rotation.from_rotvec(angle * normal),
                 _coordinates(monomer, monomer_Ca))

    # Bend only the terminal gamma branch around the fixed beta atom,
    # carrying its OH and hydrogens. Upstream units and the ring stay fixed.
    rotation = alignment_rotation(
        _coordinates(chain, chain_Cg) - _coordinates(chain, chain_Cb), outward,
    )
    rotate_nodes(chain, branch_nodes(chain, chain_Cb, chain_Cg), rotation,
                 _coordinates(chain, chain_Cb))

    # Incoming alpha is a temporary anchor: the topology edit removes its
    # tail, leaving C1 one original C1--Ca bond length away from chain beta.
    shift = _coordinates(chain, chain_Cb) - _coordinates(monomer, monomer_Ca)
    for node in monomer:
        position = _coordinates(monomer, node) + shift
        monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))

    # The gamma OH can otherwise land inside the incoming ring. Its torsion
    # around Cb--Cg is still free after the requested vector alignment.
    # Score the retained product, including alpha OH and excluding the tail.
    scoring_chain, scoring_monomer = chain.copy(), monomer.copy()
    edit_diarylpropane_diol_1_beta_topology(scoring_chain, scoring_monomer, chain_Cb, monomer_C1)
    chain_depth = nx.single_source_shortest_path_length(scoring_chain, chain_Cb, cutoff=2)
    incoming_depth = nx.single_source_shortest_path_length(scoring_monomer, monomer_C1, cutoff=2)
    excluded = {(left, right) for left, dl in chain_depth.items()
                for right, dr in incoming_depth.items() if dl + 1 + dr <= 3}
    nodes = list(branch_nodes(chain, chain_Cb, chain_Cg))
    pivot = _coordinates(chain, chain_Cb)
    original = np.array([_coordinates(chain, node) for node in nodes]) - pivot
    axis = unit_vector(_coordinates(chain, chain_Cg) - pivot)
    best_score, best_positions = float('inf'), None
    for degrees in range(0, 360, 20):
        positions = Rotation.from_rotvec(axis * np.deg2rad(degrees)).apply(original) + pivot
        for node, position in zip(nodes, positions):
            scoring_chain.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
        score = clash_score(scoring_chain, scoring_monomer, excluded_pairs=excluded)
        if score < best_score:
            best_score, best_positions = score, positions.copy()
        if best_score == 0:
            break
    for node, position in zip(nodes, best_positions):
        chain.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))


def edit_diarylpropane_diol_1_beta_topology(chain, monomer, chain_Cb, monomer_C1,
                                           *, seed_coordinates=True):
    """
    chain: reduce chain_Ca--chain_Cb to single; add chain_Ca--chain_Oa--chain_HOa
        optionally seeded along the ring normal.
    monomer: remove the isolated tail attached to monomer_C1. Coproducts are omitted.

    Validate both sites before editing either graph in place through the
    shared editor; retain existing coordinates and refresh degree metadata.
    Set seed_coordinates=False for coordinate-independent edits.
    """
    edit_diarylpropane_diol_topology(
        monomer, chain, monomer_C1, chain_Cb, seed_coordinates=seed_coordinates,
    )
