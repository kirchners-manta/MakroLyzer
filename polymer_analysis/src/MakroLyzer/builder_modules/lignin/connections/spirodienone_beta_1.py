"""
Spirodienone beta-1 connector, precursor checks, topology edits and placement.
"""

import numpy as np
from scipy.spatial.transform import Rotation
import networkx as nx
from MakroLyzer import dictionaries
from MakroLyzer.builder_modules import globalHelpers
from .beta_O_4 import connect_4_O_beta
from MakroLyzer.builder_modules.lignin.helpers import (
    _coordinates,
    _find_attachment_atom,
    alignment_rotation,
    branch_nodes,
    ring_center,
    ring_normal,
    rotate_nodes,
    unit_vector,
)


def connect_spirodienone_beta_1(chain, monomer, chain_monomer_id, *, max_iterations=1500, place=True):
    """
    scaffold:
    - chain_C1 -- monomer_Cb.
    - chain_Oa -- monomer_Ca.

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

    # Incoming monomer: C_a, C_b; chain monomer: C_1.
    # These variables hold node IDs, not atom data.
    monomer_Ca = _find_attachment_atom(monomer, 'C_a', incoming_id)
    monomer_Cb = _find_attachment_atom(monomer, 'C_b', incoming_id)
    chain_C1 = _find_attachment_atom(chain, 'C_1', chain_monomer_id)

    # Check the precursor before geometry work can move its connected tail.
    _spirodienone_precursor_atoms(chain, chain_monomer_id)
    if (not monomer.has_edge(monomer_Ca, monomer_Cb)
            or monomer.edges[monomer_Ca, monomer_Cb].get('bond_order') != 2):
        raise ValueError("Spirodienone requires an incoming C_a--C_b double bond.")
    if place:
        place_spirodienone_beta_1(
            chain, monomer, chain_C1, monomer_Cb, max_iterations=max_iterations,
        )
    chain_Oa = edit_spirodienone_beta_1_topology(chain, monomer, chain_C1, monomer_Cb)

    # Add nodes and edges from the incoming monomer to the chain
    result = chain.copy()
    result.add_nodes_from(monomer.nodes(data=True))
    result.add_edges_from(monomer.edges(data=True))
    # Add the two new bonds connecting chain and new monomer
    result.add_edge(monomer_Cb, chain_C1, bond_order=1, linkage='spirodienone-beta-1')
    result.add_edge(monomer_Ca, chain_Oa, bond_order=1, linkage='spirodienone-beta-1')

    # update degree
    for node, degree in result.degree():
        result.nodes[node]['degree'] = degree

    return result


def place_spirodienone_beta_1(chain, monomer, chain_C1, monomer_Cb, *, max_iterations=1500):
    """
    - Align the incoming and chain ring normals.
    - Reflect each unit's C2/C3/C4 across its C1--C6/ring-normal plane;
      place Ca/Cb/Cg at those reflected positions, carrying attached groups.
    - Preserve each Cg--Og length and align Cg->Og with C2->C1.
    - Align monomer_Ca->monomer_Cb with the projected chain_Ca->chain_C1 axis.
    - Align their projected midpoints; separate them along the chain ring normal
      by 1.3 single-C--C bond lengths.
    - Seed chain_Oa midway between chain_Ca and monomer_Ca.
    - Compare both faces by relaxed UFF energy; retain the winning initial seed.
    """
    # get monomer IDs
    monomer_id = monomer.nodes[monomer_Cb]['monomer_id']
    chain_id = chain.nodes[chain_C1]['monomer_id']

    # 1. Rotate the incoming ring normal onto the chain ring normal.
    normal = ring_normal(chain, chain_id)
    incoming_normal = ring_normal(monomer, monomer_id)
    rotate_nodes(
        monomer, list(monomer),
        alignment_rotation(incoming_normal, normal),
        ring_center(monomer, monomer_id),
    )

    # 2. Reflect C_2..C_4 across the plane through C_1 spanned by
    # C_1->C_6 and the ring normal, and put C_a, C_b, C_g there.
    _mirror_spirodienone_tail(chain, chain_id)
    _mirror_spirodienone_tail(monomer, monomer_id)

    # 3. Rotate about the common ring normal to align incoming C_a->C_b
    # with chain C_a->C_1. Use projections because XYZ rings have small
    # departures from planarity; keep the exact mirrored tail positions.
    chain_Ca = _find_attachment_atom(chain, 'C_a', chain_id)
    monomer_Ca = _find_attachment_atom(monomer, 'C_a', monomer_id)
    chain_Ca_position = _coordinates(chain, chain_Ca)
    monomer_Ca_position = _coordinates(monomer, monomer_Ca)
    direction = _coordinates(monomer, monomer_Cb) - monomer_Ca_position
    edge = _coordinates(chain, chain_C1) - chain_Ca_position
    along = unit_vector(edge - np.dot(edge, normal) * normal)
    incoming_along = unit_vector(direction - np.dot(direction, normal) * normal)
    angle = np.arctan2(np.dot(normal, np.cross(incoming_along, along)),
                       np.dot(incoming_along, along))
    rotate_nodes(monomer, list(monomer), Rotation.from_rotvec(angle * normal), monomer_Ca_position)

    # 4. Stack the incoming monomer above the chain along the ring normal.
    # Center the attachment edges in projection rather than displacing them
    # sideways. Unequal template edge lengths leave small endpoint residuals;
    # the attachment midpoints are separated by exactly distance * normal.
    distance = 1.3 * dictionaries.dictBondDistances()[('C-C', 'single')]
    chain_midpoint = (chain_Ca_position + _coordinates(chain, chain_C1)) / 2
    incoming_midpoint = (monomer_Ca_position + _coordinates(monomer, monomer_Cb)) / 2
    shift = chain_midpoint + distance * normal - incoming_midpoint
    for node in monomer:
        position = _coordinates(monomer, node) + shift
        monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))

    # This is the precursor's oxygen, not a newly created ether oxygen.
    # The midpoint is only an initial ring-closure geometry (angstroms);
    # UFF relaxes both C--O distances and the five-membered ring afterward.
    chain_Oa = _find_attachment_atom(chain, 'O_a', chain_id)
    position = (chain_Ca_position + _coordinates(monomer, monomer_Ca)) / 2
    chain.nodes[chain_Oa].update(zip(('x', 'y', 'z'), map(float, position)))

    # The attached beta-ether partner can overlap the incoming unit on one
    # face. A local minimum may then retain severely strained bonds despite
    # UFF reporting convergence. Relax copies of both complete products and
    # compare their energies (kcal/mol), rather than assuming one face works
    # for every H/G/S combination. Actual connectivity is committed later.
    nodes = list(monomer)
    original = np.array([_coordinates(monomer, node) for node in nodes])
    reflected = original - 2 * ((original - chain_Ca_position) @ normal)[:, None] * normal
    best_energy, best_positions = float('inf'), None
    for positions in (original, reflected):
        candidate_chain, candidate_monomer = chain.copy(), monomer.copy()
        for node, candidate_position in zip(nodes, positions):
            candidate_monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, candidate_position)))
        chain_Oa_position = (
            chain_Ca_position + _coordinates(candidate_monomer, monomer_Ca)
        ) / 2
        candidate_chain.nodes[chain_Oa].update(zip(('x', 'y', 'z'), map(float, chain_Oa_position)))
        edit_spirodienone_beta_1_topology(
            candidate_chain, candidate_monomer, chain_C1, monomer_Cb,
        )
        product = nx.compose(candidate_chain, candidate_monomer)
        product.add_edge(chain_C1, monomer_Cb, bond_order=1)
        product.add_edge(chain_Oa, monomer_Ca, bond_order=1)
        relaxed = globalHelpers.optimize_structure(product, max_iterations=max_iterations)
        energy = relaxed.graph['uff_optimization']['final_energy']
        if energy < best_energy:
            best_energy, best_positions = energy, positions.copy()

    for node, position in zip(nodes, best_positions):
        monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
    position = (chain_Ca_position + _coordinates(monomer, monomer_Ca)) / 2
    chain.nodes[chain_Oa].update(zip(('x', 'y', 'z'), map(float, position)))


def _mirror_spirodienone_tail(graph, identity):
    """Place one unit's Ca/Cb/Cg at reflected C2/C3/C4 coordinates in place.

    ``identity`` selects the unit in ``graph``. Carry substituents, including
    any beta-ether partner, with their backbone atom; keep the ring fixed.
    Preserve Cg--Og length and align Cg->Og with the ring's C2->C1 direction.
    """
    unit_C1 = _find_attachment_atom(graph, 'C_1', identity)
    unit_C6 = _find_attachment_atom(graph, 'C_6', identity)
    origin = _coordinates(graph, unit_C1)
    mirror_normal = unit_vector(np.cross(
        _coordinates(graph, unit_C6) - origin, ring_normal(graph, identity),
    ))
    targets = []
    for i in range(2, 5):
        position = _coordinates(graph, _find_attachment_atom(graph, f'C_{i}', identity))
        targets.append(position - 2 * np.dot(position - origin, mirror_normal) * mirror_normal)

    backbone = [unit_C1] + [_find_attachment_atom(graph, label, identity)
                       for label in ('C_a', 'C_b', 'C_g', 'O_g')]
    downstream = [branch_nodes(graph, left, right)
                  for left, right in zip(backbone, backbone[1:])]
    original = {node: _coordinates(graph, node) for node in downstream[0] | {unit_C1}}
    unit_Cg, unit_Og = backbone[-2:]
    co_length = np.linalg.norm(original[unit_Og] - original[unit_Cg])
    unit_C2 = _find_attachment_atom(graph, 'C_2', identity)
    targets.append(targets[-1] + co_length * unit_vector(origin - _coordinates(graph, unit_C2)))
    positions = [origin] + targets
    for i, right in enumerate(backbone[1:], 1):
        # Move each atom with its own substituents. Fit the two local
        # backbone directions so hydrogens follow the bend instead of
        # pointing into the next carbon. Backbone anchors stay exact.
        left = backbone[i - 1]
        source = [unit_vector(original[left] - original[right])]
        target = [unit_vector(positions[i - 1] - positions[i])]
        nodes = downstream[i - 1]
        if i < len(backbone) - 1:
            source.append(unit_vector(original[backbone[i + 1]] - original[right]))
            target.append(unit_vector(positions[i + 1] - positions[i]))
            rotation, _ = Rotation.align_vectors(target, source)
            nodes = nodes - downstream[i]
        else:
            rotation = alignment_rotation(source[0], target[0])
        for node in nodes:
            position = rotation.apply(original[node] - original[right]) + positions[i]
            graph.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))


def _spirodienone_precursor_atoms(chain, monomer_id):
    """
    Return labeled atom IDs after checking an eligible beta-O-4 precursor.

    The target unit needs an aromatic, free phenolic ring, an unetherified
    alpha OH, and a saturated alpha--beta bond with beta linked to another
    unit's O_4. Check actual connectivity so selecting an older chain unit
    follows the same chemistry as completing the preceding recipe unit.
    Coordinates and input graphs are unchanged.
    """
    labels = [f'C_{i}' for i in range(1, 7)] + [
        'C_a', 'C_b', 'O_4', 'H_O4', 'O_a', 'H_Oa',
    ]
    message = (
        "Spirodienone requires a beta-O-4 precursor with a free phenolic OH "
        "and alpha OH on the selected unit."
    )
    try:
        chain_atoms = {label: _find_attachment_atom(chain, label, monomer_id) for label in labels}
    except ValueError as exc:
        raise ValueError(message) from exc

    # The ring starts aromatic (template Kekule form); the alpha OH and
    # phenolic OH must still carry the hydrogens consumed by this coupling.
    required_bonds = (
        ('C_1', 'C_2', 1), ('C_2', 'C_3', 2), ('C_3', 'C_4', 1),
        ('C_4', 'C_5', 2), ('C_5', 'C_6', 1), ('C_6', 'C_1', 2),
        ('C_1', 'C_a', 1), ('C_a', 'C_b', 1), ('C_a', 'O_a', 1),
        ('O_a', 'H_Oa', 1), ('C_4', 'O_4', 1), ('O_4', 'H_O4', 1),
    )
    if any(
        not chain.has_edge(chain_atoms[left], chain_atoms[right])
        or chain.edges[chain_atoms[left], chain_atoms[right]].get('bond_order') != order
        for left, right, order in required_bonds
    ):
        raise ValueError(message)
    if (set(chain[chain_atoms['O_a']]) != {chain_atoms['C_a'], chain_atoms['H_Oa']}
            or set(chain[chain_atoms['O_4']]) != {chain_atoms['C_4'], chain_atoms['H_O4']}):
        raise ValueError(message)

    # A beta OH cap is not the native beta-O-4 context. Require an actual
    # ether to another unit's ring C_4, retaining either recipe direction.
    partners = []
    for partner_O4 in chain[chain_atoms['C_b']]:
        data = chain.nodes[partner_O4]
        if (data.get('template_label') != 'O_4'
                or data.get('monomer_id') == monomer_id
                or chain.edges[chain_atoms['C_b'], partner_O4].get('bond_order') != 1):
            continue
        others = set(chain[partner_O4]) - {chain_atoms['C_b']}
        if len(others) != 1:
            continue
        partner_C4 = others.pop()
        if (chain.nodes[partner_C4].get('template_label') == 'C_4'
                and chain.nodes[partner_C4].get('monomer_id') == data['monomer_id']
                and chain.edges[partner_O4, partner_C4].get('bond_order') == 1):
            partners.append(partner_O4)
    if len(partners) != 1:
        raise ValueError(message)
    return chain_atoms


def edit_spirodienone_beta_1_topology(chain, monomer, chain_C1, monomer_Cb):
    """
    chain: remove chain_HOa and chain_HO4; form a C4=O4 dienone;
        reuse chain_Oa and retain the existing beta-O-4 connection.
    monomer: reduce monomer_Ca--monomer_Cb to single.
    Return chain_Oa.
    """
    return edit_spirodienone_topology(chain, monomer, chain_C1, monomer_Cb)


def edit_spirodienone_topology(precursor_graph, beta_graph, precursor_C1, beta_Cb):
    """
    precursor_graph: remove precursor_HOa and precursor_HO4; form C4=O4
        dienone bonds; retain precursor_Oa and the existing beta-O-4 connection.
    beta_graph: reduce beta_Ca--beta_Cb to single.

    Validate both sites before editing in place; return precursor_Oa, whose
    second ether bond is added by the connector. Refresh degree metadata.
    """
    precursor_id = precursor_graph.nodes[precursor_C1]['monomer_id']
    beta_id = beta_graph.nodes[beta_Cb]['monomer_id']
    precursor_atoms = _spirodienone_precursor_atoms(precursor_graph, precursor_id)
    beta_Ca = _find_attachment_atom(beta_graph, 'C_a', beta_id)
    if (not beta_graph.has_edge(beta_Ca, beta_Cb)
            or beta_graph.edges[beta_Ca, beta_Cb].get('bond_order') != 2):
        raise ValueError("Spirodienone requires an unconsumed C_a--C_b double bond.")

    # Oxidative coupling loses two hydrogens; the pre-existing alpha oxygen
    # becomes the cyclic ether. The precursor alpha--beta bond is already
    # single and its beta--O_4 bond is preserved without adding a beta OH.
    precursor_graph.remove_nodes_from([precursor_atoms['H_Oa'], precursor_atoms['H_O4']])
    beta_graph.edges[beta_Ca, beta_Cb]['bond_order'] = 1
    for left, right, order in (
        ('C_1', 'C_2', 1), ('C_2', 'C_3', 2), ('C_3', 'C_4', 1),
        ('C_4', 'C_5', 1), ('C_5', 'C_6', 2), ('C_6', 'C_1', 1),
        ('C_4', 'O_4', 2),
    ):
        precursor_graph.edges[precursor_atoms[left], precursor_atoms[right]]['bond_order'] = order
    precursor_graph.edges[precursor_atoms['C_a'], precursor_atoms['O_a']]['linkage'] = 'spirodienone-beta-1'

    for graph in (precursor_graph, beta_graph):
        for node, degree in graph.degree():
            graph.nodes[node]['degree'] = degree
    return precursor_atoms['O_a']


def connect_spirodienone_1_beta(chain, monomer, partner, chain_monomer_id, *, max_iterations=1500, place=True):
    """
    scaffold:
    - chain_Cb -- monomer_C1.
    - chain_Ca -- monomer_Oa.
    - monomer_Cb -- partner_O4 (the following 4-O-beta recipe entry).

    Find the atoms, prepare monomer's beta-ether precursor with partner,
    place that incoming fragment, edit topology and return the combined
    graph on private copies. All three units may be H/G/S.
    Set place=False to apply the complete chemical edits without coordinates
    or geometry optimization. Inputs are copied before editing.
    """
    if (set(chain).intersection(monomer) or set(chain).intersection(partner)
            or set(monomer).intersection(partner)):
        raise ValueError("Chain and incoming graphs must have disjoint node IDs.")
    incoming_ids = []
    for graph in (monomer, partner):
        identities = {data['monomer_id'] for _, data in graph.nodes(data=True)}
        if len(identities) != 1:
            raise ValueError("Each incoming graph must contain exactly one monomer.")
        incoming_ids.append(identities.pop())
    chain_ids = {data['monomer_id'] for _, data in chain.nodes(data=True)}
    if len(set(incoming_ids)) != 2 or chain_ids.intersection(incoming_ids):
        raise ValueError("Incoming monomers must have distinct, new monomer IDs.")
    chain, monomer, partner = chain.copy(), monomer.copy(), partner.copy()
    chain_Cb = _find_attachment_atom(chain, 'C_b', chain_monomer_id)
    chain_Ca = _find_attachment_atom(chain, 'C_a', chain_monomer_id)
    if (not chain.has_edge(chain_Ca, chain_Cb)
            or chain.edges[chain_Ca, chain_Cb].get('bond_order') != 2):
        raise ValueError("Reverse spirodienone requires an unconsumed chain C_a--C_b double bond.")

    # The user's following 4-O-beta entry supplies the precursor's alpha
    # oxygen and beta-ether partner. Build it first on copies, then reuse
    # that oxygen in the core; never optimize a partly saturated core.
    precursor = connect_4_O_beta(monomer, partner, incoming_ids[0], place=place)
    if set(chain).intersection(precursor):
        raise ValueError("Precursor atom IDs must not overlap chain atom IDs.")
    monomer_C1 = _find_attachment_atom(precursor, 'C_1', incoming_ids[0])
    _spirodienone_precursor_atoms(precursor, incoming_ids[0])
    if place:
        place_spirodienone_1_beta(chain, precursor, chain_Cb, monomer_C1,
                                 max_iterations=max_iterations)
    monomer_Oa = edit_spirodienone_1_beta_topology(chain, precursor, chain_Cb, monomer_C1)
    result = nx.compose(chain, precursor)
    result.add_edge(chain_Cb, monomer_C1, bond_order=1, linkage='spirodienone-beta-1')
    result.add_edge(chain_Ca, monomer_Oa, bond_order=1, linkage='spirodienone-beta-1')
    for node, degree in result.degree():
        result.nodes[node]['degree'] = degree
    return result


def place_spirodienone_1_beta(chain, monomer, chain_Cb, monomer_C1, *, max_iterations=1500):
    """
    - Align the incoming and chain ring normals.
    - Reflect each unit's C2/C3/C4 across its C1--C6/ring-normal plane;
      place Ca/Cb/Cg at those reflected positions, carrying attached groups.
    - Preserve each Cg--Og length and align Cg->Og with C2->C1.
    - Align monomer_C1->monomer_Ca with the projected chain_Cb->chain_Ca axis.
    - Align their projected midpoints; separate them along the chain ring normal
      by 1.3 single-C--C bond lengths.
    - Seed monomer_Oa midway between chain_Ca and monomer_Ca.
    - Compare both faces by relaxed UFF energy; retain the winning initial seed.
    """

    chain_id = chain.nodes[chain_Cb]['monomer_id']
    incoming_id = monomer.nodes[monomer_C1]['monomer_id']
    normal = ring_normal(chain, chain_id)
    rotate_nodes(monomer, list(monomer),
                 alignment_rotation(ring_normal(monomer, incoming_id), normal),
                 ring_center(monomer, incoming_id))

    # The same reflected-tail construction applies to both growth directions.
    # The incoming beta-ether partner follows its attached backbone group.
    _mirror_spirodienone_tail(chain, chain_id)
    _mirror_spirodienone_tail(monomer, incoming_id)
    chain_Ca = _find_attachment_atom(chain, 'C_a', chain_id)
    monomer_Ca = _find_attachment_atom(monomer, 'C_a', incoming_id)
    monomer_Oa = _find_attachment_atom(monomer, 'O_a', incoming_id)
    chain_Ca_position = _coordinates(chain, chain_Ca)
    monomer_Ca_position = _coordinates(monomer, monomer_Ca)

    # Pair Cb with incoming C1 and Ca with incoming Ca. Only an in-plane
    # turn remains after aligning ring normals; project away template noise.
    edge = chain_Ca_position - _coordinates(chain, chain_Cb)
    direction = monomer_Ca_position - _coordinates(monomer, monomer_C1)
    along = unit_vector(edge - np.dot(edge, normal) * normal)
    incoming_along = unit_vector(direction - np.dot(direction, normal) * normal)
    angle = np.arctan2(np.dot(normal, np.cross(incoming_along, along)),
                       np.dot(incoming_along, along))
    rotate_nodes(monomer, list(monomer), Rotation.from_rotvec(angle * normal), monomer_Ca_position)
    distance = 1.3 * dictionaries.dictBondDistances()[('C-C', 'single')]
    chain_midpoint = (chain_Ca_position + _coordinates(chain, chain_Cb)) / 2
    incoming_midpoint = (monomer_Ca_position + _coordinates(monomer, monomer_C1)) / 2
    shift = chain_midpoint + distance * normal - incoming_midpoint
    for node in monomer:
        position = _coordinates(monomer, node) + shift
        monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))

    # Reuse the precursor oxygen. Its midpoint seeds closure of the core;
    # later UFF relaxation adjusts both ether lengths and the ring geometry.
    position = (chain_Ca_position + _coordinates(monomer, monomer_Ca)) / 2
    monomer.nodes[monomer_Oa].update(zip(('x', 'y', 'z'), map(float, position)))

    # Rank both faces using complete products, including the attached O4
    # partner and existing chain, so a converged but strained seed can lose.
    nodes = list(monomer)
    original = np.array([_coordinates(monomer, node) for node in nodes])
    reflected = original - 2 * ((original - chain_midpoint) @ normal)[:, None] * normal
    best_energy, best_positions = float('inf'), None
    for positions in (original, reflected):
        candidate_chain, candidate_monomer = chain.copy(), monomer.copy()
        for node, candidate_position in zip(nodes, positions):
            candidate_monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, candidate_position)))
        monomer_Oa_position = (chain_Ca_position + _coordinates(candidate_monomer, monomer_Ca)) / 2
        candidate_monomer.nodes[monomer_Oa].update(zip(('x', 'y', 'z'), map(float, monomer_Oa_position)))
        edit_spirodienone_1_beta_topology(candidate_chain, candidate_monomer, chain_Cb, monomer_C1)
        product = nx.compose(candidate_chain, candidate_monomer)
        product.add_edge(chain_Cb, monomer_C1, bond_order=1)
        product.add_edge(chain_Ca, monomer_Oa, bond_order=1)
        relaxed = globalHelpers.optimize_structure(product, max_iterations=max_iterations)
        energy = relaxed.graph['uff_optimization']['final_energy']
        if energy < best_energy:
            best_energy, best_positions = energy, positions.copy()

    for node, position in zip(nodes, best_positions):
        monomer.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
    position = (chain_Ca_position + _coordinates(monomer, monomer_Ca)) / 2
    monomer.nodes[monomer_Oa].update(zip(('x', 'y', 'z'), map(float, position)))


def edit_spirodienone_1_beta_topology(chain, monomer, chain_Cb, monomer_C1):
    """
    chain: reduce chain_Ca--chain_Cb to single.
    monomer: remove monomer_HOa and monomer_HO4; form a C4=O4 dienone;
        retain monomer_Oa and its existing beta-O-4 connection to the partner.

    Validate both sites before editing in place through the shared editor;
    return monomer_Oa for the chain_Ca--monomer_Oa connection.
    """
    return edit_spirodienone_topology(monomer, chain, monomer_C1, chain_Cb)
