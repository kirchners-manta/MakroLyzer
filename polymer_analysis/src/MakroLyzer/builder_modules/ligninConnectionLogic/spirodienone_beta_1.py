"""Spirodienone beta-1 connector, precursor checks, topology edits and placement."""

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
    ring_center,
    ring_normal,
    rotate_nodes,
    unit_vector,
)


def connect_spirodienone_beta_1(chain, monomer, chain_monomer_id, *, max_iterations=1500):
    """Complete spirodienone on an existing beta-O-4 unit, adding one monolignol.

    ``chain_monomer_id`` selects the middle unit of the resulting trimer.
    Its beta ether to another chain unit is retained. Reuse its alpha OH
    oxygen to close the alpha-O-alpha ring with the incoming unit, whose
    beta carbon bonds to the selected C_1. Return a new graph; inputs stay
    unchanged. This is the connectivity in Elder et al. (2017), Figure 1,
    DOI: 10.1021/acssuschemeng.7b01373, with full H/G/S unit templates.
    ``max_iterations`` limits each UFF placement trial.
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
    Place the incoming monomer above the chain with parallel ring planes.
    Align the incoming ring normal with the chain ring normal.

    For the incoming and the chain monomer, we need to rearrange the carbon tails at C1.
    For this we mirror the positions of the carbon atoms of the rings at the mirror plane spanned
    by the C1-C6 vector and the ring normal vector.
    Ca comes on C2', Cb on C3', Cg on C4'. Preserve the Cg-Og bond length
    and point Cg->Og parallel to C2->C1 in each monomer.
    Then we arrange the incoming monomer such that its Ca-Cb vector is parallel to the chain's Ca-C1 vector,
    align the projected midpoints of these vectors, and separate the midpoints
    by 1.3*C-C "single" along the chain ring normal. Both atom pairs
    are vertically aligned for matching planar attachment edges. Preserve tiny
    endpoint mismatches from unequal edge lengths or nonplanar XYZ templates.
    Carry the existing beta-O-4 partner with the chain tail, and seed the
    existing alpha oxygen between the alpha carbons before UFF relaxation.
    Compare both faces by relaxed product energy, respecting max_iterations,
    and retain the winning initial placement for the builder's optimization.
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
    def mirror_tail(graph, identity):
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

    mirror_tail(chain, chain_id)
    mirror_tail(monomer, monomer_id)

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


def _spirodienone_precursor_atoms(chain, monomer_id):
    """Return labeled atom IDs after checking an eligible beta-O-4 precursor.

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
    """Edit precursor graphs in place and return the existing alpha oxygen ID.

    Reuse the selected beta-O-4 unit's O_a, removing H_Oa and its phenolic
    H_O4. Convert that ring to a dienone and reduce only the incoming
    alpha--beta double bond. No oxygen is added and the beta ether remains
    intact. The connector adds beta--C_1 and alpha--O_a after merging the
    graphs. Validation precedes edits; this helper does not need coordinates.
    """
    chain_id = chain.nodes[chain_C1]['monomer_id']
    incoming_id = monomer.nodes[monomer_Cb]['monomer_id']
    chain_atoms = _spirodienone_precursor_atoms(chain, chain_id)
    monomer_Ca = _find_attachment_atom(monomer, 'C_a', incoming_id)
    if (not monomer.has_edge(monomer_Ca, monomer_Cb)
            or monomer.edges[monomer_Ca, monomer_Cb].get('bond_order') != 2):
        raise ValueError("Spirodienone requires an incoming C_a--C_b double bond.")

    # Oxidative coupling loses two hydrogens; the pre-existing alpha oxygen
    # becomes the cyclic ether. The precursor alpha--beta bond is already
    # single and its beta--O_4 bond is preserved without adding a beta OH.
    chain.remove_nodes_from([chain_atoms['H_Oa'], chain_atoms['H_O4']])
    monomer.edges[monomer_Ca, monomer_Cb]['bond_order'] = 1
    for left, right, order in (
        ('C_1', 'C_2', 1), ('C_2', 'C_3', 2), ('C_3', 'C_4', 1),
        ('C_4', 'C_5', 1), ('C_5', 'C_6', 2), ('C_6', 'C_1', 1),
        ('C_4', 'O_4', 2),
    ):
        chain.edges[chain_atoms[left], chain_atoms[right]]['bond_order'] = order
    chain.edges[chain_atoms['C_a'], chain_atoms['O_a']]['linkage'] = 'spirodienone-beta-1'

    for graph in (chain, monomer):
        for node, degree in graph.degree():
            graph.nodes[node]['degree'] = degree
    return chain_atoms['O_a']
