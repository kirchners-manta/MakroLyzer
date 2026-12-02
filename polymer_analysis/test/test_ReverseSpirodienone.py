"""Check reverse spirodienone placement and paired recipes through real workflows."""

import json
from contextlib import nullcontext
from collections import Counter
from itertools import product

import networkx as nx
import numpy as np
import pytest

from MakroLyzer.builder_modules.ligninBuilder import LigninBuilder
from MakroLyzer.builder_modules.ligninConnectionLogic import spirodienone_beta_1 as logic
from MakroLyzer.builder_modules.ligninHelpers import clash_score


REVERSE = 'spirodienone-1-beta'
SPIRO = 'spirodienone-beta-1'


def builder_for(tmp_path, monomers, linkers):
    """Use ordinary flat JSON recipes, including the following ether entry."""
    recipe = tmp_path / 'reverse-spiro.json'
    recipe.write_text(json.dumps({'monomer': monomers, 'linker': linkers}))
    return LigninBuilder(recipe)


@pytest.mark.parametrize('kinds', list(product('HGS', repeat=3)))
def test_reverse_topology_preserves_beta_ether_and_forms_dienone(tmp_path, kinds):
    builder = builder_for(tmp_path, list(kinds), [REVERSE, '4-O-beta'])
    builder.validate_recipe()
    chain = builder.load_monomer(kinds[0])
    first = builder.load_monomer(kinds[1], monomer_id=1, start_index=max(chain) + 1)
    partner = builder.load_monomer(kinds[2], monomer_id=2, start_index=max(first) + 1)
    precursor = logic.connect_4_O_beta(first, partner, 1)
    originals = chain.copy(), precursor.copy()
    find = logic._find_attachment_atom
    beta, alpha = find(chain, 'C_b', 0), find(chain, 'C_a', 0)
    c1, oxygen = find(precursor, 'C_1', 1), find(precursor, 'O_a', 1)
    removed = {find(precursor, 'H_Oa', 1), find(precursor, 'H_O4', 1)}
    assert logic.edit_spirodienone_1_beta_topology(chain, precursor, beta, c1) == oxygen
    assert set(chain) == set(originals[0])
    assert set(precursor) == set(originals[1]) - removed
    assert chain.edges[alpha, beta]['bond_order'] == 1
    assert set(precursor[oxygen]) == {find(precursor, 'C_a', 1)}
    assert precursor.edges[find(precursor, 'C_b', 1), find(precursor, 'O_4', 2)] == {
        'bond_order': 1, 'linkage': '4-O-beta',
    }
    for left, right, order in (
        ('C_1', 'C_2', 1), ('C_2', 'C_3', 2), ('C_3', 'C_4', 1),
        ('C_4', 'C_5', 1), ('C_5', 'C_6', 2), ('C_6', 'C_1', 1),
        ('C_4', 'O_4', 2), ('C_a', 'C_b', 1),
    ):
        assert precursor.edges[find(precursor, left, 1), find(precursor, right, 1)]['bond_order'] == order
    # These four atoms await the two core bonds; all other valences are full.
    for graph, original, open_sites in ((chain, originals[0], {alpha, beta}),
                                         (precursor, originals[1], {oxygen, c1})):
        for node, data in graph.nodes(data=True):
            assert {k: v for k, v in data.items() if k != 'degree'} == {
                k: v for k, v in original.nodes[node].items() if k != 'degree'
            }
            assert data['degree'] == graph.degree(node)
            assert sum(graph.edges[node, n]['bond_order'] for n in graph[node]) == {
                'C': 4, 'H': 1, 'O': 2,
            }[data['element']] - (node in open_sites)
    formulas = {'H': Counter(C=9, H=10, O=2), 'G': Counter(C=10, H=12, O=3),
                'S': Counter(C=11, H=14, O=4)}
    expected = sum((formulas[kind] for kind in kinds), Counter()) + Counter(O=1)
    expected['H'] -= 2
    assert (Counter(d['element'] for _, d in chain.nodes(data=True))
            + Counter(d['element'] for _, d in precursor.nodes(data=True))) == expected


@pytest.mark.parametrize('kinds', list(product('HGS', repeat=3)))
def test_reverse_connector_preserves_private_inputs(tmp_path, kinds):
    builder = builder_for(tmp_path, list(kinds), [REVERSE, '4-O-beta'])
    chain = builder.load_monomer(kinds[0])
    first = builder.load_monomer(kinds[1], monomer_id=1, start_index=max(chain) + 1)
    partner = builder.load_monomer(kinds[2], monomer_id=2, start_index=max(first) + 1)
    originals = [graph.copy() for graph in (chain, first, partner)]
    graph = builder._connect_monomers(chain, REVERSE, (first, partner), chain_monomer_id=0)
    assert nx.is_connected(graph)
    find = logic._find_attachment_atom
    assert set(graph[find(graph, 'O_a', 1)]) == {find(graph, 'C_a', 0), find(graph, 'C_a', 1)}
    assert graph.has_edge(find(graph, 'C_b', 0), find(graph, 'C_1', 1))
    for graph, original in zip((chain, first, partner), originals):
        assert nx.utils.graphs_equal(graph, original)


@pytest.mark.parametrize('kinds', list(product('HGS', repeat=3)))
def test_reverse_trimer_has_reasonable_relaxed_geometry(tmp_path, kinds):
    """Verify every atom and bond, including the carried beta-ether partner."""
    graph = builder_for(tmp_path, list(kinds), [REVERSE, '4-O-beta']).run()
    find = logic._find_attachment_atom
    cycle = [find(graph, 'C_b', 0), find(graph, 'C_a', 0), find(graph, 'O_a', 1),
             find(graph, 'C_a', 1), find(graph, 'C_1', 1)]
    assert nx.is_isomorphic(graph.subgraph(cycle), nx.cycle_graph(5))
    for node, data in graph.nodes(data=True):
        assert data['degree'] == graph.degree(node)
        assert data['index'] == node
        assert sum(graph.edges[node, n]['bond_order'] for n in graph[node]) == {
            'C': 4, 'H': 1, 'O': 2,
        }[data['element']]
    for left, right, data in graph.edges(data=True):
        length = np.linalg.norm(logic._coordinates(graph, left) - logic._coordinates(graph, right))
        if 'H' in {graph.nodes[left]['element'], graph.nodes[right]['element']}:
            assert 0.85 < length < 1.2
        elif data['bond_order'] == 2:
            assert 1.1 < length < 1.5
        else:
            assert 1.25 < length < 1.75
    diagnostics = graph.graph['uff_optimization']
    assert np.isfinite([diagnostics['initial_energy'], diagnostics['final_energy']]).all()
    assert diagnostics['final_energy'] <= diagnostics['initial_energy']


@pytest.mark.parametrize('preceding,rotation_vector', [
    (None, [0, 0, 0]), ('4-O-beta', [np.pi, 0, 0]),
    ('biphenyl-ether-5-O-4', [0.7, -1.2, 2]),
    ('phenylcoumaran-5-beta', [-0.5, 1.1, 0.3]),
])
def test_reverse_seed_follows_docstring_and_compares_complete_faces(tmp_path, monkeypatch, preceding, rotation_vector):
    """Check the requested seed before the builder's final relaxation."""
    builder = builder_for(tmp_path, ['G', 'G'] if preceding else ['G'],
                          [preceding] if preceding else [])
    chain = builder.run() if preceding else builder.load_monomer('G')
    chain_id = 1 if preceding else 0
    incoming_id = chain_id + 1
    first = builder.load_monomer('G', monomer_id=incoming_id, start_index=max(chain) + 1)
    partner = builder.load_monomer('S', monomer_id=incoming_id + 1, start_index=max(first) + 1)
    incoming = logic.connect_4_O_beta(first, partner, incoming_id)
    logic.rotate_nodes(incoming, list(incoming), logic.Rotation.from_rotvec(rotation_vector),
                       logic.ring_center(incoming, incoming_id))
    find = logic._find_attachment_atom
    chain_c1, beta, alpha = [find(chain, label, chain_id) for label in ('C_1', 'C_b', 'C_a')]
    incoming_c1, incoming_alpha, oxygen = [find(incoming, label, incoming_id)
                                          for label in ('C_1', 'C_a', 'O_a')]
    originals = chain.copy(), incoming.copy()
    normal = logic.ring_normal(chain, chain_id)
    tail = logic.branch_nodes(chain, chain_c1, alpha)
    trials = []
    optimize = logic.globalHelpers.optimize_structure

    def observe_trial(graph, *, max_iterations):
        assert nx.is_connected(graph)
        for node, data in graph.nodes(data=True):
            assert sum(graph.edges[node, n]['bond_order'] for n in graph[node]) == {
                'C': 4, 'H': 1, 'O': 2,
            }[data['element']]
        relaxed = optimize(graph, max_iterations=max_iterations)
        trials.append((graph.copy(), relaxed.graph['uff_optimization']['final_energy']))
        return relaxed

    monkeypatch.setattr(logic.globalHelpers, 'optimize_structure', observe_trial)
    logic.place_spirodienone_1_beta(chain, incoming, beta, incoming_c1)
    assert len(trials) == 2
    winner = min(trials, key=lambda trial: trial[1])[0]
    for node in set(incoming).intersection(winner):
        np.testing.assert_allclose(logic._coordinates(incoming, node), logic._coordinates(winner, node), atol=1e-10)
    for node in set(chain) - tail:
        np.testing.assert_array_equal(logic._coordinates(chain, node), logic._coordinates(originals[0], node))

    chain_edge = logic._coordinates(chain, alpha) - logic._coordinates(chain, beta)
    incoming_edge = logic._coordinates(incoming, incoming_alpha) - logic._coordinates(incoming, incoming_c1)
    np.testing.assert_allclose(logic.unit_vector(chain_edge - np.dot(chain_edge, normal) * normal),
                               logic.unit_vector(incoming_edge - np.dot(incoming_edge, normal) * normal), atol=1e-10)
    midpoint_gap = ((logic._coordinates(incoming, incoming_alpha) + logic._coordinates(incoming, incoming_c1))
                    - (logic._coordinates(chain, alpha) + logic._coordinates(chain, beta))) / 2
    distance = 1.3 * logic.dictionaries.dictBondDistances()[('C-C', 'single')]
    assert abs(np.dot(midpoint_gap, normal)) == pytest.approx(distance, abs=1e-10)
    np.testing.assert_allclose(midpoint_gap - np.dot(midpoint_gap, normal) * normal, 0, atol=1e-10)
    np.testing.assert_allclose(logic._coordinates(incoming, oxygen),
                               (logic._coordinates(chain, alpha) + logic._coordinates(incoming, incoming_alpha)) / 2,
                               atol=1e-10)
    for graph, original, identity in ((chain, originals[0], chain_id), (incoming, originals[1], incoming_id)):
        origin = logic._coordinates(graph, find(graph, 'C_1', identity))
        c6 = logic._coordinates(graph, find(graph, 'C_6', identity))
        mirror_normal = logic.unit_vector(np.cross(c6 - origin, logic.ring_normal(graph, identity)))
        for ring_label, tail_label in zip(('C_2', 'C_3', 'C_4'), ('C_a', 'C_b', 'C_g')):
            position = logic._coordinates(graph, find(graph, ring_label, identity))
            target = position - 2 * np.dot(position - origin, mirror_normal) * mirror_normal
            np.testing.assert_allclose(logic._coordinates(graph, find(graph, tail_label, identity)), target, atol=1e-10)
        gamma, gamma_oxygen = find(graph, 'C_g', identity), find(graph, 'O_g', identity)
        bond = logic._coordinates(graph, gamma_oxygen) - logic._coordinates(graph, gamma)
        old_bond = logic._coordinates(original, gamma_oxygen) - logic._coordinates(original, gamma)
        assert np.linalg.norm(bond) == pytest.approx(np.linalg.norm(old_bond))
        np.testing.assert_allclose(logic.unit_vector(bond),
                                   logic.unit_vector(origin - logic._coordinates(graph, find(graph, 'C_2', identity))),
                                   atol=1e-10)
        assert set(graph) == set(original)
        assert dict(graph.edges) == dict(original.edges)
    # The partner follows the incoming beta group and keeps its internal
    # geometry and its ether attachment length throughout placement.
    partner_nodes = [n for n, d in incoming.nodes(data=True) if d['monomer_id'] == incoming_id + 1]
    nodes = [find(incoming, 'C_b', incoming_id), *partner_nodes]
    before = np.array([logic._coordinates(originals[1], n) for n in nodes])
    after = np.array([logic._coordinates(incoming, n) for n in nodes])
    np.testing.assert_allclose(np.linalg.norm(before[:, None] - before, axis=2),
                               np.linalg.norm(after[:, None] - after, axis=2), atol=1e-10)


@pytest.mark.parametrize('linkers', [[REVERSE], [REVERSE, 'beta-O-4'],
                                   [REVERSE, 'resinol-beta-beta']])
def test_reverse_requires_following_4_o_beta_at_validation(tmp_path, linkers):
    with pytest.raises(ValueError, match="requires an immediately following '4-O-beta'"):
        builder_for(tmp_path, ['G'] * (len(linkers) + 1), linkers).validate_recipe()


@pytest.mark.parametrize('preceding', ['beta-O-4', 'resinol-beta-beta', 'phenylcoumaran-beta-5',
                                     '1,2-diarylpropane-1,3-diol-beta-1'])
def test_reverse_rejects_consumed_chain_beta(tmp_path, preceding):
    builder = builder_for(tmp_path, ['G'] * 4, [preceding, REVERSE, '4-O-beta'])
    with pytest.raises(ValueError, match='beta position.*occupied'):
        builder.validate_recipe()


@pytest.mark.parametrize('preceding', ['4-O-beta', 'biphenyl-ether-5-O-4',
                                     'biphenyl-ether-4-O-5', 'phenylcoumaran-5-beta'])
def test_reverse_accepts_free_chain_beta_after_real_growth(tmp_path, preceding):
    builder = builder_for(tmp_path, ['G'] * 4, [preceding, REVERSE, '4-O-beta'])
    graph = builder.run()
    assert nx.is_connected(graph)
    assert {d['monomer_id'] for _, d in graph.nodes(data=True)} == {0, 1, 2, 3}


@pytest.mark.parametrize('monomers,linkers,reason', [
    (['G'] * 5, ['beta-O-4', SPIRO, REVERSE, '4-O-beta'], 'beta position.*occupied'),
    (['G', ['G', 'S'], 'G', 'G'], ['dibenzodioxocin-5-5/4-O-beta', REVERSE, '4-O-beta'],
     'beta position.*occupied'),
    (['G'] * 4, ['1,2-diarylpropane-1,3-diol-1-beta', REVERSE, '4-O-beta'], 'side chain.*removed'),
    (['G'] * 4, [REVERSE, '4-O-beta', 'beta-O-4'], 'O-4 position.*occupied'),
])
def test_reverse_checks_other_occupied_roles_at_validation(tmp_path, monomers, linkers, reason):
    with pytest.raises(ValueError, match=reason):
        builder_for(tmp_path, monomers, linkers).validate_recipe()


def test_reverse_uff_receives_only_complete_products(tmp_path, monkeypatch):
    """Paired construction and face trials must supply complete, valid products."""
    from MakroLyzer.builder_modules import globalHelpers

    original = globalHelpers.optimize_structure
    optimized = []

    def observe_optimization(graph, **kwargs):
        assert {d['monomer_id'] for _, d in graph.nodes(data=True)} == {0, 1, 2}
        for node, data in graph.nodes(data=True):
            assert sum(graph.edges[node, n]['bond_order'] for n in graph[node]) == {
                'C': 4, 'H': 1, 'O': 2,
            }[data['element']]
        optimized.append(graph)
        return original(graph, **kwargs)

    monkeypatch.setattr(globalHelpers, 'optimize_structure', observe_optimization)
    builder_for(tmp_path, ['G'] * 3, [REVERSE, '4-O-beta']).run()
    assert optimized


@pytest.mark.parametrize('following', ['4-O-beta', 'biphenyl-ether-4-O-5'])
def test_paired_steps_skip_duplicate_ether_and_continue_on_last_unit(tmp_path, following):
    """Build and extend paired entries without reapplying their ether step."""
    builder = builder_for(tmp_path, ['G', 'S', 'G', 'H'], [REVERSE, '4-O-beta', following])
    # This 4-O-5 seed has a warned nonbonded contact. Require the exact
    # warning and verify that the normal builder relaxation resolves it.
    expected_warning = (pytest.warns(RuntimeWarning, match='^All 4-O-5 placements have close nonbonded contacts;')
                        if following == 'biphenyl-ether-4-O-5' else nullcontext())
    with expected_warning:
        graph = builder.run()
    find = logic._find_attachment_atom
    assert nx.is_connected(graph)
    assert {d['monomer_id'] for _, d in graph.nodes(data=True)} == {0, 1, 2, 3}
    assert set(graph[find(graph, 'O_a', 1)]) == {find(graph, 'C_a', 1), find(graph, 'C_a', 0)}
    assert graph.has_edge(find(graph, 'C_b', 0), find(graph, 'C_1', 1))
    assert graph.has_edge(find(graph, 'C_b', 1), find(graph, 'O_4', 2))
    assert sum(d.get('linkage') == SPIRO for _, _, d in graph.edges(data=True)) == 3
    assert len([n for n, d in graph.nodes(data=True)
                if d['monomer_id'] == 1 and d['template_label'] == 'O_a']) == 1
    for node, data in graph.nodes(data=True):
        assert data['degree'] == graph.degree(node)
        assert sum(graph.edges[node, n]['bond_order'] for n in graph[node]) == {
            'C': 4, 'H': 1, 'O': 2,
        }[data['element']]
    for left, right, data in graph.edges(data=True):
        length = np.linalg.norm(logic._coordinates(graph, left) - logic._coordinates(graph, right))
        if 'H' in {graph.nodes[left]['element'], graph.nodes[right]['element']}:
            assert 0.85 < length < 1.2
        elif data['bond_order'] == 2:
            assert 1.1 < length < 1.5
        else:
            assert 1.25 < length < 1.75
    if following == 'biphenyl-ether-4-O-5':
        incoming = {n for n, d in graph.nodes(data=True) if d['monomer_id'] == 3}
        fixed = set(graph) - incoming
        excluded = {(left, right) for left in fixed
                    for right in nx.single_source_shortest_path_length(graph, left, cutoff=3)
                    if right in incoming}
        assert clash_score(graph.subgraph(fixed), graph.subgraph(incoming), excluded) == 0


def test_reverse_cli_writes_trimer(tmp_path, monkeypatch):
    from MakroLyzer import MakroLyzer

    builder_for(tmp_path, ['G'] * 3, [REVERSE, '4-O-beta'])
    output = tmp_path / 'reverse-spiro.xyz'
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', str(tmp_path / 'reverse-spiro.json'),
                                   '--lignin-file', str(output)])
    MakroLyzer.main()
    rows = output.read_text().splitlines()
    # G/G/G plus one precursor oxygen minus two hydrogens: C30H34O10.
    assert int(rows[0]) == 74
    assert len(rows[2:]) == 74
