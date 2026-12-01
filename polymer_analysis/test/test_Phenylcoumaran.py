"""
Check both phenylcoumaran growth directions through ordinary builder workflows.
"""

import json
from collections import Counter
from itertools import product

import networkx as nx
import numpy as np
import pytest
from scipy.spatial.transform import Rotation

from MakroLyzer.builder_modules.ligninConnectionLogic import phenylcoumaran_beta_5 as logic
from MakroLyzer.builder_modules.ligninBuilder import LigninBuilder


REVERSE = 'phenylcoumaran-5-beta'
FORWARD = 'phenylcoumaran-beta-5'
DIOL = '1,2-diarylpropane-1,3-diol-beta-1'
DIBENZODIOXOCIN = 'dibenzodioxocin-5-5/4-O-beta'


def builder_for(tmp_path, monomers, linkers):
    """
    Write a JSON recipe and return a builder using the normal recipe loader.
    """
    recipe = tmp_path / 'phenylcoumaran.json'
    recipe.write_text(json.dumps({'monomer': monomers, 'linker': linkers}))
    return LigninBuilder(recipe)


def assert_product_geometry(graph):
    """
    Check valences and all relaxed bond lengths in angstroms, not just new bonds.
    """
    assert nx.is_connected(graph)
    for node, data in graph.nodes(data=True):
        assert data['index'] == node
        assert data['degree'] == graph.degree(node)
        assert sum(graph.edges[node, other]['bond_order'] for other in graph[node]) == {
            'C': 4, 'O': 2, 'H': 1,
        }[data['element']]
    for left, right, data in graph.edges(data=True):
        length = np.linalg.norm(logic._coordinates(graph, left) - logic._coordinates(graph, right))
        if 'H' in {graph.nodes[left]['element'], graph.nodes[right]['element']}:
            assert 0.85 < length < 1.2
        elif data['bond_order'] == 2:
            assert 1.1 < length < 1.5
        else:
            assert 1.25 < length < 1.75


@pytest.mark.parametrize('direction', [FORWARD, REVERSE])
@pytest.mark.parametrize('beta_kind,phenol_kind', list(product('HGS', 'HG')))
def test_dimer_chemistry_and_relaxed_geometry(tmp_path, direction, beta_kind, phenol_kind):
    monomers = [beta_kind, phenol_kind] if direction == REVERSE else [phenol_kind, beta_kind]
    graph = builder_for(tmp_path, monomers, [direction]).run()
    beta_id, phenol_id = (0, 1) if direction == REVERSE else (1, 0)
    atom = lambda label, identity: logic._find_attachment_atom(graph, label, identity)

    # Forming the Cb--C5 and Ca--O4 bonds reduces one alpha--beta double
    # bond and removes only C5-H and phenolic H from the ring participant.
    formulas = {'H': Counter(C=9, H=10, O=2), 'G': Counter(C=10, H=12, O=3),
                'S': Counter(C=11, H=14, O=4)}
    expected = formulas[beta_kind] + formulas[phenol_kind] - Counter(H=2)
    assert Counter(data['element'] for _, data in graph.nodes(data=True)) == expected
    assert {data['monomer_id'] for _, data in graph.nodes(data=True)} == {0, 1}
    for beta_label, phenol_label in (('C_b', 'C_5'), ('C_a', 'O_4')):
        edge = graph.edges[atom(beta_label, beta_id), atom(phenol_label, phenol_id)]
        assert edge == {'bond_order': 1, 'linkage': FORWARD}
    assert graph.edges[atom('C_a', beta_id), atom('C_b', beta_id)]['bond_order'] == 1
    assert graph.edges[atom('C_a', phenol_id), atom('C_b', phenol_id)]['bond_order'] == 2
    assert set(graph[atom('O_4', phenol_id)]) == {atom('C_4', phenol_id), atom('C_a', beta_id)}
    assert not any(data['monomer_id'] == phenol_id and data['template_label'] in {'H_5', 'H_O4'}
                   for _, data in graph.nodes(data=True))
    assert_product_geometry(graph)


@pytest.mark.parametrize('rotation_vector', [[0, 0, 0], [np.pi, 0, 0], [0.7, -1.2, 2]])
def test_reverse_connector_places_directly_and_preserves_existing_attachments(tmp_path, rotation_vector):
    builder = builder_for(tmp_path, ['S', 'G'], ['4-O-beta'])
    chain = builder.run()
    monomer = builder.load_monomer('H', monomer_id=2, start_index=max(chain) + 1)
    # Independently oriented fragments are ordinary placement inputs. Use an
    # already relaxed dimer so the fixed reference includes prior attachments.
    for graph, vector, shift in ((chain, rotation_vector, [3, -5, 7]),
                                 (monomer, [-0.4, 0.8, 1.1], [-2, 1, 4])):
        rotation = Rotation.from_rotvec(vector)
        for node in graph:
            position = rotation.apply(logic._coordinates(graph, node)) + shift
            graph.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
    originals = chain.copy(), monomer.copy()
    result = builder._connect_monomers(chain, REVERSE, monomer, chain_monomer_id=1)
    assert nx.utils.graphs_equal(chain, originals[0])
    assert nx.utils.graphs_equal(monomer, originals[1])
    assert set(chain) <= set(result)
    ring_labels = {f'C_{i}' for i in range(1, 7)}
    for node, data in chain.nodes(data=True):
        if data['monomer_id'] == 0 or data['template_label'] in ring_labels | {'C_a', 'O_4'}:
            np.testing.assert_array_equal(
                logic._coordinates(result, node), logic._coordinates(chain, node),
            )

    # Check the supplied placement recipe in the resulting seed, before UFF
    # can change it: straight beta tail, parallel coplanar rings and edges,
    # and an outward midpoint offset of 1.3 chain C4--C5 lengths.
    atom = lambda label, identity: logic._coordinates(
        result, logic._find_attachment_atom(result, label, identity),
    )
    normal = logic.ring_normal(result, 1)
    beta_axis = atom('C_b', 1) - atom('C_a', 1)
    gamma_axis = atom('C_g', 1) - atom('C_b', 1)
    np.testing.assert_allclose(logic.unit_vector(gamma_axis), logic.unit_vector(beta_axis), atol=1e-12)
    assert np.dot(beta_axis, normal) == pytest.approx(0, abs=1e-12)
    assert abs(np.dot(normal, logic.ring_normal(result, 2))) == pytest.approx(1)
    chain_center, incoming_center = logic.ring_center(result, 1), logic.ring_center(result, 2)
    assert np.dot(incoming_center - chain_center, normal) == pytest.approx(0, abs=1e-12)
    incoming_edge = atom('C_4', 2) - atom('C_5', 2)
    incoming_edge -= np.dot(incoming_edge, normal) * normal
    np.testing.assert_allclose(logic.unit_vector(incoming_edge), -logic.unit_vector(beta_axis), atol=1e-12)
    chain_midpoint = (atom('C_a', 1) + atom('C_b', 1)) / 2
    incoming_midpoint = (atom('C_4', 2) + atom('C_5', 2)) / 2
    separation = incoming_midpoint - chain_midpoint
    separation -= np.dot(separation, normal) * normal
    assert np.linalg.norm(separation) == pytest.approx(1.3 * np.linalg.norm(atom('C_4', 1) - atom('C_5', 1)))
    assert np.dot(separation, beta_axis) == pytest.approx(0, abs=1e-12)
    assert np.dot(separation, chain_midpoint - chain_center) > 0

    # Local bending may change angles, but retained bonds must not stretch
    # during placement. The later UFF step is allowed to relax these lengths.
    for original in originals:
        for left, right in original.edges:
            if left in result and right in result:
                before = np.linalg.norm(logic._coordinates(original, left) - logic._coordinates(original, right))
                after = np.linalg.norm(logic._coordinates(result, left) - logic._coordinates(result, right))
                assert after == pytest.approx(before, abs=1e-10)


@pytest.mark.parametrize('preferred', [0, 1])
def test_reverse_placement_scores_both_incoming_faces_against_the_existing_chain(tmp_path, monkeypatch, preferred):
    builder = builder_for(tmp_path, ['S', 'G'], ['4-O-beta'])
    chain = builder.run()
    monomer = builder.load_monomer('H', monomer_id=2, start_index=max(chain) + 1)
    find = logic._find_attachment_atom
    alpha, beta = (find(chain, label, 1) for label in ('C_a', 'C_b'))
    c5, o4 = (find(monomer, label, 2) for label in ('C_5', 'O_4'))
    removed = {find(monomer, label, 2) for label in ('H_5', 'H_O4')}
    retained = [node for node in monomer if node not in removed]
    trials = []

    def score(fixed, moving, excluded_pairs):
        # Preserve the real scoring contract: product atoms, ordered bonded
        # exclusions and the actual existing chain as the fixed graph.
        assert {data['monomer_id'] for _, data in fixed.nodes(data=True)} == {0, 1}
        for node, data in chain.nodes(data=True):
            if data['monomer_id'] == 0:
                np.testing.assert_array_equal(logic._coordinates(fixed, node), logic._coordinates(chain, node))
        assert fixed.edges[alpha, beta]['bond_order'] == 1
        assert not removed.intersection(moving)
        assert {(beta, c5), (alpha, o4), (alpha, c5), (beta, o4)} <= excluded_pairs
        trials.append(np.array([logic._coordinates(moving, node) for node in retained]))
        return 0.0 if len(trials) - 1 == preferred else 1.0

    monkeypatch.setattr(logic, 'clash_score', score)
    logic.place_phenylcoumaran_5_beta(chain, monomer, alpha, beta, c5, o4)
    assert len(trials) == 2
    assert not np.allclose(trials[0], trials[1])
    np.testing.assert_allclose([logic._coordinates(monomer, node) for node in retained], trials[preferred])
    # Placement trials leave all topology changes to the connector.
    assert chain.edges[alpha, beta]['bond_order'] == 2
    assert removed <= set(monomer)


@pytest.mark.parametrize('linkers', [
    ['4-O-beta', REVERSE], ['biphenyl-ether-5-O-4', REVERSE],
    [REVERSE, REVERSE], [REVERSE, '4-O-beta'], [REVERSE, 'resinol-beta-beta'],
    [REVERSE, DIOL],
])
def test_reverse_growth_preserves_units_and_product_geometry(tmp_path, linkers):
    graph = builder_for(tmp_path, ['S'] + ['G'] * len(linkers), linkers).run()
    assert {data['monomer_id'] for _, data in graph.nodes(data=True)} == set(range(len(linkers) + 1))
    assert_product_geometry(graph)


@pytest.mark.parametrize('existing_kind', 'HGS')
def test_reverse_recipe_rejects_incoming_s_at_validation(tmp_path, existing_kind):
    with pytest.raises(ValueError, match='requires incoming H or G'):
        builder_for(tmp_path, [existing_kind, 'S'], [REVERSE]).validate_recipe()


@pytest.mark.parametrize('monomers,linkers', [
    (['G', 'G', 'G'], ['beta-O-4', REVERSE]),
    (['G', 'G', 'G'], [FORWARD, REVERSE]),
    (['G', 'G', 'G'], ['resinol-beta-beta', REVERSE]),
    (['G', 'G', 'G'], [DIOL, REVERSE]),
    (['G', ['G', 'G'], 'G'], [DIBENZODIOXOCIN, REVERSE]),
    (['G', 'G', 'G', 'G'], ['beta-O-4', 'spirodienone-beta-1', REVERSE]),
    (['G', 'G', 'G'], [REVERSE, 'beta-O-4']),
    (['G', 'G', 'G'], [REVERSE, FORWARD]),
    (['G', 'G', 'G'], [REVERSE, 'biphenyl-ether-5-O-4']),
    (['G', 'G', ['G', 'G']], [REVERSE, DIBENZODIOXOCIN]),
])
def test_reverse_recipe_rejects_consumed_sites_at_validation(tmp_path, monomers, linkers):
    with pytest.raises(ValueError, match='already occupied'):
        builder_for(tmp_path, monomers, linkers).validate_recipe()


def test_reverse_cli_writes_xyz(tmp_path, monkeypatch):
    from MakroLyzer import MakroLyzer

    builder_for(tmp_path, ['G', 'G'], [REVERSE])
    output = tmp_path / 'phenylcoumaran.xyz'
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', str(tmp_path / 'phenylcoumaran.json'),
                                   '--lignin-file', str(output)])
    MakroLyzer.main()
    rows = output.read_text().splitlines()
    # G/G phenylcoumaran is C20H22O6, after loss of two hydrogens.
    assert int(rows[0]) == 48
    assert len(rows[2:]) == 48
