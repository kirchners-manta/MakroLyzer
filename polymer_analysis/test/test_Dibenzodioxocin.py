"""Exercise dibenzodioxocin construction with intact monolignol templates."""

from collections import Counter
from itertools import product

import numpy as np
import pytest

import networkx as nx

from MakroLyzer.builder_modules.ligninConnectionLogic import dibenzodioxocin_5_5_4_O_beta as logic
from MakroLyzer.builder_modules.ligninBuilder import LigninBuilder


def test_dibenzodioxocin_connector_closes_the_trimer(tmp_path):
    """The two phenolic oxygens must survive as the cyclic ether bridges."""
    recipe = tmp_path / 'seed.json'
    recipe.write_text('{"monomer": ["G"], "linker": []}')
    builder = LigninBuilder(recipe)
    chain = builder.load_monomer('G')
    first = builder.load_monomer('G', monomer_id=1, start_index=max(chain) + 1)
    second = builder.load_monomer('G', monomer_id=2, start_index=max(first) + 1)
    originals = [graph.copy() for graph in (chain, first, second)]
    result = logic.connect_dibenzodioxocin_5_5_4_O_beta(chain, first, second, 0)
    atom = lambda label, identity: logic._find_attachment_atom(result, label, identity)
    assert Counter(data['element'] for _, data in result.nodes(data=True)) == Counter(C=30, H=32, O=9)
    assert nx.is_connected(result)
    for left, right in [(atom('C_5', 0), atom('C_5', 1)),
                        (atom('O_4', 0), atom('C_a', 2)),
                        (atom('O_4', 1), atom('C_b', 2))]:
        assert result.edges[left, right]['bond_order'] == 1
    for node, data in result.nodes(data=True):
        assert sum(result.edges[node, other]['bond_order'] for other in result[node]) == {
            'C': 4, 'H': 1, 'O': 2,
        }[data['element']]
    for graph, original in zip((chain, first, second), originals):
        assert nx.utils.graphs_equal(graph, original)


def builder_for(tmp_path, monomers, linkers):
    """Use the JSON entry point, including two choices for a composite step."""
    import json

    recipe = tmp_path / 'dibenzodioxocin.json'
    recipe.write_text(json.dumps({'monomer': monomers, 'linker': linkers}))
    return LigninBuilder(recipe)


DIBENZODIOXOCIN = 'dibenzodioxocin-5-5/4-O-beta'


def assert_product_geometry(graph):
    """Check explicit valences and all relaxed bond lengths, in angstroms."""
    for node, data in graph.nodes(data=True):
        assert data['index'] == node
        assert data['degree'] == graph.degree(node)
        assert sum(graph.edges[node, other]['bond_order'] for other in graph[node]) == {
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
    assert graph.graph['uff_optimization']['converged']


@pytest.mark.parametrize('chain_kind,first_kind,bridge_kind', list(product('HG', 'HG', 'HGS')))
def test_recipe_chemistry_and_relaxed_geometry(tmp_path, chain_kind, first_kind, bridge_kind):
    """All twelve chemically eligible type assignments form a closed trimer."""
    graph = builder_for(tmp_path, [chain_kind, [first_kind, bridge_kind]], [DIBENZODIOXOCIN]).run()
    atom = lambda label, identity: logic._find_attachment_atom(graph, label, identity)
    formulas = {'H': Counter(C=9, H=10, O=2), 'G': Counter(C=10, H=12, O=3),
                'S': Counter(C=11, H=14, O=4)}
    expected = formulas[chain_kind] + formulas[first_kind] + formulas[bridge_kind] - Counter(H=4)
    assert Counter(data['element'] for _, data in graph.nodes(data=True)) == expected
    assert {data['monomer_id'] for _, data in graph.nodes(data=True)} == {0, 1, 2}
    assert nx.is_connected(graph)
    ring = [atom('C_5', 0), atom('C_5', 1), atom('C_4', 1), atom('O_4', 1),
            atom('C_b', 2), atom('C_a', 2), atom('O_4', 0), atom('C_4', 0)]
    assert len(set(ring)) == 8
    assert all(graph.has_edge(left, right) for left, right in zip(ring, ring[1:] + ring[:1]))
    assert set(graph[atom('O_4', 0)]) == {atom('C_4', 0), atom('C_a', 2)}
    assert set(graph[atom('O_4', 1)]) == {atom('C_4', 1), atom('C_b', 2)}
    assert graph.has_edge(atom('O_4', 2), atom('H_O4', 2))
    for identity in (0, 1, 2):
        assert graph.edges[atom('C_a', identity), atom('C_b', identity)]['bond_order'] == (1 if identity == 2 else 2)
    assert len([1 for _, _, data in graph.edges(data=True) if data.get('linkage') == DIBENZODIOXOCIN]) == 3
    assert_product_geometry(graph)


@pytest.mark.parametrize('monomers,linkers', [
    (['G', ['G', 'S'], 'G'], [DIBENZODIOXOCIN, 'beta-O-4']),
    (['G', ['G', 'G'], 'G'], [DIBENZODIOXOCIN, 'phenylcoumaran-beta-5']),
    (['G', ['G', 'G'], 'G'], [DIBENZODIOXOCIN, 'biphenyl-ether-5-O-4']),
    (['G', 'G', ['G', 'G']], ['resinol-beta-beta', DIBENZODIOXOCIN]),
    (['G', 'G', ['G', 'G']], ['phenylcoumaran-beta-5', DIBENZODIOXOCIN]),
    (['G', 'G', ['G', 'G']], ['1,2-diarylpropane-1,3-diol-beta-1', DIBENZODIOXOCIN]),
    (['G', 'G', ['G', 'G']], ['beta-O-4', DIBENZODIOXOCIN]),
    (['G', ['G', 'G'], ['H', 'S'], 'G'], [DIBENZODIOXOCIN, DIBENZODIOXOCIN, 'beta-O-4']),
])
def test_growth_preserves_units_and_targets_bridge(tmp_path, monomers, linkers):
    """Recipe steps and monomer identities diverge after a two-unit addition."""
    graph = builder_for(tmp_path, monomers, linkers).run()
    count = sum(len(choice) if isinstance(choice, list) else 1 for choice in monomers)
    assert {data['monomer_id'] for _, data in graph.nodes(data=True)} == set(range(count))
    assert nx.is_connected(graph)
    atom = lambda label, identity: logic._find_attachment_atom(graph, label, identity)
    assert_product_geometry(graph)
    if linkers[-1] == 'beta-O-4':
        assert graph.has_edge(atom('C_b', count - 1), atom('O_4', count - 2))


@pytest.mark.parametrize('monomers,linkers,match', [
    (['S', ['G', 'G']], [DIBENZODIOXOCIN], 'C5'),
    (['G', ['S', 'G']], [DIBENZODIOXOCIN], 'C5'),
    (['G', 'G'], [DIBENZODIOXOCIN], 'two incoming'),
    (['G', ['G']], [DIBENZODIOXOCIN], 'two incoming'),
    (['G', ['G', 'G', 'G']], [DIBENZODIOXOCIN], 'two incoming'),
    (['G', ['G', 'X']], [DIBENZODIOXOCIN], 'Unsupported monomer'),
    (['G', ['G', 'G']], ['beta-O-4'], 'Unsupported monomer'),
    (['G', ['G', 'G'], 'G'], [DIBENZODIOXOCIN, '4-O-beta'], 'already occupied'),
    (['G', ['G', 'G'], 'G'], [DIBENZODIOXOCIN, 'resinol-beta-beta'], 'already occupied'),
    (['G', ['G', 'S'], 'G'], [DIBENZODIOXOCIN, 'phenylcoumaran-beta-5'], 'free 5 position'),
    (['G', ['G', 'S'], ['G', 'G']], [DIBENZODIOXOCIN, DIBENZODIOXOCIN], 'C5'),
    (['G', 'G', ['G', 'G']], ['4-O-beta', DIBENZODIOXOCIN], 'already occupied'),
    (['G', 'G', ['G', 'G']], ['biphenyl-ether-5-O-4', DIBENZODIOXOCIN], 'already occupied'),
])
def test_invalid_recipes_fail_before_building(tmp_path, monomers, linkers, match):
    """Reject wrong composite input and unavailable sites at validation."""
    with pytest.raises(ValueError, match=match):
        builder_for(tmp_path, monomers, linkers).validate_recipe()


@pytest.mark.parametrize('rotation_vector', [[0, 0, 0], [np.pi, 0, 0], [0.7, -1.2, 2]])
def test_placement_protocol_with_rotated_templates(tmp_path, rotation_vector):
    """The seed follows the selected ring frame and leaves chain/topology intact."""
    builder = builder_for(tmp_path, ['G', ['G', 'S']], [DIBENZODIOXOCIN])
    chain = builder.load_monomer('G')
    first = builder.load_monomer('G', monomer_id=1, start_index=max(chain) + 1)
    second = builder.load_monomer('S', monomer_id=2, start_index=max(first) + 1)
    logic.rotate_nodes(chain, list(chain), logic.Rotation.from_rotvec(rotation_vector), np.zeros(3))
    logic.rotate_nodes(first, list(first), logic.Rotation.from_rotvec([1, 0.3, -0.5]), np.zeros(3))
    logic.rotate_nodes(second, list(second), logic.Rotation.from_rotvec([-0.8, 0.2, 1]), np.zeros(3))
    original_chain = chain.copy()
    originals = [graph.copy() for graph in (first, second)]
    find = logic._find_attachment_atom
    arguments = (find(chain, 'C_5', 0), find(chain, 'O_4', 0),
                 find(first, 'C_5', 1), find(first, 'O_4', 1),
                 find(second, 'C_a', 2), find(second, 'C_b', 2))
    logic.place_dibenzodioxocin_5_5_4_O_beta(chain, first, second, *arguments)
    assert nx.utils.graphs_equal(chain, original_chain)
    np.testing.assert_allclose(logic._coordinates(first, arguments[2]),
                               logic._coordinates(chain, find(chain, 'H_5', 0)), atol=1e-10)
    normal = logic.ring_normal(chain, 0)
    for graph, identity in ((first, 1), (second, 2)):
        assert abs(np.dot(normal, logic.ring_normal(graph, identity))) > 0.999
    vector = lambda left, right: logic.unit_vector(
        logic._coordinates(second, find(second, right, 2)) - logic._coordinates(second, find(second, left, 2)))
    assert np.dot(vector('C_b', 'C_g'), vector('C_a', 'C_1')) == pytest.approx(1)
    # Placement changes coordinates only, preserving every intraunit bond
    # length, including the gamma branch whose orientation was adjusted.
    for graph, original in zip((first, second), originals):
        assert set(graph) == set(original)
        assert dict(graph.edges) == dict(original.edges)
        for left, right in graph.edges:
            length = lambda g: np.linalg.norm(logic._coordinates(g, left) - logic._coordinates(g, right))
            assert length(graph) == pytest.approx(length(original))


@pytest.mark.parametrize('precursor', ['4-O-beta', 'biphenyl-ether-5-O-4'])
def test_connector_rejects_reachable_used_sites_without_changing_inputs(tmp_path, precursor):
    """Actual preceding growth consumes the required phenol or C5-H."""
    builder = builder_for(tmp_path, ['G', 'G'], [precursor])
    chain = builder.run()
    first = builder.load_monomer('G', monomer_id=2, start_index=max(chain) + 1)
    second = builder.load_monomer('G', monomer_id=3, start_index=max(first) + 1)
    originals = [graph.copy() for graph in (chain, first, second)]
    with pytest.raises(ValueError, match='free C5-H and phenolic O4-H'):
        logic.connect_dibenzodioxocin_5_5_4_O_beta(chain, first, second, 1)
    for graph, original in zip((chain, first, second), originals):
        assert nx.utils.graphs_equal(graph, original)


def test_edit_is_coordinate_independent_and_retains_ether_oxygens(tmp_path):
    """The topology hook works without geometry, preparing only four H losses."""
    builder = builder_for(tmp_path, ['G', ['H', 'S']], [DIBENZODIOXOCIN])
    graphs = [builder.load_monomer('G')]
    for identity, kind in enumerate(('H', 'S'), start=1):
        graphs.append(builder.load_monomer(kind, monomer_id=identity, start_index=max(graphs[-1]) + 1))
    find = logic._find_attachment_atom
    arguments = (find(graphs[0], 'C_5', 0), find(graphs[0], 'O_4', 0),
                 find(graphs[1], 'C_5', 1), find(graphs[1], 'O_4', 1),
                 find(graphs[2], 'C_a', 2), find(graphs[2], 'C_b', 2))
    for graph in graphs:
        for _, data in graph.nodes(data=True):
            for key in ('x', 'y', 'z'):
                del data[key]
    original_nodes = set().union(*graphs)
    removed = {find(graphs[identity], label, identity) for identity in (0, 1) for label in ('H_5', 'H_O4')}
    logic.edit_dibenzodioxocin_5_5_4_O_beta_topology(*graphs, *arguments)
    assert set().union(*graphs) == original_nodes - removed
    assert graphs[2].edges[arguments[4], arguments[5]]['bond_order'] == 1
    assert arguments[1] in graphs[0] and arguments[3] in graphs[1]


def test_dibenzodioxocin_cli_writes_xyz(tmp_path, monkeypatch):
    """Composite monomer input is accepted by the real command-line entry."""
    from MakroLyzer import MakroLyzer

    builder_for(tmp_path, ['G', ['G', 'G']], [DIBENZODIOXOCIN])
    output = tmp_path / 'trimer.xyz'
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', str(tmp_path / 'dibenzodioxocin.json'),
                                   '--lignin-file', str(output)])
    MakroLyzer.main()
    rows = output.read_text().splitlines()
    assert int(rows[0]) == 71  # C30H32O9: four H lost, no added/deleted oxygens.
    assert len(rows[2:]) == 71
