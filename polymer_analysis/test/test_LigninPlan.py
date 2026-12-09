"""Native plan round trips, validation and real branched-builder replay."""

from collections import Counter
from copy import deepcopy
import json

import networkx as nx
import numpy as np
import pytest

from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.BuilderBase import BuilderOutputHandler
from MakroLyzer.builder_modules.lignin.builder import LigninBuilder
from MakroLyzer.builder_modules.lignin.connections import LINKAGE_OPERATIONS
from MakroLyzer.builder_modules.lignin.growth import LigninStrand
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry
from MakroLyzer.builder_modules.lignin.helpers import clash_score
from MakroLyzer.builder_modules.lignin.plan import matching_atoms


ETHER = 'beta-O-4'
REVERSE = '4-O-beta'
ARYL = 'biphenyl-ether-4-O-5'
SPIRO = 'spirodienone-beta-1'


def branched():
    """The documented G1–G2–S3 main path, with G4–H5 branching from G2."""
    strand = LigninStrand('G', monomer_id=1, strand_id=7)
    strand.add(ETHER, 'G')
    strand.add(ETHER, 'S')
    strand.add(ARYL, 'G', target_id=2, start_branch=True)
    strand.add(REVERSE, 'H', target_id=4)
    return strand


def forbid_geometry(*args, **kwargs):
    pytest.fail('Saving/loading/validation called UFF.')


def assert_replayed(strand, graph):
    """Check native identities, chemistry, metadata and real relaxed geometry."""
    original = strand.graph
    assert set(graph) == set(original)
    assert Counter(data['element'] for _, data in graph.nodes(data=True)) == Counter(
        data['element'] for _, data in original.nodes(data=True))
    assert matching_atoms(original, graph) == {node: node for node in original}
    for node in original:
        assert {key: value for key, value in graph.nodes[node].items()
                if key not in ('x', 'y', 'z')} == dict(original.nodes[node])
    positions = np.array([[data[key] for key in ('x', 'y', 'z')]
                          for _, data in graph.nodes(data=True)])
    assert np.isfinite(positions).all()
    for left, right, data in graph.edges(data=True):
        a, b = graph.nodes[left], graph.nodes[right]
        distance = np.linalg.norm(np.array([a[key] - b[key] for key in ('x', 'y', 'z')]))
        if 'H' in {a['element'], b['element']}:
            assert 0.85 < distance < 1.2
        elif data['bond_order'] == 2:
            assert 1.1 < distance < 1.5
        else:
            assert 1.25 < distance < 1.75
    assert graph.graph['uff_optimization']['converged']
    assert graph.graph['lignin_plan'] == strand.to_dict()
    assert graph.graph['lignin_replay']['topology_verified']


def test_save_load_round_trip_and_continue_growth(tmp_path, monkeypatch):
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbid_geometry)
    strand = branched()
    path = strand.save(tmp_path / 'branched.json')
    recipe = json.loads(path.read_text())
    assert recipe['mode'] == 'lignin-plan' and recipe['schema_version'] == 1
    assert recipe['heads'] == {'main': 3, 'branches': [5]}
    assert recipe['topology']['atoms'] and recipe['topology']['bonds']
    loaded = LigninStrand.load(path)
    assert loaded.to_dict() == strand.to_dict()
    assert loaded.paths == strand.paths
    assert loaded.history == strand.history
    assert loaded.motifs == strand.motifs
    assert loaded.whole_branches == {1: (4, 5)}
    assert nx.utils.graphs_equal(loaded.graph, strand.graph)
    assert loaded.availability(5) == strand.availability(5)
    loaded.add(REVERSE, 'S', target_id=5)
    assert loaded.main_head == 3 and loaded.branch_heads == (6,)
    assert strand.branch_heads == (5,)
    loaded.save(tmp_path / 'continued.json')
    assert LigninStrand.load(tmp_path / 'continued.json').to_dict() == loaded.to_dict()


@pytest.mark.parametrize('linker', tuple(LINKAGE_OPERATIONS))
def test_round_trip_all_directional_motifs_without_geometry(linker, tmp_path, monkeypatch):
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbid_geometry)
    strand = LigninStrand('G', monomer_id=10)
    if linker == SPIRO:
        strand.add(ETHER, 'S')
    count = len(LINKAGE_OPERATIONS[linker].incoming_roles)
    strand.add(linker, ('G',) * count)
    path = strand.save(tmp_path / 'motif.json')
    loaded = LigninStrand.load(path)
    assert loaded.to_dict() == strand.to_dict()
    assert loaded.motifs[-1].participants == strand.motifs[-1].participants
    assert loaded.main_head == max(loaded.monomers)


def test_restore_saved_attributes_not_just_the_reconstructed_history(monkeypatch):
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbid_geometry)
    data = branched().to_dict()
    data['topology']['data']['notes'] = {'source': ['saved graph']}
    data['topology']['atoms'][0]['data']['annotation'] = {'label': 'retained'}
    data['topology']['bonds'][0]['data']['annotation'] = 'retained bond'
    loaded = LigninStrand.from_dict(data)
    assert loaded.to_dict() == data
    data['topology']['data']['notes']['source'].append('external change')
    assert loaded.graph.graph['notes']['source'] == ['saved graph']


def test_save_protects_existing_files_and_dictionary_views_are_independent(tmp_path):
    strand = branched()
    path = strand.save(tmp_path / 'plan.json')
    before = path.read_text()
    with pytest.raises(FileExistsError):
        strand.save(path)
    assert path.read_text() == before
    exported = strand.to_dict()
    exported['steps'].clear()
    assert strand.history
    strand.save(path, overwrite=True)
    assert path.read_text() == before


def malformed(data, case):
    """Mutate external JSON at the actual load/validation boundary."""
    if case == 'version':
        data['schema_version'] = 999
    elif case == 'boolean_version':
        data['schema_version'] = True
    elif case == 'mode':
        data['mode'] = 'automatic-unknown'
    elif case == 'mixed_schema':
        data['monomer'] = ['G']
    elif case == 'seed':
        data['seed']['monomer_type'] = 'X'
    elif case == 'strand_id':
        data['strand_id'] = False
    elif case == 'step_list':
        data['steps'] = None
    elif case == 'unknown_linker':
        data['steps'][0]['linker'] = 'unknown'
    elif case == 'incoming_id':
        data['steps'][0]['incoming'][0][0] = 999
    elif case == 'floating_id':
        data['steps'][0]['incoming'][0][0] = float(data['steps'][0]['incoming'][0][0])
    elif case == 'target':
        data['steps'][0]['target_id'] = 999
    elif case == 'roles':
        data['steps'][0]['participants'][0][1] = 999
    elif case == 'head':
        data['heads']['main'] = 1
    elif case == 'path':
        data['paths'][-1]['attachment_id'] = 999
    elif case == 'motif':
        data['motifs'][0]['interunit_bonds'][0][0] = 999
    elif case == 'allocation':
        data['allocation']['next_atom_id'] = 0
    elif case == 'duplicate_atom':
        data['topology']['atoms'].append(deepcopy(data['topology']['atoms'][0]))
    elif case == 'dangling_bond':
        data['topology']['bonds'][0]['atoms'][0] = 99999
    elif case == 'duplicate_bond':
        data['topology']['bonds'].append(deepcopy(data['topology']['bonds'][0]))
    elif case == 'missing_bond':
        data['topology']['bonds'].pop()
    elif case == 'bond_order':
        data['topology']['bonds'][0]['data']['bond_order'] = 3
    elif case == 'degree':
        data['topology']['atoms'][0]['data']['degree'] = 999
    elif case == 'element':
        del data['topology']['atoms'][0]['data']['element']
    elif case == 'coordinates':
        data['topology']['atoms'][0]['data']['x'] = 0.0
    elif case == 'nan':
        data['topology']['data']['bad'] = float('nan')
    else:
        raise AssertionError(case)
    return data


@pytest.mark.parametrize('case', [
    'version', 'boolean_version', 'mode', 'mixed_schema', 'seed', 'strand_id',
    'step_list', 'unknown_linker', 'incoming_id', 'floating_id', 'target', 'roles',
    'head', 'path', 'motif', 'allocation', 'duplicate_atom', 'dangling_bond',
    'duplicate_bond', 'missing_bond', 'bond_order', 'degree', 'element', 'coordinates', 'nan',
])
def test_invalid_saved_plans_rejected_before_geometry(case, tmp_path, monkeypatch):
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbid_geometry)
    data = malformed(branched().to_dict(), case)
    with pytest.raises(ValueError):
        LigninStrand.from_dict(data)
    # Exercise the same validation through the actual builder JSON boundary.
    path = tmp_path / 'invalid.json'
    path.write_text(json.dumps(data))
    with pytest.raises(ValueError):
        LigninBuilder(path).run()


@pytest.mark.parametrize('text', ['{', '[]', '{}'])
def test_invalid_json_and_missing_native_schema(text, tmp_path):
    path = tmp_path / 'invalid.json'
    path.write_text(text)
    with pytest.raises(ValueError):
        LigninStrand.load(path)


@pytest.mark.parametrize('linker', tuple(LINKAGE_OPERATIONS))
def test_real_3d_replay_of_every_directional_operation(linker, tmp_path):
    strand = LigninStrand('G', monomer_id=10, strand_id=3)
    if linker == SPIRO:
        strand.add(ETHER, 'G')
    strand.add(linker, ('G',) * len(LINKAGE_OPERATIONS[linker].incoming_roles))
    path = strand.save(tmp_path / 'motif.json')
    original_file = path.read_text()
    graph = LigninBuilder(path).run()
    assert_replayed(strand, graph)
    assert path.read_text() == original_file


def test_real_branched_replay_uses_older_target_and_preserves_heads(tmp_path):
    strand = branched()
    path = strand.save(tmp_path / 'branched.json')
    graph = LigninBuilder(path).run()
    assert_replayed(strand, graph)
    assert graph.graph['lignin_plan']['heads'] == {'main': 3, 'branches': [5]}


def test_replay_nested_whole_branch_after_reload_and_continue(tmp_path):
    strand = LigninStrand('G', monomer_id=1)
    for _ in range(3):
        strand.add(ETHER, 'G')
    strand.add(ARYL, 'G', target_id=2, start_branch=True)  # 5
    strand.add(REVERSE, 'G', target_id=5)  # 6
    strand.add(REVERSE, 'G', target_id=6)  # 7
    path = strand.save(tmp_path / 'partial.json')
    strand = LigninStrand.load(path)
    strand.add(ARYL, 'G', target_id=6, start_branch=True)  # 8
    strand.add(REVERSE, 'G', target_id=8)  # 9
    assert strand.whole_branches == {1: (5, 6, 7, 8, 9)}
    path = strand.save(tmp_path / 'nested.json')
    graph = LigninBuilder(path).run()
    assert_replayed(strand, graph)
    assert graph.graph['lignin_plan']['heads'] == {'main': 4, 'branches': [7, 9]}


@pytest.mark.parametrize('nested', [False, True])
def test_branched_placement_avoids_contacts_before_uff(tmp_path, monkeypatch, nested):
    """Replay real branch plans and check seeds before UFF can hide overlaps."""
    strand = branched()
    if nested:
        strand = LigninStrand('G', monomer_id=1)
        for _ in range(3):
            strand.add(ETHER, 'G')
        strand.add(ARYL, 'G', target_id=2, start_branch=True)
        strand.add(REVERSE, 'G', target_id=5)
        strand.add(REVERSE, 'G', target_id=6)
        strand.add(ARYL, 'G', target_id=6, start_branch=True)
        strand.add(REVERSE, 'G', target_id=8)
    connect = LigninBuilder._connect_monomers

    def check_seed(builder, chain, linker, incoming, *, chain_monomer_id):
        """Run the production connector, then measure its unrelaxed product."""
        result = connect(builder, chain, linker, incoming,
                         chain_monomer_id=chain_monomer_id)
        if linker in (ARYL, ETHER):
            fixed = set(chain) & set(result)
            moving = set(result) - fixed  # Include the newly seeded alpha OH.
            # Match the placement scorer: exempt only pairs within three bonds
            # across the attachment, retaining contacts to other branch units.
            excluded = {(left, right) for left in fixed for right in
                        nx.single_source_shortest_path_length(result, left, cutoff=3)
                        if right in moving}
            assert clash_score(result.subgraph(fixed), result.subgraph(moving), excluded) == 0
            for node in fixed:
                assert [result.nodes[node][key] for key in ('x', 'y', 'z')] == [
                    chain.nodes[node][key] for key in ('x', 'y', 'z')]
            # Rigid placement preserves incoming distances and the prescribed
            # 1.42 angstrom ether bond even when the attachment direction tilts.
            retained = sorted(set(incoming) & moving)
            before = np.array([[incoming.nodes[node][key] for key in ('x', 'y', 'z')]
                               for node in retained])
            after = np.array([[result.nodes[node][key] for key in ('x', 'y', 'z')]
                              for node in retained])
            np.testing.assert_allclose(np.linalg.norm(after[:, None] - after, axis=2),
                                       np.linalg.norm(before[:, None] - before, axis=2), atol=1e-10)
            for left, right in result.edges:
                if (left in fixed and right in moving) or (left in moving and right in fixed):
                    distance = np.linalg.norm([result.nodes[left][key] - result.nodes[right][key]
                                               for key in ('x', 'y', 'z')])
                    assert distance == pytest.approx(1.42)
        return result

    monkeypatch.setattr(LigninBuilder, '_connect_monomers', check_seed)
    graph = LigninBuilder(strand.save(tmp_path / 'branch.json')).run()
    assert_replayed(strand, graph)
    assert validate_geometry(graph)['valid']


def test_saved_seed_without_additions_builds_normally(tmp_path):
    strand = LigninStrand('S', monomer_id=8)
    graph = LigninBuilder(strand.save(tmp_path / 'seed.json')).run()
    assert_replayed(strand, graph)


def test_native_plan_uses_actual_sites_instead_of_adjacent_linker_exclusions(tmp_path):
    strand = LigninStrand('G')
    strand.add(ETHER, 'G')
    # Consecutive beta-O-4 / 4-O-beta is forbidden on the latest unit but
    # allowed here: this explicitly targets unit zero's unused beta side.
    strand.add(REVERSE, 'S', target_id=0, start_branch=True)
    graph = LigninBuilder(strand.save(tmp_path / 'sites.json')).run()
    assert_replayed(strand, graph)


def test_cli_accepts_saved_branched_plan_and_writes_xyz(tmp_path, monkeypatch):
    from MakroLyzer import MakroLyzer

    strand = branched()
    path = strand.save(tmp_path / 'branched.json')
    output = tmp_path / 'branched.xyz'
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', str(path),
                                   '--lignin-file', str(output)])
    MakroLyzer.main()
    rows = output.read_text().splitlines()
    assert int(rows[0]) == len(strand.graph)
    assert len(rows[2:]) == len(strand.graph)
    assert np.isfinite(np.array([row.split()[1:4] for row in rows[2:]], dtype=float)).all()


def test_failed_relaxation_keeps_plan_and_writes_no_xyz(tmp_path, monkeypatch):
    strand = LigninStrand('G')
    path = strand.save(tmp_path / 'plan.json')
    before = path.read_text()
    output = tmp_path / 'failed.xyz'

    def nonconverged(graph, max_iterations):
        result = graph.copy()
        result.graph['uff_optimization'] = {
            'converged': False, 'status': 1, 'initial_energy': 20.0,
            'final_energy': 10.0, 'max_iterations': max_iterations,
        }
        return result

    monkeypatch.setattr(globalHelpers, 'optimize_structure', nonconverged)
    with pytest.raises(RuntimeError, match='did not converge'):
        LigninBuilder(path, BuilderOutputHandler(output)).run()
    assert not output.exists()
    assert path.read_text() == before


def test_matching_atoms_accepts_different_atom_allocation():
    strand = branched()
    original = strand.graph
    actual = nx.relabel_nodes(original, {node: node + 1000 for node in original})
    assert matching_atoms(original, actual) == {node: node + 1000 for node in original}


def test_matching_atoms_rejects_a_different_valid_attachment_with_same_formula():
    strand = LigninStrand('G')
    strand.add(ETHER, 'G')
    strand.add(ETHER, 'G')
    other = strand.copy()
    strand.add(ARYL, 'G', target_id=0, start_branch=True)
    other.add(ARYL, 'G', target_id=1, start_branch=True)
    assert Counter(data['element'] for _, data in strand.graph.nodes(data=True)) == Counter(
        data['element'] for _, data in other.graph.nodes(data=True))
    # A different consumed C5-H is already a unit/site identity mismatch;
    # equal formula alone must not be accepted as proof of the same structure.
    with pytest.raises(ValueError, match='identities|connectivity'):
        matching_atoms(strand.graph, other.graph)
