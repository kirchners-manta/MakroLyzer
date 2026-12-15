"""Exercise graph reuse and rebuilding through real trajectory CLI workflows."""

import sys

import numpy as np
import pytest

from MakroLyzer.MakroLyzer import main
from MakroLyzer.dynamic_modules.RMSD import RMSDAnalyzer
from MakroLyzer.input_handling import readInput
from MakroLyzer.modify_modules.SubgraphPrint import SubgraphPrintModifier
from MakroLyzer.structure_modules.ChemicalFormula import ChemicalFormulaAnalyzer
from MakroLyzer.structure_modules.EndToEndDistance import EndToEndDistanceAnalyzer


@pytest.fixture
def changing_chain(tmp_path):
    """Write three carbon atoms whose last bond breaks and reforms (Å)."""
    path = tmp_path / 'changing.xyz'
    # Selected frames 1,3,5,7,9 start bonded; skipped frame 0 starts disconnected.
    positions = [9., 2.8, 2.8, 4.5, 2.8, 6., 2.8, 2.8, 2.8, 4.5, 2.8]
    path.write_text(''.join(
        f'3\nframe {i}\nC 0 0 0\nC 1.4 0 0\nC {x} 0 0\n'
        for i, x in enumerate(positions)))
    return path


def observe_compute(monkeypatch, analyzer_class):
    """Record real analyzer inputs/results while retaining their calculations."""
    observations = []
    compute = analyzer_class.compute

    def record(self, graph):
        result = compute(self, graph)
        coordinates = graph.get_all_coordinates()[1].copy() if graph else np.empty((0, 3))
        observations.append((graph, graph.number_of_edges(),
                             coordinates, result))
        return result

    monkeypatch.setattr(analyzer_class, 'compute', record)
    return observations


@pytest.mark.parametrize('pipeline', ['structure', 'dynamic'])
@pytest.mark.parametrize('options,edges,builds', [
    ([], [2, 2, 2, 2, 2], 1),
    (['--rebuild-topology-every', '2'], [2, 2, 1, 1, 1], 3),
    (['--rebuild-topology-every', '1'], [2, 1, 1, 2, 1], 5),
])
def test_cli_reuses_graph_and_updates_coordinates_after_frame_selection(
        changing_chain, tmp_path, monkeypatch, pipeline, options, edges, builds):
    """Check actual connectivity, graph reuse and motion in both pipelines."""
    analyzer = ChemicalFormulaAnalyzer if pipeline == 'structure' else RMSDAnalyzer
    observed = observe_compute(monkeypatch, analyzer)
    command = ['MakroLyzer', '-xyz', str(changing_chain),
               '--formula' if pipeline == 'structure' else '--RMSD',
               '-startStep', '1', '-endStep', '9', '-nth', '2',
               '-o', str(tmp_path / 'output')] + options
    if pipeline == 'dynamic':
        # XYZ dynamic analysis needs a periodic box for trajectory unwrapping.
        command += ['-bs', '100']
    monkeypatch.setattr(sys, 'argv', command)
    main()
    assert [entry[1] for entry in observed] == edges
    assert len({id(entry[0]) for entry in observed}) == builds
    np.testing.assert_allclose([entry[2][2, 0] for entry in observed],
                               [2.8, 4.5, 6., 2.8, 4.5])


@pytest.mark.parametrize('options,node_counts', [
    ([], [3, 3, 3, 3, 3]),
    (['--rebuild-topology-every', '2'], [3, 3, 0, 0, 0]),
    (['--rebuild-topology-every', '1'], [3, 0, 0, 3, 0]),
])
def test_molecule_selection_is_refreshed_when_topology_rebuilds(
        changing_chain, tmp_path, monkeypatch, options, node_counts):
    """A broken C3 chain stops matching C3 at the next scheduled rebuild."""
    observed = observe_compute(monkeypatch, ChemicalFormulaAnalyzer)
    monkeypatch.setattr(sys, 'argv', [
        'MakroLyzer', '-xyz', str(changing_chain), '--formula', '-sel', 'C3',
        '-startStep', '1', '-endStep', '9', '-nth', '2',
        '-o', str(tmp_path / 'output')] + options)
    main()
    assert [len(entry[0]) for entry in observed] == node_counts


@pytest.mark.parametrize('options,last_distances', [
    ([], [17.]),
    (['--rebuild-topology-every', '2'], [1.4, 1.4]),
])
def test_rebuilding_refreshes_backbone_without_restarting_analyzer(
        tmp_path, monkeypatch, options, last_distances):
    """Splitting a chain changes its endpoints while retaining all output frames."""
    path = tmp_path / 'backbone.xyz'
    positions = np.arange(8) * 1.4
    broken = positions + np.array([0.] * 4 + [10.] * 4)
    path.write_text(''.join('8\nframe\n' + ''.join(
        f'C {x} 0 0\n' for x in coordinates)
        for coordinates in [positions, broken, broken]))
    observed = observe_compute(monkeypatch, EndToEndDistanceAnalyzer)
    out = tmp_path / 'output'
    monkeypatch.setattr(sys, 'argv', [
        'MakroLyzer', '-xyz', str(path), '-e2e', '-o', str(out)] + options)
    main()
    np.testing.assert_allclose(observed[0][3], [7.])
    np.testing.assert_allclose(observed[1][3], [17.])
    np.testing.assert_allclose(observed[2][3], last_distances)
    assert len((out / 'endToEndDistances.csv').read_text().splitlines()) == 4


@pytest.mark.parametrize('options', [
    ['--rebuild-topology-every', '0'],
    ['--rebuild-topology-every', '-2'],
    ['--rebuild-topology-every', '1.5'],
    ['--rebuild-topology-every'],
    ['--static-topology'],
])
def test_cli_rejects_invalid_topology_options(monkeypatch, options):
    """Invalid intervals and the removed keyword fail at argument parsing."""
    monkeypatch.setattr(sys, 'argv', ['MakroLyzer', '-xyz', 'input.xyz'] + options)
    with pytest.raises(SystemExit) as exc:
        readInput.readCommandLine()
    assert exc.value.code == 2


@pytest.mark.parametrize('options', [[], ['--rebuild-topology-every', '2']])
def test_modification_rebuilds_every_processed_frame(
        changing_chain, tmp_path, monkeypatch, options):
    """Analysis topology options must never retain a modifier's edited graph."""
    observed = observe_compute(monkeypatch, SubgraphPrintModifier)
    monkeypatch.setattr(sys, 'argv', [
        'MakroLyzer', '-xyz', str(changing_chain), '-sub',
        '-startStep', '1', '-endStep', '9', '-nth', '2',
        '-o', str(tmp_path / 'output')] + options)
    main()
    assert [entry[1] for entry in observed] == [2, 1, 1, 2, 1]
    assert len({id(entry[0]) for entry in observed}) == 5


def test_dynamic_rebuild_keeps_atom_identity_validation(
        changing_chain, tmp_path, monkeypatch, capsys):
    """Rebuilding must not reset RMSD's reference and hide a changed selection."""
    monkeypatch.setattr(sys, 'argv', [
        'MakroLyzer', '-xyz', str(changing_chain), '--RMSD', '-bs', '100',
        '-startStep', '1', '-endStep', '5', '-nth', '2', '-sel', 'C3', 'C2',
        '--rebuild-topology-every', '1', '-o', str(tmp_path / 'output')])
    with pytest.raises(SystemExit) as exc:
        main()
    assert exc.value.code == 1
    assert 'identities' in capsys.readouterr().out
