"""DNA topology and trajectory regressions through actual input files/readers."""

import sys

import MDAnalysis as mda
import numpy as np
import pytest

from MakroLyzer import graphs
from MakroLyzer.MakroLyzer import main
from MakroLyzer.input_handling import checkInput, inputHandlingMain
from MakroLyzer.input_handling.readGROMACS import readGROMACS
from MakroLyzer.structure_modules.DNAAxis import DNAAxisAnalyzer
from MakroLyzer.structure_modules.structureBase import OutputHandler, StructureAnalyzer


@pytest.fixture
def duplex(tmp_path):
    """Write a solvated toy duplex with repeated residue IDs on its two chains.

    Residues contain two different atom masses so COM tests cannot accidentally
    pass with geometric centers. Coordinates are in Å; strand B is antiparallel.
    """
    path = tmp_path / 'duplex.pdb'
    lines = []
    serial = 1
    for chain, x, zs in [('A', 0., [0., 4., 8.]), ('B', 8., [8., 4., 0.])]:
        for resid, z in enumerate(zs, 1):
            for name, element, delta in [('C2', 'C', 0.), ('O2', 'O', 1.)]:
                lines.append(
                    f'ATOM  {serial:5d} {name:>4}  DT {chain}{resid:4d}    '
                    f'{x + delta:8.3f}{0.:8.3f}{z:8.3f}'
                    f'{1.:6.2f}{0.:6.2f}          {element:>2}'
                )
                serial += 1
    lines.append(
        f'HETATM{serial:5d} {"O":>4} HOH W{1:4d}    '
        f'{30.:8.3f}{30.:8.3f}{30.:8.3f}{1.:6.2f}{0.:6.2f}          {"O":>2}'
    )
    path.write_text('\n'.join(lines + ['END']) + '\n')
    return path


def test_residue_metadata_survives_reader_graph_and_selection(duplex):
    """Keep topology identity independently of reused residue numbers and solvent."""
    frame = next(readGROMACS(duplex, dna_axis=True))
    assert frame['dna_strand'].tolist() == [0] * 6 + [1] * 6 + [-1]
    assert frame['residue_index'].tolist() == np.repeat(np.arange(6), 2).tolist() + [6]
    graph = graphs.GraphManager(frame)
    selected = graphs.GraphManager(graph.subgraph(range(12)))
    assert selected.nodes[0]['residue_index'] == 0
    assert selected.nodes[6]['residue_index'] == 3
    assert selected.nodes[6]['dna_strand'] == 1
    assert selected.nodes[0]['mass'] != selected.nodes[1]['mass']
    assert next(readGROMACS(duplex)).columns.tolist() == ['atom', 'x', 'y', 'z', 'index']


def test_explicit_strands_with_gro_topology(duplex, tmp_path):
    """GRO lacks chain IDs, so identify its two strands using residue indices."""
    universe = mda.Universe(str(duplex))
    gro = tmp_path / 'duplex.gro'
    universe.dimensions = [100., 100., 100., 90., 90., 90.]
    universe.atoms.write(str(gro))
    with pytest.warns(UserWarning, match='guessing elements'):
        frame = next(readGROMACS(gro, dna_axis=True,
                                strand_selections=['resindex 0:2', 'resindex 3:5']))
    assert frame['dna_strand'].tolist() == [0] * 6 + [1] * 6 + [-1]
    with pytest.warns(UserWarning, match='guessing elements'):
        with pytest.raises(ValueError, match='Cannot identify two DNA strands'):
            next(readGROMACS(gro, dna_axis=True))


def test_segment_ids_identify_strands_without_chain_ids(duplex, tmp_path):
    """Use explicit PDB segment labels when the chain columns are blank."""
    path = tmp_path / 'segments.pdb'
    lines = []
    for line in duplex.read_text().splitlines():
        if line.startswith(('ATOM', 'HETATM')):
            segment = {'A': 'DNA1', 'B': 'DNA2', 'W': 'WAT'}[line[21]]
            line = line[:21] + ' ' + line[22:72] + f'{segment:<4}' + line[76:]
        lines.append(line)
    path.write_text('\n'.join(lines) + '\n')
    frame = next(readGROMACS(path, dna_axis=True))
    assert frame['dna_strand'].tolist() == [0] * 6 + [1] * 6 + [-1]


def test_repeated_chain_ids_in_multiple_segments_require_selection(duplex, tmp_path):
    """Four strands must not silently collapse into two by repeated chain names."""
    path = tmp_path / 'two_duplexes.pdb'
    lines = []
    for segment in ('ONE', 'TWO'):
        for line in duplex.read_text().splitlines():
            if line.startswith('ATOM'):
                lines.append(line[:72] + f'{segment:<4}' + line[76:])
    path.write_text('\n'.join(lines + ['END']) + '\n')
    with pytest.raises(ValueError, match='Cannot identify two DNA strands'):
        next(readGROMACS(path, dna_axis=True))
    frame = next(readGROMACS(path, dna_axis=True, strand_selections=[
        'segid ONE and chainID A', 'segid ONE and chainID B']))
    assert frame['dna_strand'].tolist() == [0] * 6 + [1] * 6 + [-1] * 12
    result = DNAAxisAnalyzer(window=1).compute(graphs.GraphManager(frame))
    assert result.shape == (3, 3)
    np.testing.assert_allclose(result[:, 2], [0., 4., 8.])


@pytest.mark.parametrize('selections,message', [
    (['chainID A', 'chainID A'], 'disjoint'),
    (['chainID A', 'chainID Z'], 'nonempty'),
    (['chainID A', 'chainID W'], 'nucleic'),
    (['chainID A and name C2', 'chainID B'], 'whole residues'),
    (['chainID A', 'chainID B and resid 1:2'], 'same number'),
])
def test_invalid_strand_selections_rejected_by_reader(duplex, selections, message):
    with pytest.raises(ValueError, match=message):
        next(readGROMACS(duplex, dna_axis=True, strand_selections=selections))


def test_non_nucleic_topology_is_rejected(duplex, tmp_path):
    path = tmp_path / 'not_dna.pdb'
    path.write_text(duplex.read_text().replace(' DT ', 'ALA '))
    with pytest.raises(ValueError, match='requires nucleic residues'):
        next(readGROMACS(path, dna_axis=True))


@pytest.mark.parametrize('options,message', [
    ({'xyzFile': 'input.xyz', 'dnaAxis': 'dna.xyz'}, 'requires GRO/PDB'),
    ({'dna_strands': ['chainID A', 'chainID B']}, 'requires --dnaAxis'),
])
def test_invalid_input_options_fail_at_validation_boundary(options, message):
    args = dict(xyzFile=None, lmpFile=None, patternFile=None)
    args.update(options)
    with pytest.raises(ValueError, match=message):
        checkInput.checkInput(args)


def test_midpoints_use_mass_and_reverse_strand_order(duplex):
    """A straight duplex has a known mass-weighted centerline, without any offset."""
    graph = graphs.GraphManager(next(readGROMACS(duplex, dna_axis=True)))
    before = graph.get_all_coordinates()[1].copy()
    analyzer = DNAAxisAnalyzer(window=1)
    assert isinstance(analyzer, StructureAnalyzer)
    result = analyzer.compute(graph)
    mass_c = graph.nodes[0]['mass']
    mass_o = graph.nodes[1]['mass']
    expected_x = 4. + mass_o / (mass_c + mass_o)
    np.testing.assert_allclose(result, [[expected_x, 0., z] for z in [0., 4., 8.]])
    np.testing.assert_array_equal(graph.get_all_coordinates()[1], before)
    # The short-duplex window is clipped to 3; spatial reflection smooths the ends.
    np.testing.assert_allclose(DNAAxisAnalyzer().compute(graph)[:, 2], [8/3, 4., 16/3])


@pytest.mark.parametrize('mode', ['streaming', 'collect'])
def test_xyz_output_uses_shared_handler_and_preserves_existing_file(duplex, tmp_path, mode):
    graph = graphs.GraphManager(next(readGROMACS(duplex, dna_axis=True)))
    path = tmp_path / 'axis.xyz'
    path.write_text('existing data\n')
    analyzer = DNAAxisAnalyzer(OutputHandler(str(path), mode=mode), window=1)
    analyzer.initialize_output()
    analyzer.run(graph, 2)
    analyzer.run(graph, 4)
    analyzer.finalize_output()
    assert path.read_text() == 'existing data\n'
    lines = (tmp_path / 'axis_1.xyz').read_text().splitlines()
    assert lines[0] == lines[5] == '3'
    assert 'frame 2' in lines[1] and 'frame 4' in lines[6]
    assert len(lines) == 10


@pytest.mark.parametrize('base_pairs', [1, 2, 3])
def test_standalone_pdb_cli_default_output_for_short_duplexes(
        duplex, tmp_path, monkeypatch, base_pairs):
    """Short duplexes keep one finite output point per pair after smoothing."""
    path = tmp_path / 'short.pdb'
    # Retain matching antiparallel residues, including the limiting one-pair case.
    lines = [line for line in duplex.read_text().splitlines()
             if line.startswith('ATOM') and (
                 (line[21] == 'A' and int(line[22:26]) <= base_pairs)
                 or (line[21] == 'B' and int(line[22:26]) > 3 - base_pairs))]
    path.write_text('\n'.join(lines + ['END']) + '\n')
    out = tmp_path / 'pdb_results'
    monkeypatch.setattr(sys, 'argv', [
        'MakroLyzer', '-pdb', str(path), '--dnaAxis', '-o', str(out)])
    main()
    output = (out / 'dna_axis.xyz').read_text().splitlines()
    assert output[0] == str(base_pairs)
    assert 'frame 0' in output[1]
    points = np.array([list(map(float, line.split()[1:])) for line in output[2:]])
    assert points.shape == (base_pairs, 3)
    assert np.isfinite(points).all()
    expected_z = {1: [0.], 2: [2., 2.], 3: [8/3, 4., 16/3]}[base_pairs]
    np.testing.assert_allclose(points[:, 2], expected_z, atol=1e-6)


@pytest.mark.parametrize('static', [False, True])
@pytest.mark.parametrize('extension', ['xtc', 'trr'])
def test_real_trajectory_cli_pipeline_and_coexisting_analyzer(duplex, tmp_path, monkeypatch, static, extension):
    """Use actual CLI parsing, readers, graph updates, registry and output routing."""
    universe = mda.Universe(str(duplex))
    trajectory = tmp_path / f'motion.{extension}'
    original = universe.atoms.positions.copy()
    universe.dimensions = [100., 100., 100., 90., 90., 90.]
    with mda.Writer(str(trajectory), n_atoms=len(universe.atoms)) as writer:
        for frame in range(5):
            universe.atoms.positions = original + [2. * frame, 0., 0.]
            universe.trajectory.ts.time = float(frame)
            writer.write(universe.atoms)
    universe.trajectory.close()
    out = tmp_path / 'results'
    command = ['MakroLyzer', f'-{extension}', str(trajectory), '-tpr', str(duplex),
               '--dnaAxis', 'axis.xyz', '--formula', '-o', str(out),
               '-startStep', '1', '-endStep', '3', '-nth', '2', '-sel', 'O']
    if not static:
        command.extend(['--rebuild-topology-every', '1'])
    monkeypatch.setattr(sys, 'argv', command)
    analyze, dynamic, modify, build, args = inputHandlingMain.main(None)
    assert analyze and not any([dynamic, modify, build])
    main()
    lines = (out / 'axis.xyz').read_text().splitlines()
    assert len(lines) == 10
    assert 'frame 1' in lines[1] and 'frame 3' in lines[6]
    first = np.array([list(map(float, line.split()[1:])) for line in lines[2:5]])
    second = np.array([list(map(float, line.split()[1:])) for line in lines[7:10]])
    np.testing.assert_allclose(second - first, np.tile([4., 0., 0.], (3, 1)), atol=1e-4)
    assert (out / 'chemicalFormulas.csv').exists()
