import pytest

from MakroLyzer.input_handling import checkInput
from MakroLyzer.input_handling import inputHandlingMain
from MakroLyzer.input_handling import readInput


def _base_args():
    return {
        'xyzFile': None,
        'lmpFile': None,
        'patternFile': None,
    }


class TestCheckInput:
    def test_xyz_file_valid(self, tmp_path):
        xyz_path = tmp_path / "traj.xyz"
        xyz_path.write_text("1\nC 0 0 0\n")

        args = _base_args()
        args['xyzFile'] = str(xyz_path)

        checkInput.checkInput(args)

    def test_xyz_file_missing(self):
        args = _base_args()
        args['xyzFile'] = "missing.xyz"

        with pytest.raises(checkInput.FileNotFoundError):
            checkInput.checkInput(args)

    def test_xyz_file_invalid_extension(self, tmp_path):
        bad_path = tmp_path / "traj.txt"
        bad_path.write_text("data")

        args = _base_args()
        args['xyzFile'] = str(bad_path)

        with pytest.raises(checkInput.InvalidFileFormatError):
            checkInput.checkInput(args)

    def test_xyz_file_empty(self, tmp_path):
        empty_path = tmp_path / "empty.xyz"
        empty_path.write_text("")

        args = _base_args()
        args['xyzFile'] = str(empty_path)

        with pytest.raises(checkInput.EmptyFileError):
            checkInput.checkInput(args)

    def test_pattern_file_valid(self, tmp_path):
        pattern_path = tmp_path / "patterns.txt"
        pattern_path.write_text("[[C,C]]\n")

        args = _base_args()
        args['patternFile'] = str(pattern_path)

        checkInput.checkInput(args)


class TestInputHandlingMain:
    def test_main_flags_analyzer_and_modifier(self, monkeypatch):
        args = {
            'xyzFile': "traj.xyz",
            'lmpFile': None,
            'nthStep': 1,
            'BoxSize': None,
            'hydrogenBonds': None,
            'anisotropyFactor': None,
            'asphericityParameter': None,
            'radiusOfGyration': None,
            'NoSubgraphs': None,
            'endToEndDistance': None,
            'orderParameter': None,
            'formula': None,
            'Ramachandran': None,
            'patternFile': None,
            'saturation': None,
            'subgraph_coords': None,
        }

        monkeypatch.setattr(inputHandlingMain.readInput, 'readCommandLine', lambda: args)
        monkeypatch.setattr(inputHandlingMain.checkInput, 'checkInput', lambda a: None)

        analyzer, dynamic_analyzer, modifier, builder, returned = inputHandlingMain.main(None)
        assert analyzer is False
        assert dynamic_analyzer is False
        assert modifier is False
        assert builder is False
        assert returned == args

        args['anisotropyFactor'] = True
        args['patternFile'] = "patterns.txt"

        analyzer, dynamic_analyzer, modifier, builder, returned = inputHandlingMain.main(None)
        assert analyzer is True
        assert dynamic_analyzer is False
        assert modifier is True
        assert builder is False
        assert returned == args

    def test_main_exits_on_invalid_input(self, monkeypatch, capsys):
        args = _base_args()
        args['xyzFile'] = "missing.xyz"

        def _raise(_args):
            raise checkInput.FileNotFoundError("XYZ file 'missing.xyz' not found.")

        monkeypatch.setattr(inputHandlingMain.readInput, 'readCommandLine', lambda: args)
        monkeypatch.setattr(inputHandlingMain.checkInput, 'checkInput', _raise)

        with pytest.raises(SystemExit) as exc:
            inputHandlingMain.main(None)

        captured = capsys.readouterr()
        assert "XYZ file 'missing.xyz' not found." in captured.out
        assert exc.value.code == 1


class TestReadInputParsers:
    def test_ring_cycle_size_single_and_range(self):
        assert readInput.RingCycleSize("6") == 6
        assert readInput.RingCycleSize("[4,7]") == (4, 7)

    def test_ring_cycle_size_minimum_three(self):
        with pytest.raises(Exception, match="Minimum ring size is 3."):
            readInput.RingCycleSize("2")
        with pytest.raises(Exception, match="Minimum ring size is 3."):
            readInput.RingCycleSize("[2,7]")


@pytest.mark.parametrize('flag', ['-MSD', '--MSD'])
def test_msd_requires_explicit_timestep(monkeypatch, capsys, flag):
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-xyz', 'traj.xyz', flag, '10'])
    with pytest.raises(SystemExit) as exc:
        readInput.readCommandLine()
    assert exc.value.code == 2
    assert '--timestep is required when using --MSD' in capsys.readouterr().err


def test_msd_accepts_explicit_timestep(monkeypatch):
    monkeypatch.setattr('sys.argv', [
        'MakroLyzer', '-xyz', 'traj.xyz', '--MSD', '10', '--timestep', '0.5',
    ])
    args = readInput.readCommandLine()
    assert args['MSD'] == 10.
    assert args['timestep'] == .5


def test_timestep_optional_without_msd(monkeypatch):
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-xyz', 'traj.xyz'])
    args = readInput.readCommandLine()
    assert args['MSD'] is None
    assert args['timestep'] is None


@pytest.mark.parametrize('selection, message', [
    ({'startStep': -1}, '--startStep'),
    ({'endStep': -1}, '--endStep'),
    ({'startStep': 5, 'endStep': 4}, '--endStep'),
    ({'nthStep': 0}, '--nthStep'),
    ({'nthStep': -2}, '--nthStep'),
])
def test_invalid_frame_selection(selection, message):
    with pytest.raises(ValueError, match=message):
        checkInput.checkInput({**_base_args(), **selection})


@pytest.mark.parametrize('selection', [
    {}, {'startStep': 0, 'endStep': 0},
    {'startStep': 5, 'endStep': 5}, {'startStep': 5, 'endStep': None},
])
def test_valid_frame_selection(selection):
    checkInput.checkInput({**_base_args(), **selection})


def test_frame_selection_defaults(monkeypatch):
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-xyz', 'traj.xyz'])
    args = readInput.readCommandLine()
    assert args['startStep'] == 0
    assert args['endStep'] is None


@pytest.mark.parametrize('module_name, registry', [
    ('MakroLyzer.structure_modules.structureAnalysisMain', 'ANALYZERS_REGISTRATION'),
    ('MakroLyzer.dynamic_modules.dynamicAnalysisMain', 'ANALYZERS_REGISTRATION'),
    ('MakroLyzer.modify_modules.structureModificationMain', 'MODIFIERS_REGISTRATION'),
])
@pytest.mark.parametrize('selection, expected', [
    ({}, list(range(8))),
    ({'startStep': 3}, [3, 4, 5, 6, 7]),
    ({'startStep': 1, 'endStep': 5, 'nthStep': 2}, [1, 3, 5]),
    ({'startStep': 0, 'endStep': 0}, [0]),
])
def test_frame_selection_in_main(monkeypatch, module_name, registry, selection, expected):
    import importlib
    from unittest.mock import Mock

    module = importlib.import_module(module_name)
    analyzer = Mock()
    analyzer.requires_full_graph = False
    monkeypatch.setattr(module, registry, {'test': lambda *a, **kw: analyzer})
    monkeypatch.setattr(module.readXYZ, 'readXYZ', lambda *a, **kw: iter(range(8)))
    monkeypatch.setattr(module.estimateFrames.EstimateFrames, 'estimateFramesXYZ', lambda p: 8)
    monkeypatch.setattr(module.graphs, 'GraphManager', Mock())
    module.main({'xyzFile': 'traj.xyz', 'orderParameter': None, **selection})
    assert [call.args[1] for call in analyzer.run.call_args_list] == expected


@pytest.mark.parametrize('flag', ['-buildLignin', '--buildLigninFile', '--lignin'])
def test_builder_without_trajectory(monkeypatch, flag):
    monkeypatch.setattr('sys.argv', ['MakroLyzer', flag, 'recipe.json'])
    args = readInput.readCommandLine()
    assert args['lignin'] == 'recipe.json'
    assert args['lignin_file'] == 'lignin.xyz'
    assert inputHandlingMain.main(None)[:4] == (False, False, False, True)


def test_analysis_still_requires_input_with_builder(monkeypatch):
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', 'recipe.json', '-Rg'])
    with pytest.raises(SystemExit):
        inputHandlingMain.main(None)


def test_no_input_without_builder(monkeypatch):
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-Rg'])
    with pytest.raises(SystemExit) as exc:
        readInput.readCommandLine()
    assert exc.value.code == 2


def test_entry_point_dispatches_builder(monkeypatch):
    from unittest.mock import Mock
    from MakroLyzer import MakroLyzer

    args = {'lignin': 'recipe.json'}
    monkeypatch.setattr(MakroLyzer.inputHandlingMain, 'main',
                        lambda argv: (False, False, False, True, args))
    run_builder = Mock(return_value={})  # BuilderMain returns a registry-keyed result dictionary.
    monkeypatch.setattr(MakroLyzer.BuilderMain, 'main', run_builder)
    MakroLyzer.main()
    run_builder.assert_called_once_with(args)
