"""Exercise editable TOML and readable run folders through the actual builder."""

from pathlib import Path
import re
from urllib.parse import unquote
from xml.etree import ElementTree as ET

import numpy as np
import pytest

from MakroLyzer.MakroLyzer import main
from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.lignin.builder import LigninBuilder
from MakroLyzer.builder_modules.lignin.ensemble import LigninEnsembleResult
from MakroLyzer.builder_modules.lignin.input import EXAMPLE_FILE, read_lignin_input, write_example
from MakroLyzer.builder_modules.lignin.connections import LINKAGE_OPERATIONS
from MakroLyzer.builder_modules.lignin.growth import LigninStrand
from MakroLyzer.builder_modules.lignin.output import draw_strand
from MakroLyzer.builder_modules.lignin.targets import LigninTargets


TOML_INPUT = '''# A small runnable input, with scientific targets and no JSON boilerplate.
[request]
total_units = 3
strand_count = 1
allowed_monomers = ["G"]
allowed_motifs = ["beta-O-4"]
[request.targets]
Mn = { value = 560, tolerance = 0.05, priority = 2.123456 }
[request.targets.composition]
G = { value = 1, tolerance = 0.05 }
[search]
seed = 7
candidate_limit = 2
keep = 1
proposal_limit = 100
[geometry]
attempts_per_strand = 1
max_candidates = 1
'''


def request(units=2, *, enabled=True):
    """Return a real target envelope with small search/geometry budgets."""
    return {'mode':'lignin-automatic', 'schema_version':1,
            'request': LigninTargets(units, 1, allowed_monomers=['G'],
                                    allowed_motifs=['beta-O-4']).to_dict(),
            'search':{'seed':7, 'candidate_limit':2, 'keep':1, 'proposal_limit':100},
            'geometry':{'enabled':enabled, 'attempts_per_strand':1, 'max_candidates':1}}


def positions(graph):
    return np.array([[data[key] for key in ('x', 'y', 'z')] for _,data in graph.nodes(data=True)])


def assert_links(folder):
    """Check report links and that exported strand plans match the reported candidate."""
    text = (folder/'report.md').read_text()
    for link in re.findall(r'\]\(([^)]+)\)',text):
        assert (folder/unquote(link)).is_file(), link
    histories = folder/'construction-histories'
    archive_path = next(path for path in histories.glob('*.json') if not path.stem.startswith('strand'))
    data = LigninEnsembleResult.load(archive_path).data
    selected = data['selected_candidate_id']
    candidate = (next(item for item in data['candidates'] if item['id'] == selected)
                 if selected is not None else next(iter(data['candidates']), None))
    plans = candidate['plans'] if candidate else []
    assert {path.name for path in histories.glob('strand*.json')} == {
        f"strand{plan['strand_id']}.json" for plan in plans}
    for plan in plans:
        restored = LigninStrand.load(histories/f"strand{plan['strand_id']}.json")
        assert restored.to_dict() == plan


def test_packaged_commented_example_is_valid_and_protected(tmp_path):
    example = write_example(tmp_path/'editable.toml')
    assert example.read_text() == EXAMPLE_FILE.read_text()
    assert '# Masses are in g/mol' in example.read_text()
    builder = LigninBuilder(example)
    builder.validate_recipe()
    assert builder._automatic['request']['total_units'] == 12
    with pytest.raises(FileExistsError):
        write_example(example)


def test_toml_and_equivalent_json_use_identical_validated_parameters(tmp_path):
    path = tmp_path/'settings.toml'
    path.write_text(TOML_INPUT)
    data = read_lignin_input(path)
    assert data['mode'] == 'lignin-automatic'
    assert data['request']['mode'] == 'lignin-targets'
    toml = LigninBuilder(path)
    json = LigninBuilder(data)
    toml.validate_recipe()
    json.validate_recipe()
    assert toml._automatic == json._automatic


def test_toml_ralph_rules_apply_to_search_and_saved_plans(tmp_path):
    """The request policy reaches search and survives loading its archive."""
    path = tmp_path / 'ralph.toml'
    path.write_text(TOML_INPUT.replace('[request]\n', '[request]\nralph-rules = true\n')
                    .replace('["beta-O-4"]', '["dibenzodioxocin-5-5/4-O-beta"]'))
    result = LigninBuilder(path, topology_only=True).run()
    assert result.status == 'topology_only'
    restored = LigninEnsembleResult.from_dict(result.data).data
    assert restored['request']['ralph-rules'] is True
    plan = LigninStrand.from_dict(restored['candidates'][0]['plans'][0])
    assert plan.ralph_rules and not plan.ralph_rule_violations()
    assert plan.motifs[0].name == 'dibenzodioxocin-5-5/4-O-beta'
    del restored['candidates'][0]['plans'][0]['ralph-rules']
    with pytest.raises(ValueError, match='retain ralph-rules'):
        LigninEnsembleResult.from_dict(restored)

    path.write_text(path.read_text().replace('ralph-rules = true', 'ralph-rules = 1'))
    with pytest.raises(ValueError, match='ralph-rules must be a boolean'):
        LigninBuilder(path).validate_recipe()


def test_real_cli_example_generation_and_toml_run(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr('sys.argv',['MakroLyzer','--lignin-example'])
    main()
    assert (tmp_path/'lignin.toml').read_text() == EXAMPLE_FILE.read_text()
    assert 'Created lignin.toml' in capsys.readouterr().out
    (tmp_path/'lignin.toml').write_text(TOML_INPUT)
    monkeypatch.setattr('sys.argv',['MakroLyzer','-buildLignin','lignin.toml',
                                    '--lignin-output-dir','my-run'])
    main()
    assert 'Lignin output: my-run\n' in capsys.readouterr().out
    folder = tmp_path/'my-run'
    assert {p.name for p in folder.iterdir()} == {
        'structures','structure-vis','report.md','info.txt','construction-histories'}
    result = LigninEnsembleResult.load(folder/'construction-histories'/'ensemble.json')
    assert result.status == 'complete'
    assert len(list((folder/'structures').glob('*.xyz'))) == 1
    assert len(list((folder/'structure-vis').glob('*.svg'))) == 2
    assert not list((folder/'structure-vis').glob('*.png'))
    text = (folder/'report.md').read_text()
    assert text.index('| Target |') < text.index('## Strand 0')
    assert '| Origin: G | 100% | 100% | 0 pp | ±5 pp | yes |' in text
    assert '| Mn (g/mol) | 560 | 572.607 | 12.607 | ±5% | yes | 2.123 |' in text
    for label in ('H/G/S composition', 'Motifs (counts)', 'Branching density'):
        assert label in text
    for label in ('Monomers and paths', 'Motif instances and interunit bonds',
                  'Construction history', 'Main head', 'Extra arms'):
        assert label not in text
    assert not re.search(r'\d+\.\d{4,}', text)
    # Compact display must preserve the complete plan and unrounded parameters.
    assert result.data['request']['targets']['Mn']['priority'] == 2.123456
    assert LigninStrand.from_dict(result.data['candidates'][0]['plans'][0]).history
    assert 'machine-readable archive' in (folder/'info.txt').read_text()
    assert_links(folder)
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin',
                                    str(folder/'construction-histories'/'strand0.json'),
                                    '--lignin-file', str(tmp_path/'rebuilt.xyz')])
    main()
    assert (tmp_path/'rebuilt.xyz').is_file()


def test_cli_toml_intermediate_iterations_are_reported_and_saved(tmp_path, monkeypatch):
    """Use the real CLI to enable staged optimization in a normal TOML run."""
    path = tmp_path/'staged.toml'
    path.write_text(TOML_INPUT + 'intermediate_iterations = 100\n')
    folder = tmp_path/'staged'
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', str(path),
                                    '--lignin-output-dir', str(folder)])
    main()
    result = LigninEnsembleResult.load(folder/'construction-histories'/'ensemble.json')
    assert result.status == 'complete'
    assert result.data['geometry']['settings']['intermediate_iterations'] == 100
    assert 'intermediate **100**, final **1500**' in (folder/'report.md').read_text()


def test_cli_toml_guarded_optimizer_is_reported_and_saved(tmp_path, monkeypatch):
    """The public TOML/CLI workflow exposes the experimental optimizer."""
    path = tmp_path/'guarded.toml'
    path.write_text(TOML_INPUT + 'optimizer = "guarded"\nintermediate_iterations = 100\n')
    folder = tmp_path/'guarded'
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '-buildLignin', str(path),
                                    '--lignin-output-dir', str(folder),
                                    '--builder-max-iterations', '2000'])
    main()
    result = LigninEnsembleResult.load(folder/'construction-histories'/'ensemble.json')
    assert result.status == 'complete'
    assert result.data['geometry']['settings']['optimizer'] == 'guarded'
    calls = result.data['geometry']['attempts'][0]['optimizations']
    assert next(call for call in calls if call['stage'] == 'final')['guarded_native_budgets'][0] == 2000
    report = (folder/'report.md').read_text()
    assert 'experimental guarded optimizer' in report
    assert 'Guarded work:' in report


def test_cli_example_copy_never_overwrites_a_user_file(tmp_path, monkeypatch):
    path = tmp_path/'mine.toml'
    path.write_text('# my existing settings')
    monkeypatch.setattr('sys.argv',['MakroLyzer','--lignin-example',str(path)])
    with pytest.raises(SystemExit) as exc:
        main()
    assert exc.value.code == 1
    assert path.read_text() == '# my existing settings'


def test_repeated_runs_preserve_the_entire_previous_folder(tmp_path):
    folder = tmp_path/'my-run'
    first = LigninBuilder(request(1), output_dir=folder).run()
    before = {p.relative_to(folder):p.read_bytes() for p in folder.rglob('*') if p.is_file()}
    second = LigninBuilder(request(1), output_dir=folder).run()
    assert {p.relative_to(folder):p.read_bytes() for p in folder.rglob('*') if p.is_file()} == before
    assert Path(first.data['outputs']['report']).parent == folder/'construction-histories'
    assert Path(second.data['outputs']['report']).parent == tmp_path/'my-run_1'/'construction-histories'
    assert_links(tmp_path/'my-run_1')


def test_svgs_and_markdown_exist_without_3d_optimization(tmp_path, monkeypatch):
    def forbidden(*args, **kwargs):
        pytest.fail('A topology-only output run called UFF.')
    monkeypatch.setattr(globalHelpers,'optimize_structure',forbidden)
    result = LigninBuilder(request(1,enabled=False),output_dir=tmp_path/'theory').run()
    assert result.status == 'topology_only'
    folder = tmp_path/'theory'
    assert list((folder/'structure-vis').glob('*.svg'))
    assert not list((folder/'structures').iterdir())
    text = (folder/'report.md').read_text()
    assert 'THEORETICAL' in text
    assert 'not defined' in text  # No motifs or whole branches, not fabricated zeros.
    assert_links(folder)


def test_exhausted_search_still_has_targets_and_an_output_guide(tmp_path):
    data = request(3)
    data['search']['proposal_limit'] = 0
    data['request']['targets'] = {'composition':{'G':{'value':1,'tolerance':.1}}}
    result = LigninBuilder(data,output_dir=tmp_path/'empty').run()
    assert result.status == 'search_exhausted'
    text = (tmp_path/'empty'/'report.md').read_text()
    assert 'No complete ensemble was found' in text
    assert '| Origin: G | 100% | not defined' in text
    assert '## Strand ' not in text
    assert not list((tmp_path/'empty'/'structures').iterdir())
    assert not list((tmp_path/'empty'/'structure-vis').iterdir())
    assert (tmp_path/'empty'/'info.txt').is_file()
    assert_links(tmp_path/'empty')


def test_failed_geometry_labels_theory_instead_of_claiming_realized_values(tmp_path,monkeypatch):
    original = globalHelpers._optimize_structure
    def nonconverged(graph,max_iterations=1500,**kwargs):
        result=original(graph,max_iterations,**kwargs)
        result.graph['uff_optimization'].update(converged=False,status=1)
        return result
    monkeypatch.setattr(globalHelpers,'_optimize_structure',nonconverged)
    result=LigninBuilder(request(1),output_dir=tmp_path/'failed').run()
    assert result.status == 'geometry_failed'
    text=(tmp_path/'failed'/'report.md').read_text()
    assert 'THEORETICAL' in text
    assert 'Realized ensemble' not in text
    assert '## Strand 0' in text
    assert not list((tmp_path/'failed'/'structures').iterdir())
    assert list((tmp_path/'failed'/'structure-vis').glob('*.svg'))
    assert_links(tmp_path/'failed')


def test_depictions_do_not_change_realized_coordinates_or_native_plans(tmp_path):
    result=LigninBuilder(request(3)).run()
    before=result.to_dict()
    xyz=positions(result.graphs[0])
    folder=result.write_run(tmp_path/'depiction')
    np.testing.assert_array_equal(positions(result.graphs[0]),xyz)
    assert result.data['candidates'] == before['candidates']
    assert result.data['coordinates'] == before['coordinates']
    assert LigninEnsembleResult.load(folder/'construction-histories'/'ensemble.json').data['coordinates'] == before['coordinates']


@pytest.mark.parametrize('linker',tuple(LINKAGE_OPERATIONS))
def test_svg_depicts_all_supported_directional_products_without_uff(linker,tmp_path,monkeypatch):
    strand=LigninStrand('G')
    if linker=='spirodienone-beta-1':
        strand.add('beta-O-4','G')
    count=len(LINKAGE_OPERATIONS[linker].incoming_roles)
    strand.add(linker,('G',)*count)
    before=strand.to_dict()
    def forbidden(*args,**kwargs):
        pytest.fail('2D drawing called UFF.')
    monkeypatch.setattr(globalHelpers,'optimize_structure',forbidden)
    path=tmp_path/'strand.svg'
    draw_strand(strand,path)
    root=ET.parse(path).getroot()
    assert root.tag=='{http://www.w3.org/2000/svg}svg'
    assert root.findall('.//{http://www.w3.org/2000/svg}path')
    assert strand.to_dict()==before


@pytest.mark.parametrize('text',[
    '[request]\ntotal_units=3\ntotal_units=4',
    '[request]\ntotal_units="three"\nstrand_count=1',
    '[request]\ntotal_units=3\nstrand_count=1\nmode="lignin-targets"',
    '[wrong]\ntotal_units=3',
    '[request]\ntotal_units=3\nstrand_count=1\n[search]\nunknown=5',
    '[request]\ntotal_units=3\nstrand_count=1\n[request.targets]\nD={value=1.5,tolerance=0.1}',
])
def test_invalid_toml_is_rejected_before_outputs_or_geometry(text,tmp_path,monkeypatch):
    path=tmp_path/'invalid.toml'
    path.write_text(text)
    def forbidden(*args,**kwargs):
        pytest.fail('Malformed input reached UFF.')
    monkeypatch.setattr(globalHelpers,'optimize_structure',forbidden)
    with pytest.raises(ValueError):
        LigninBuilder(path,output_dir=tmp_path/'result').run()
    assert not (tmp_path/'result').exists()


def test_custom_archive_name_stays_inside_run_folder(tmp_path):
    result=LigninBuilder(request(1),output_dir=tmp_path/'run',report_file='details.json').run()
    assert Path(result.data['outputs']['report'])==tmp_path/'run'/'construction-histories'/'details.json'
    assert 'details.json' in (tmp_path/'run'/'info.txt').read_text()
    assert_links(tmp_path/'run')


def test_multiple_theoretical_strands_have_individual_construction_plans(tmp_path):
    """Each molecule gets its own replayable plan even when geometry is skipped."""
    data = request(4, enabled=False)
    data['request']['strand_count'] = 2
    result = LigninBuilder(data, output_dir=tmp_path/'theory').run()
    assert result.status == 'topology_only'
    histories = tmp_path/'theory'/'construction-histories'
    assert {path.name for path in histories.iterdir()} == {'ensemble.json', 'strand0.json', 'strand1.json'}
    assert_links(tmp_path/'theory')


def test_custom_archive_cannot_overwrite_an_individual_plan(tmp_path):
    """Reject the reserved strand filename before creating a partial run folder."""
    result = LigninBuilder(request(1, enabled=False)).run()
    with pytest.raises(ValueError, match='reserved'):
        result.write_run(tmp_path/'run', archive_name='strand0.json')
    assert not (tmp_path/'run').exists()


@pytest.mark.parametrize('linker', list(LINKAGE_OPERATIONS))
def test_unit_diagram_preserves_real_motif_adjacencies(tmp_path, monkeypatch, linker):
    """All directional/composite motifs keep actual unit edges without UFF."""
    from MakroLyzer.builder_modules.lignin.schematics import unit_graph, draw_unit_schematic

    def forbidden(*args, **kwargs):
        pytest.fail('A topology schematic entered UFF.')
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbidden)
    strand = LigninStrand('G')
    if linker == 'spirodienone-beta-1':
        strand.add('beta-O-4', 'G')
    incoming = tuple('G' for _ in LINKAGE_OPERATIONS[linker].incoming_roles)
    strand.add(linker, incoming)
    before = strand.to_dict()
    graph = unit_graph(strand)
    atoms = strand.graph
    expected = {frozenset((atoms.nodes[a]['monomer_id'], atoms.nodes[b]['monomer_id']))
                for a, b in atoms.edges if atoms.nodes[a]['monomer_id'] != atoms.nodes[b]['monomer_id']}
    assert {frozenset(pair) for pair in graph.edges} == expected
    assert set(graph) == set(strand.monomers)
    assert all(attrs['motifs'] for _, _, attrs in graph.edges(data=True))
    svg = draw_unit_schematic(strand, tmp_path/'units.svg')
    root = ET.fromstring(svg.read_text())
    groups = {item.attrib.get('id', '') for item in root.iter()}
    assert len([name for name in groups if name.startswith('unit-')]) == len(strand.monomers)
    assert not list(tmp_path.glob('*.png'))
    assert 'Topology schematic' not in svg.read_text()
    assert f'Strand {strand.strand_id}' not in svg.read_text()
    assert strand.to_dict() == before


@pytest.mark.parametrize('source_kind', ['plan', 'ensemble', 'directory'])
def test_cli_draws_saved_histories_without_search_or_uff(tmp_path, monkeypatch, capsys, source_kind):
    """Actual CLI regenerates protected SVGs beside existing run histories."""
    result = LigninBuilder(request(3, enabled=False), output_dir=tmp_path/'run').run()
    histories = tmp_path/'run'/'construction-histories'
    source = {'plan': histories/'strand0.json', 'ensemble': histories/'ensemble.json',
              'directory': histories}[source_kind]
    before = {p: p.read_bytes() for p in histories.iterdir()}

    def forbidden(*args, **kwargs):
        pytest.fail('Drawing saved histories must not search or relax.')
    monkeypatch.setattr(globalHelpers, 'optimize_structure', forbidden)
    monkeypatch.setattr('MakroLyzer.builder_modules.lignin.ensemble.search_ensembles', forbidden)
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '--lignin-diagrams', str(source)])
    main()
    assert 'Created 1 strand diagrams' in capsys.readouterr().out
    folder = tmp_path/'run'/'structure-vis'
    assert (folder/'strand_0_units_1.svg').is_file()
    assert not list(folder.glob('*.png'))
    assert {p: p.read_bytes() for p in histories.iterdir()} == before
    assert result.status == 'topology_only'


def test_diagrams_reject_automatic_settings_without_building(tmp_path, monkeypatch):
    """A settings file is not a saved construction history."""
    from MakroLyzer.builder_modules.lignin.schematics import write_saved_schematics
    path = tmp_path/'settings.toml'
    path.write_text(TOML_INPUT)
    with pytest.raises(ValueError, match='saved native strand'):
        write_saved_schematics(path)
    assert not (tmp_path/'structure-vis').exists()



def test_diagram_origins_and_destination(tmp_path):
    """H/G/S origins are visible, and explicit output leaves histories intact."""
    from MakroLyzer.builder_modules.lignin.schematics import write_saved_schematics
    strand = LigninStrand('H')
    strand.add('beta-O-4', 'S')
    strand.add('beta-O-4', 'G')
    path = tmp_path/'saved.json'
    strand.save(path)
    files = write_saved_schematics(path, tmp_path/'pictures')
    assert all(p.parent == tmp_path/'pictures'/'structure-vis' for p in files)
    root = ET.parse(files[0]).getroot()
    text = [node.text for node in root.iter('{http://www.w3.org/2000/svg}text')]
    assert {'H', 'G', 'S'} <= set(text)
    assert LigninStrand.load(path).to_dict() == strand.to_dict()


@pytest.mark.parametrize('extra', [['-buildLignin', 'input.toml'], ['--lignin-topology-only'],
                                  ['--lignin-example'], ['--lignin-report', 'ensemble.json']])
def test_diagram_cli_rejects_building_options(monkeypatch, extra):
    """Conflicting modes fail at the CLI boundary before accessing inputs."""
    monkeypatch.setattr('sys.argv', ['MakroLyzer', '--lignin-diagrams', 'saved.json', *extra])
    with pytest.raises(SystemExit) as exc:
        main()
    assert exc.value.code == 2
