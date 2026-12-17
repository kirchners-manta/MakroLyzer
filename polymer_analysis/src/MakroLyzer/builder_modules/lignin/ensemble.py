"""Automatic search/replay orchestration and validated ensemble result files.

Legacy builders still return a single graph. Automatic requests return a
LigninEnsembleResult with retained plans, fit reports, geometry attempts and
optional verified coordinate graphs. No failed geometry is exported as XYZ.
"""

from copy import deepcopy
from importlib.metadata import version
import json
from pathlib import Path
import platform
import warnings

from MakroLyzer.builder_modules.lignin.progress import current_progress, report as report_progress
from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry
from MakroLyzer.builder_modules.lignin.growth import LigninStrand, search_ensembles
from MakroLyzer.builder_modules.lignin.plan import matching_atoms
from MakroLyzer.builder_modules.lignin.search import normalize_search_settings
from MakroLyzer.builder_modules.lignin.targets import LigninTargets


GEOMETRY_DEFAULTS = {'enabled': True, 'attempts_per_strand': 3, 'max_candidates': 5, 'seed': 0,
                     'intermediate_iterations': None, 'relaxation': 'global',
                     'local_policy_version': None, 'placement': 'full',
                     'placement_policy_version': None, 'optimizer': 'native',
                     'require_convergence': True}


def _same_json(left, right):
    """Compare JSON types as well as values (True must not stand in for ID 1)."""
    return json.dumps(left, sort_keys=True, allow_nan=False) == json.dumps(right, sort_keys=True, allow_nan=False)


def _fields(data, allowed, name, required=()):
    """Reject wrong containers, unknown fields and missing mandatory fields."""
    if (not isinstance(data, dict) or set(data) - set(allowed)
            or not set(required) <= data.keys()):
        raise ValueError(f'{name} requires {tuple(required)} and permits {tuple(allowed)}.')


def _integer(value, name, minimum=0):
    """Validate a nonboolean integer reference or budget."""
    if type(value) is not int or value < minimum:
        raise ValueError(f'{name} must be an integer >= {minimum}.')


def _geometry_settings(data):
    """Normalize replay budgets; UFF iterations come from the builder setting."""
    _fields(data, GEOMETRY_DEFAULTS, 'Geometry settings')
    result = dict(GEOMETRY_DEFAULTS, **data)
    if type(result['enabled']) is not bool:
        raise ValueError('Geometry enabled must be boolean.')
    if type(result['require_convergence']) is not bool:
        raise ValueError('Geometry require_convergence must be boolean.')
    for key in ('attempts_per_strand', 'max_candidates'):
        _integer(result[key], key, 1)
    _integer(result['seed'], 'geometry seed')
    if result['intermediate_iterations'] is not None:
        _integer(result['intermediate_iterations'], 'intermediate_iterations', 1)
    if result['optimizer'] not in ('native', 'guarded'):
        raise ValueError("Geometry optimizer must be 'native' or 'guarded'.")
    if result['relaxation'] not in ('global', 'local'):
        raise ValueError("Geometry relaxation must be 'global' or 'local'.")
    if result['relaxation'] == 'local':
        from MakroLyzer.builder_modules.lignin.relaxation import LOCAL_POLICY_VERSION
        version = result['local_policy_version']
        if version is not None and (type(version) is not int or version != LOCAL_POLICY_VERSION):
            raise ValueError('Unsupported local relaxation policy version.')
        result['local_policy_version'] = LOCAL_POLICY_VERSION
    elif result['local_policy_version'] is not None:
        raise ValueError('A local policy version requires local relaxation.')
    if result['placement'] not in ('full', 'staged'):
        raise ValueError("Geometry placement must be 'full' or 'staged'.")
    if result['placement'] == 'staged':
        from MakroLyzer.builder_modules.lignin.placement import PLACEMENT_POLICY_VERSION
        version = result['placement_policy_version']
        if version is not None and (type(version) is not int or version != PLACEMENT_POLICY_VERSION):
            raise ValueError('Unsupported placement policy version.')
        result['placement_policy_version'] = PLACEMENT_POLICY_VERSION
    elif result['placement_policy_version'] is not None:
        raise ValueError('A staged placement policy version requires staged placement.')
    return result


def normalize_request(data, max_iterations=1500, *, topology_only=False):
    """Validate automatic input completely before search or geometry starts.

    Accept a plain lignin-targets/version 1 request with default budgets, or a
    lignin-automatic/version 1 envelope containing request, search and geometry.
    CLI topology_only overrides geometry.enabled; iteration limits are supplied
    through the existing builder constructor/CLI option.
    """
    if not isinstance(data, dict):
        raise ValueError('Automatic request must be an object.')
    if type(topology_only) is not bool:
        raise ValueError('topology_only must be boolean.')
    _integer(max_iterations, 'max_iterations', 1)
    if data.get('mode') == 'lignin-targets':
        request, search, geometry = data, {}, {}
    else:
        _fields(data, ('mode', 'schema_version', 'request', 'search', 'geometry'),
                'Automatic request', ('mode', 'schema_version', 'request'))
        if data['mode'] != 'lignin-automatic' or type(data['schema_version']) is not int or data['schema_version'] != 1:
            raise ValueError('Expected lignin-automatic/schema_version 1.')
        request, search, geometry = data['request'], data.get('search', {}), data.get('geometry', {})
    target = LigninTargets.from_dict(request)
    search = normalize_search_settings(search)
    geometry = _geometry_settings(geometry)
    if topology_only:
        geometry['enabled'] = False
    geometry['max_iterations'] = max_iterations
    return {'request': target.to_dict(), 'search': search, 'geometry': geometry}


def build_ensemble(builder, config):
    """Search, then realize whole ranked candidates with bounded strand retries.

    Successful identical native strand plans are cached. A candidate is selected
    only when all its strands pass; fallback switches to a whole candidate and
    recomputes its ensemble fit. Partial successful geometries remain diagnostic.
    """
    target = LigninTargets.from_dict(config['request'])
    search = search_ensembles(target, **config['search'])
    data = {
        'mode': 'lignin-ensemble', 'schema_version': 1,
        'request': config['request'],
        'search': {'settings': search.settings, 'diagnostics': search.diagnostics},
        'geometry': {'settings': config['geometry'], 'status': 'not_run', 'attempts': []},
        'status': 'search_exhausted', 'target_status': 'not_selected',
        'selected_candidate_id': None, 'report': None,
        'candidates': [{'id': candidate.id, 'plans': [s.to_dict() for s in candidate.strands],
                        'report': candidate.report} for candidate in search.candidates],
        'coordinates': [], 'outputs': {'report': None, 'xyz': []},
        'provenance': {'MakroLyzer': version('MakroLyzer'), 'python': platform.python_version(),
                       'networkx': version('networkx'), 'rdkit': version('rdkit')},
    }
    diagnostics = _diagnostics(builder, data)
    return _realize_ensemble(builder, data, diagnostics=diagnostics)


def _diagnostics(builder, data):
    """Save retained plans before geometry when a run folder is configured."""
    if builder.output_dir is None:
        return None
    from MakroLyzer.builder_modules.lignin.diagnostics import BuildDiagnostics
    diagnostics = BuildDiagnostics(builder.output_dir)
    diagnostics.plans(data)
    return diagnostics


def replay_ensemble(builder, saved, *, topology_only=False):
    """Build the reported ensemble from a validated archive without searching.

    saved is a LigninEnsembleResult. Replay its selected candidate, or the best
    theoretical candidate after geometry failure. Return a new result with fresh
    geometry diagnostics and output paths; preserve the saved plans, original
    search effort and input archive. No fallback to a different ensemble occurs.
    """
    if type(topology_only) is not bool:
        raise ValueError('topology_only must be boolean.')
    data = saved.data
    if not data['candidates']:
        raise ValueError('The ensemble archive has no complete candidate to build.')
    selected = data['selected_candidate_id']
    candidate = (next(item for item in data['candidates'] if item['id'] == selected)
                 if selected is not None else data['candidates'][0])
    # Keep precisely the reported ensemble. Old optimizer attempts and coordinates
    # belong to the source run, so the new replay starts with empty geometry.
    data['candidates'] = [candidate]
    settings = dict(data['geometry']['settings'], enabled=not topology_only,
                    max_iterations=builder.max_iterations)
    data['geometry'] = {'settings': settings, 'status': 'not_run', 'attempts': []}
    data.update(status='search_exhausted', target_status='not_selected',
                selected_candidate_id=None, report=None, coordinates=[],
                outputs={'report': None, 'xyz': []})
    data['provenance'] = {'MakroLyzer': version('MakroLyzer'), 'python': platform.python_version(),
                          'networkx': version('networkx'), 'rdkit': version('rdkit')}
    diagnostics = _diagnostics(builder, data)
    return _realize_ensemble(builder, data, diagnostics=diagnostics)


def _realize_ensemble(builder, data, *, diagnostics=None):
    """Realize saved candidate dictionaries using shared bounded geometry checks.

    Both fresh search and archive replay use the same strand retries, chemistry
    verification and geometry acceptance. data is an isolated result dictionary.
    """
    target = LigninTargets.from_dict(data['request'])
    if not data['candidates']:
        return LigninEnsembleResult(data, {})
    if not data['geometry']['settings']['enabled']:
        candidate = data['candidates'][0]
        data.update(status='topology_only', selected_candidate_id=candidate['id'],
                    target_status=candidate['report']['status'], report=candidate['report'])
        report_progress('Topology-only: skipping 3D construction')
        data['geometry']['status'] = 'skipped'
        return LigninEnsembleResult(data, {})

    settings = data['geometry']['settings']
    cache = {}
    candidates = data['candidates'][:settings['max_candidates']]
    for candidate_index, candidate in enumerate(candidates, 1):
        strands = tuple(LigninStrand.from_dict(plan) for plan in candidate['plans'])
        graphs = {}
        for strand_index, strand in enumerate(strands, 1):
            key = json.dumps(strand.to_dict(), sort_keys=True, allow_nan=False)
            if key in cache:
                report_progress(f'Strand {strand_index}/{len(strands)}: reusing verified coordinates')
                graph, source = cache[key]
                graphs[strand.strand_id] = deepcopy(graph)
                data['geometry']['attempts'].append({
                    'candidate_id': candidate['id'], 'strand_id': strand.strand_id,
                    'status': 'cached', 'source_attempt': source})
                continue
            for attempt in range(settings['attempts_per_strand']):
                progress = current_progress()
                if progress is not None:
                    progress.label = (f'Candidate {candidate_index}/{len(candidates)}, '
                                      f'strand {strand_index}/{len(strands)} '
                                      f'({len(strand.monomers)} units), '
                                      f"attempt {attempt + 1}/{settings['attempts_per_strand']}: ")
                report_progress('Starting 3D construction')
                identity = len(data['geometry']['attempts'])
                seed = settings['seed'] + identity
                record = {'candidate_id': candidate['id'], 'strand_id': strand.strand_id,
                          'attempt': attempt + 1, 'seed': seed, 'status': 'failed',
                          'warnings': [], 'optimizations': []}
                data['geometry']['attempts'].append(record)
                if diagnostics is not None:
                    diagnostics.attempt = {'index': identity, 'candidate_id': candidate['id'],
                                           'strand_id': strand.strand_id,
                                           'attempt': attempt + 1, 'seed': seed}
                    diagnostics.event('attempt_started', attempt=diagnostics.attempt)
                trace_context = globalHelpers.optimization_trace(
                    seed, intermediate_iterations=settings.get('intermediate_iterations'),
                    optimizer=settings.get('optimizer', 'native'),
                    event_callback=diagnostics.optimization if diagnostics is not None else None,
                    require_convergence=settings.get('require_convergence', True))
                with trace_context as trace, warnings.catch_warnings(record=True) as caught:
                    warnings.simplefilter('always', RuntimeWarning)
                    try:
                        # A fresh worker prevents a failed attempt from carrying
                        # mutated coordinates or replay state into the next one.
                        worker = type(builder)(strand.to_dict(), max_iterations=settings['max_iterations'],
                                               relaxation=settings.get('relaxation', 'global'),
                                               placement=settings.get('placement', 'full'))
                        worker.require_convergence = settings.get('require_convergence', True)
                        graph = worker.replay_plan(strand, placement_seed=seed if attempt else None,
                                                   recover_geometry=True)
                        matching_atoms(strand.graph, graph)
                        report_progress('Checking chemistry and geometry')
                        validation = validate_geometry(
                            graph, require_convergence=worker.require_convergence)
                        record['validation'] = validation
                        if not validation['valid']:
                            raise ValueError('; '.join(validation['reasons']))
                        if graph.graph['uff_optimization']['converged'] is False:
                            warnings.warn('Final UFF reached its iteration limit. Geometry checks passed; '
                                          'exporting a starting structure that is not fully minimized.',
                                          RuntimeWarning)
                    except (ValueError, RuntimeError) as error:
                        record['error'] = str(error)
                    else:
                        record['status'] = 'succeeded'
                        graphs[strand.strand_id] = graph
                        cache[key] = (deepcopy(graph), identity)
                    finally:
                        record['warnings'] = [str(item.message) for item in caught]
                        record['optimizations'] = deepcopy(trace['calls'])
                if diagnostics is not None:
                    diagnostics.event('attempt_finished', attempt=diagnostics.attempt,
                                      status=record['status'], error=record.get('error'),
                                      validation=record.get('validation'), warnings=record['warnings'])
                report_progress('Strand succeeded' if record['status'] == 'succeeded'
                                else f"Attempt failed: {record.get('error', 'geometry rejected')}")
                if record['status'] == 'succeeded' and graph.graph['uff_optimization']['converged'] is False:
                    report_progress('WARNING: UFF did not converge; accepted geometry is not fully minimized.')
                if progress is not None:
                    progress.label = ''
                if record['status'] == 'succeeded':
                    break
            if strand.strand_id not in graphs:
                break  # This ensemble cannot be realized within its retry budget.
        if len(graphs) == target.strand_count:
            report = target.evaluate(strands)
            data.update(status='complete', selected_candidate_id=candidate['id'],
                        target_status=report['status'], report=report)
            data['geometry']['status'] = 'succeeded'
            data['coordinates'] = _coordinate_records(graphs)
            return LigninEnsembleResult(data, graphs)
    data['status'] = 'geometry_failed'
    data['geometry']['status'] = 'failed'
    return LigninEnsembleResult(data, {})


def _coordinate_records(graphs):
    """Serialize positions against native atom IDs plus final replay diagnostics."""
    return [{'strand_id': identity,
             'atoms': [{'id': node, 'position': [data[key] for key in ('x', 'y', 'z')]}
                       for node, data in graph.nodes(data=True)],
             'optimization': deepcopy(graph.graph['uff_optimization']),
             'replay': deepcopy(graph.graph['lignin_replay'])}
            for identity, graph in sorted(graphs.items())]


class LigninEnsembleResult:
    """A structured automatic result, independent of legacy single-graph returns.

    data/to_dict return independent JSON-compatible snapshots; graphs returns
    independent verified coordinate graphs keyed by strand ID, or an empty dict.
    Save/load retains native plans and verifies their reports and coordinate
    references without UFF. Loading is validation, not search checkpoint resume.
    """

    def __init__(self, data, graphs):
        self._data = deepcopy(data)
        self._graphs = deepcopy(graphs)

    @property
    def status(self):
        """Return complete, topology_only, geometry_failed or search_exhausted."""
        return self._data['status']

    @property
    def data(self):
        """Return an independent snapshot including reports and provenance."""
        return deepcopy(self._data)

    @property
    def graphs(self):
        """Return verified coordinate graphs, isolated from the saved result."""
        return deepcopy(self._graphs)

    def to_dict(self):
        """Return the versioned result as strict JSON-compatible data."""
        return json.loads(json.dumps(self._data, allow_nan=False))

    def save(self, path, *, overwrite=False):
        """Save all plans, fit/geometry reports and selected coordinates to JSON."""
        path = Path(path)
        data = self.to_dict()
        data['outputs']['report'] = str(path)
        with path.open('w' if overwrite else 'x', encoding='utf-8') as handle:
            json.dump(data, handle, indent=2, allow_nan=False)
            handle.write('\n')
        self._data = data
        return path

    @classmethod
    def load(cls, path):
        """Load a result, rejecting inconsistent chemistry, reports or references."""
        return cls.from_dict(globalHelpers.read_recipe(path))

    @classmethod
    def from_dict(cls, data):
        """Validate persisted plans, selection, fit reports and geometry in place."""
        try:
            data = json.loads(json.dumps(data, allow_nan=False))
        except (TypeError, ValueError) as error:
            raise ValueError('Ensemble results require finite JSON data.') from error
        fields = ('mode', 'schema_version', 'request', 'search', 'geometry', 'status',
                  'target_status', 'selected_candidate_id', 'report', 'candidates',
                  'coordinates', 'outputs', 'provenance')
        _fields(data, fields, 'Ensemble result', fields)
        if data['mode'] != 'lignin-ensemble' or type(data['schema_version']) is not int or data['schema_version'] != 1:
            raise ValueError('Expected lignin-ensemble/schema_version 1.')
        target = LigninTargets.from_dict(data['request'])
        _fields(data['search'], ('settings', 'diagnostics'), 'Search record', ('settings', 'diagnostics'))
        search_settings = normalize_search_settings(data['search']['settings'])
        counters = ('starts', 'restarts', 'proposals', 'accepted_additions', 'chemistry_rejections',
                    'precursor_rejections', 'backtracks', 'completed', 'duplicates', 'distinct',
                    'largest_partial_units')
        diagnostics = data['search']['diagnostics']
        # Older version-1 archives predate refinement counters; keep loading
        # them while validating the additional effort reported by new searches.
        optional_counters = ('refinements', 'improvements')
        _fields(diagnostics, (*counters, *optional_counters, 'stop_reason'),
                'Search diagnostics', (*counters, 'stop_reason'))
        for key in (*counters, *(key for key in optional_counters if key in diagnostics)):
            _integer(diagnostics[key], key)
        if diagnostics.get('improvements', 0) > diagnostics.get('refinements', 0):
            raise ValueError('Refinement improvements exceed the recorded attempts.')
        if (diagnostics['stop_reason'] not in ('candidate_limit', 'proposal_limit', 'restart_limit')
                or diagnostics['proposals'] > search_settings['proposal_limit']
                or diagnostics['completed'] > search_settings['candidate_limit']
                or diagnostics['restarts'] > search_settings['restart_limit']
                or diagnostics['largest_partial_units'] > target.total_units
                or diagnostics['proposals'] != sum(diagnostics[key] for key in
                    ('accepted_additions', 'chemistry_rejections', 'precursor_rejections'))
                or diagnostics['completed'] != diagnostics['duplicates'] + diagnostics['distinct']):
            raise ValueError('Saved search diagnostics contradict their budgets or counts.')
        geometry = data['geometry']
        _fields(geometry, ('settings', 'status', 'attempts'), 'Geometry record', ('settings', 'status', 'attempts'))
        setting_fields = (*GEOMETRY_DEFAULTS, 'max_iterations')
        # Older archives predate the cap and local policy. Missing fields retain
        # unrestricted global replay with the original per-step iteration budget.
        required_settings = tuple(key for key in setting_fields
                                  if key not in ('intermediate_iterations', 'relaxation', 'local_policy_version',
                                                  'placement', 'placement_policy_version', 'optimizer',
                                                  'require_convergence'))
        _fields(geometry['settings'], setting_fields, 'Saved geometry settings', required_settings)
        settings = dict(geometry['settings'])
        _integer(settings.pop('max_iterations', None), 'max_iterations', 1)
        _geometry_settings(settings)
        if not isinstance(data['candidates'], list) or not isinstance(data['coordinates'], list):
            raise ValueError('Candidates and coordinates must be lists.')
        candidates = {}
        for entry in data['candidates']:
            _fields(entry, ('id', 'plans', 'report'), 'Candidate', ('id', 'plans', 'report'))
            _integer(entry['id'], 'candidate ID', 1)
            if entry['id'] in candidates or not isinstance(entry['plans'], list):
                raise ValueError('Duplicate candidate ID or malformed strand plans.')
            strands = tuple(LigninStrand.from_dict(plan) for plan in entry['plans'])
            if target.ralph_rules and any(not strand.ralph_rules for strand in strands):
                raise ValueError('Saved strand plans must retain ralph-rules from the request.')
            report = target.evaluate(strands)
            if not report['hard_constraints_met'] or not _same_json(report, entry['report']):
                raise ValueError('Saved candidate fit report or hard constraints are inconsistent.')
            candidates[entry['id']] = (strands, report)
        if (len(candidates) > search_settings['keep'] or len(candidates) > diagnostics['distinct']
                or any(identity > diagnostics['completed'] for identity in candidates)):
            raise ValueError('Saved candidates contradict the retained search pool.')
        if not isinstance(geometry['attempts'], list):
            raise ValueError('Geometry attempts must be a list.')
        attempts_by_unit = {}
        for index, record in enumerate(geometry['attempts']):
            _fields(record, ('candidate_id', 'strand_id', 'status', 'source_attempt', 'attempt',
                             'seed', 'warnings', 'optimizations', 'validation', 'error'),
                    'Geometry attempt', ('candidate_id', 'strand_id', 'status'))
            if type(record['candidate_id']) is not int or record['candidate_id'] not in candidates:
                raise ValueError('Geometry attempt has an unknown candidate reference.')
            strands = candidates[record['candidate_id']][0]
            if type(record.get('strand_id')) is not int or record['strand_id'] not in {s.strand_id for s in strands}:
                raise ValueError('Geometry attempt has an unknown strand reference.')
            if record.get('status') not in ('failed', 'succeeded', 'cached'):
                raise ValueError('Invalid geometry attempt status.')
            key = (record['candidate_id'], record['strand_id'])
            previous = attempts_by_unit.setdefault(key, [])
            if previous and previous[-1]['status'] != 'failed':
                raise ValueError('A successful/cached strand cannot be attempted again.')
            if record['status'] == 'cached':
                source = record.get('source_attempt')
                if type(source) is not int or not 0 <= source < index or geometry['attempts'][source]['status'] != 'succeeded':
                    raise ValueError('Invalid cached-geometry reference.')
                source_record = geometry['attempts'][source]
                source_strand = next(s for s in candidates[source_record['candidate_id']][0]
                                     if s.strand_id == source_record['strand_id'])
                target_strand = next(s for s in strands if s.strand_id == record['strand_id'])
                if previous or not _same_json(source_strand.to_dict(), target_strand.to_dict()):
                    raise ValueError('Cached geometry belongs to a different strand plan.')
            else:
                _integer(record.get('attempt'), 'geometry attempt', 1)
                _integer(record.get('seed'), 'geometry seed')
                if record['seed'] != settings['seed'] + index:
                    raise ValueError('Geometry seed does not match the recorded attempt stream.')
                if record['attempt'] > settings['attempts_per_strand'] or record['attempt'] != len(previous) + 1:
                    raise ValueError('Geometry attempt exceeds its budget.')
                if not isinstance(record.get('warnings'), list) or not isinstance(record.get('optimizations'), list):
                    raise ValueError('Geometry attempt requires warnings and optimization records.')
                # Older traces have no scope fields. New local traces must
                # describe an actual intermediate partition under the local policy.
                for call in record['optimizations']:
                    if isinstance(call, dict) and 'phase' in call:
                        if (settings.get('placement', 'full') != 'staged'
                                or call['phase'] not in ('screen', 'refine', 'retry')
                                or call.get('stage') != 'placement'):
                            raise ValueError('Invalid staged placement phase.')
                    if isinstance(call, dict) and 'scope' in call:
                        if (call['scope'] != 'local' or settings.get('relaxation', 'global') != 'local'
                                or call.get('stage') not in ('placement', 'relaxation')):
                            raise ValueError('Invalid local optimization scope.')
                        for name in ('movable_atoms', 'fixed_atoms', 'atom_count'):
                            _integer(call.get(name), name)
                        if (call['movable_atoms'] == 0
                                or call['movable_atoms'] + call['fixed_atoms'] != call['atom_count']):
                            raise ValueError('Local optimization atom counts are inconsistent.')
                if record['status'] == 'failed' and not isinstance(record.get('error'), str):
                    raise ValueError('Failed geometry requires a diagnostic error.')
                if record['status'] == 'succeeded' and (not isinstance(record.get('validation'), dict)
                                                       or record['validation'].get('valid') is not True):
                    raise ValueError('Successful geometry requires validation diagnostics.')
            previous.append(record)
        attempted_ids = {key[0] for key in attempts_by_unit}
        allowed_ids = set(list(candidates)[:settings['max_candidates']])
        if not attempted_ids <= allowed_ids:
            raise ValueError('Geometry candidate references exceed the replay budget.')
        if not settings['enabled'] and geometry['attempts']:
            raise ValueError('Disabled geometry cannot contain replay attempts.')
        selected = data['selected_candidate_id']
        graphs = {}
        if selected is not None:
            if type(selected) is not int or selected not in candidates:
                raise ValueError('Selected candidate does not exist.')
            strands, report = candidates[selected]
            if not _same_json(data['report'], report) or data['target_status'] != report['status']:
                raise ValueError('Selected ensemble report is inconsistent.')
            by_id = {strand.strand_id: strand for strand in strands}
            for entry in data['coordinates']:
                _fields(entry, ('strand_id', 'atoms', 'optimization', 'replay'), 'Coordinates',
                        ('strand_id', 'atoms', 'optimization', 'replay'))
                identity = entry['strand_id']
                if type(identity) is not int or identity not in by_id or identity in graphs:
                    raise ValueError('Coordinate strand reference is invalid or duplicated.')
                graph = by_id[identity].graph
                if not isinstance(entry['atoms'], list):
                    raise ValueError('Coordinates require an atom list.')
                seen = set()
                for atom in entry['atoms']:
                    _fields(atom, ('id', 'position'), 'Atom coordinates', ('id', 'position'))
                    node, position = atom['id'], atom['position']
                    if (type(node) is not int or node not in graph or node in seen
                            or not isinstance(position, list) or len(position) != 3
                            or any(type(value) not in (int, float) for value in position)):
                        raise ValueError('Coordinate atom reference or position is invalid.')
                    seen.add(node)
                    graph.nodes[node].update(zip(('x', 'y', 'z'), position))
                if seen != set(graph):
                    raise ValueError('Coordinates do not cover the selected topology.')
                graph.graph['uff_optimization'] = entry['optimization']
                graph.graph['lignin_replay'] = entry['replay']
                graph.graph['lignin_plan'] = by_id[identity].to_dict()
                if (not _same_json(entry['replay'], {'topology_verified': True})
                        or not validate_geometry(graph, require_convergence=settings.get('require_convergence', True))['valid']):
                    raise ValueError('Saved geometry failed validation.')
                attempts = attempts_by_unit.get((selected, identity), [])
                if not attempts or attempts[-1]['status'] not in ('succeeded', 'cached'):
                    raise ValueError('Selected coordinates have no successful replay reference.')
                graphs[identity] = graph
        elif data['report'] is not None or data['target_status'] != 'not_selected':
            raise ValueError('A result without selection cannot claim a final fit report.')
        _validate_status(data, candidates, graphs)
        _fields(data['provenance'], ('MakroLyzer', 'python', 'networkx', 'rdkit'), 'Provenance',
                ('MakroLyzer', 'python', 'networkx', 'rdkit'))
        if any(not isinstance(value, str) or not value for value in data['provenance'].values()):
            raise ValueError('Software provenance must contain version strings.')
        return cls(data, graphs)

    def write_run(self, directory, *, xyz_name='lignin.xyz', archive_name='ensemble.json'):
        """Write a fresh readable run folder with structures, SVGs and reports.

        Existing folders are preserved with numeric suffixes. The returned Path
        identifies the actual folder. render()/save() retain their lower-level
        flat-output behavior for existing Python callers.
        """
        from MakroLyzer.builder_modules.lignin.output import write_run
        return write_run(self, directory, xyz_name=xyz_name, archive_name=archive_name)

    def render(self, output_handler, *, report_file=None):
        """Write verified per-strand XYZ files and a non-overwriting JSON report."""
        if output_handler is not None and self.status == 'complete':
            paths = []
            for identity, graph in sorted(self._graphs.items()):
                note = ('; WARNING: UFF not converged; not fully minimized'
                        if graph.graph['uff_optimization']['converged'] is False else '')
                path = output_handler.write_output(
                    f'{len(graph)}\nLignin candidate {self._data["selected_candidate_id"]}, strand {identity}{note}',
                    graph, ID=identity)
                paths.append({'strand_id': identity, 'path': str(path)})
            self._data['outputs']['xyz'] = paths
        if report_file is None:
            if output_handler is None:
                raise ValueError('A report filename or output handler is required.')
            report_file = Path(output_handler.file_path).with_suffix('.json')
        path = _available_path(report_file)
        self.save(path)
        return path


def _validate_status(data, candidates, graphs):
    """Keep geometry/target success and exported-coordinate claims consistent."""
    status, geometry = data['status'], data['geometry']['status']
    selected = data['selected_candidate_id']
    if status == 'complete':
        if (geometry != 'succeeded' or selected is None or len(graphs) != len(candidates[selected][0])
                or not data['geometry']['settings']['enabled']):
            raise ValueError('Complete result requires all selected coordinate graphs.')
    elif status == 'topology_only':
        if geometry != 'skipped' or selected is None or graphs or data['geometry']['settings']['enabled']:
            raise ValueError('Topology-only result has inconsistent geometry or selection.')
    elif status == 'geometry_failed':
        if (geometry != 'failed' or selected is not None or not candidates
                or not data['geometry']['settings']['enabled'] or not data['geometry']['attempts']):
            raise ValueError('Failed geometry cannot claim a selected realization.')
    elif status == 'search_exhausted':
        if candidates or geometry != 'not_run' or selected is not None:
            raise ValueError('Exhausted search cannot claim successful candidates.')
    else:
        raise ValueError('Unknown ensemble result status.')
    if status != 'complete' and data['coordinates']:
        raise ValueError('Only a complete realization can retain coordinates.')
    _fields(data['outputs'], ('report', 'xyz'), 'Outputs', ('report', 'xyz'))
    if not isinstance(data['outputs']['xyz'], list) or (status != 'complete' and data['outputs']['xyz']):
        raise ValueError('Unsuccessful geometry cannot claim XYZ exports.')
    if data['outputs']['report'] is not None and not isinstance(data['outputs']['report'], str):
        raise ValueError('Report output must be a filename or null.')
    seen = set()
    for record in data['outputs']['xyz']:
        _fields(record, ('strand_id', 'path'), 'XYZ output', ('strand_id', 'path'))
        identity = record['strand_id']
        if (type(identity) is not int or identity not in graphs or identity in seen
                or not isinstance(record['path'], str) or not record['path']):
            raise ValueError('XYZ output has an invalid strand reference or filename.')
        seen.add(identity)


def _available_path(path):
    """Choose an unused report name, matching coordinate output non-overwrite behavior."""
    path = Path(path)
    candidate, number = path, 1
    while candidate.exists():
        candidate = path.with_name(f'{path.stem}_{number}{path.suffix}')
        number += 1
    return candidate
