"""Durable, diagnostic-only records for automatic lignin builds."""

import json
from pathlib import Path
from time import monotonic, time

from MakroLyzer.builder_modules.lignin.progress import report


class BuildDiagnostics:
    """Write plans and append-only events beside a run's preferred output folder.

    These files can describe incomplete or invalid structures and are never
    accepted as finished output. Each build uses a fresh directory.
    """

    def __init__(self, output_dir):
        """Create a non-overwriting diagnostics directory for output_dir."""
        preferred = Path(output_dir)
        folder = preferred.with_name(preferred.name + '-diagnostics')
        number = 1
        while True:
            try:
                folder.mkdir(parents=True, exist_ok=False)
                break
            except FileExistsError:
                folder = preferred.with_name(f'{preferred.name}-diagnostics_{number}')
                number += 1
        self.folder = folder
        self.attempt = None
        self.optimization_started = None
        self.growth_input = None
        self.invalid_growth_attempt = None
        report(f'Live diagnostics: {folder}')

    def event(self, kind, **details):
        """Append and flush a JSON event, including its wall-clock timestamp."""
        event = {'event': kind, 'unix_time': time(), **details}
        with (self.folder / 'events.jsonl').open('a', encoding='utf-8') as stream:
            stream.write(json.dumps(event, default=str) + '\n')

    def plans(self, data):
        """Save the search result and all retained native plans before replay."""
        (self.folder / 'search.json').write_text(json.dumps(data, indent=2), encoding='utf-8')
        for candidate in data['candidates']:
            for plan in candidate['plans']:
                # Native strand plans can be replayed independently of the search.
                name = f"candidate-{candidate['id']}-strand-{plan['strand_id']}.json"
                (self.folder / name).write_text(json.dumps(plan), encoding='utf-8')
        self.event('search_saved', candidates=len(data['candidates']))

    def optimization(self, state, record, graph):
        """Log UFF calls and preserve coordinates at the first invalid growth pass."""
        stage = record['stage']
        attempt = self.attempt['index']
        quality = None
        if state == 'started':
            self.optimization_started = monotonic()
            if stage == 'relaxation' and self.invalid_growth_attempt != attempt:
                # UFF returns a graph copy. Keep its input long enough to show
                # whether the bad coordinates preceded this relaxation.
                self.growth_input = graph
        elif self.optimization_started is not None:
            record['elapsed_seconds'] = monotonic() - self.optimization_started
        if state == 'finished' and stage in ('relaxation', 'final'):
            # A passing guarded proposal is the returned graph. After a
            # fallback, check the native result that will actually be used.
            from MakroLyzer.builder_modules.lignin.geometry import validate_geometry
            quality = record.get('guarded_placement_validation') or record.get('guarded_validation')
            if stage == 'final' or not quality or record.get('guarded_fallback'):
                try:
                    quality = validate_geometry(graph, require_final=False)
                except (ValueError, RuntimeError) as error:
                    quality = {'valid': False, 'error': str(error)}
            record['result_validation'] = quality
        self.event('optimization_' + state, attempt=self.attempt, **record)
        if stage == 'final' and quality is not None:
            # Keep the first pass for comparison when the builder retries
            # final UFF from the checked full strand.
            name = f'attempt-{attempt}-final.json'
            if (self.folder / name).exists():
                name = f'attempt-{attempt}-final-retry.json'
            self._snapshot(name, graph, record, quality)
        if stage == 'relaxation' and state != 'started':
            if quality is not None and not quality['valid'] and self.growth_input is not None:
                self._snapshot(f'attempt-{attempt}-first-invalid-growth.json', graph, record,
                               quality, source=self.growth_input)
                self.invalid_growth_attempt = attempt
            self.growth_input = None

    def _snapshot(self, name, graph, record, quality, *, source=None):
        """Write diagnostic coordinates in angstrom, with input bonds for growth."""
        atoms = [{'id': node, 'element': attrs.get('element'),
                  'monomer_id': attrs.get('monomer_id'),
                  'position': [attrs.get(axis) for axis in ('x', 'y', 'z')]}
                 for node, attrs in graph.nodes(data=True)]
        snapshot = {'attempt': self.attempt, 'optimization': record,
                    'validation': quality, 'atoms': atoms}
        if source is not None:
            # The full strand plan can modify or remove these atoms in later
            # steps. Save the chemistry of this intermediate for UFF replay.
            for atom in atoms:
                attrs = source.nodes[atom['id']]
                atom['input_position'] = [attrs[axis] for axis in ('x', 'y', 'z')]
                atom['atom_label'] = attrs.get('atom_label')
                atom['formal_charge'] = attrs.get('formal_charge', 0)
            snapshot['bonds'] = [{'atoms': [left, right], 'bond_order': data['bond_order']}
                                 for left, right, data in source.edges(data=True)]
        path = self.folder / name
        path.write_text(json.dumps(snapshot, default=str), encoding='utf-8')
