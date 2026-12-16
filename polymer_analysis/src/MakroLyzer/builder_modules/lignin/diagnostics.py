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
        """Record each UFF call; preserve final coordinates even when rejected."""
        if state == 'started':
            self.optimization_started = monotonic()
        elif self.optimization_started is not None:
            record['elapsed_seconds'] = monotonic() - self.optimization_started
        self.event('optimization_' + state, attempt=self.attempt, **record)
        if state == 'finished' and record['stage'] == 'final':
            # Atom IDs and unit identities associate these unvalidated positions
            # with the saved plan; never present this file as an accepted XYZ.
            atoms = [{'id': node, 'element': attrs.get('element'),
                      'monomer_id': attrs.get('monomer_id'),
                      'position': [attrs.get(axis) for axis in ('x', 'y', 'z')]}
                     for node, attrs in graph.nodes(data=True)]
            path = self.folder / f"attempt-{self.attempt['index']}-final.json"
            from MakroLyzer.builder_modules.lignin.geometry import validate_geometry
            try:
                quality = validate_geometry(graph, require_final=False)
            except (ValueError, RuntimeError) as error:
                quality = {'error': str(error)}
            path.write_text(json.dumps({'attempt': self.attempt, 'optimization': record,
                                        'validation': quality, 'atoms': atoms}, default=str),
                            encoding='utf-8')
