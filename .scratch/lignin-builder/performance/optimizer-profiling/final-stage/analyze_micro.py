"""Summarize controlled failures honestly, including equal-budget history control."""

import csv
import hashlib
import json
from pathlib import Path
import statistics

ROOT = Path(__file__).resolve().parent


def main():
    """Record native controls separately from targeted rescue cases and extra cost."""
    rows = []
    for folder in sorted((ROOT / 'captures').iterdir()):
        source = json.loads((folder / 'manifest.json').read_text())
        for item in source['snapshots']:
            assert hashlib.sha256((ROOT / item['file']).read_bytes()).hexdigest() == item['sha256']
        native = json.loads((ROOT / f'{folder.name}-native.json').read_text())
        for method in ('native', 'continue500', 'continue1500', 'polish', 'single3000'):
            d = json.loads((ROOT / f'{folder.name}-{method}.json').read_text())
            incremental = method.startswith('continue')
            rows.append({'case': folder.name, 'source_method': folder.name.rsplit('-', 1)[-1],
                'method': method, 'valid': d['validation']['valid'], 'measured_seconds': d['seconds'],
                'incremental_time_only': incremental,
                'policy_final_seconds': (native['seconds'] + d['seconds'] if not native['validation']['valid']
                                         else native['seconds']) if incremental else d['seconds'],
                'native_final_budget': d.get('optimization', {}).get('max_iterations'),
                'energy': d['optimization']['final_energy']})
    with (ROOT / 'micro-summary.csv').open('w') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    summary = []
    for method in ('native', 'continue500', 'continue1500', 'polish', 'single3000'):
        failed = [r for r in rows if r['source_method'] == 'guarded' and r['method'] == method]
        controls = [r for r in rows if r['source_method'] == 'native' and r['method'] == method]
        summary.append({'method': method, 'targeted_rescues': sum(r['valid'] for r in failed),
                        'native_controls_valid': sum(r['valid'] for r in controls),
                        'median_failed_case_measured_seconds': statistics.median(r['measured_seconds'] for r in failed),
                        'median_failed_case_policy_final_seconds': statistics.median(r['policy_final_seconds'] for r in failed)})
    (ROOT / 'micro-summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
