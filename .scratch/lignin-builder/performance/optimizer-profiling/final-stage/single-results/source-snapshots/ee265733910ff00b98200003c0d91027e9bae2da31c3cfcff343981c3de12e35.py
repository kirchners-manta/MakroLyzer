"""Reuse whole-plan summaries, additionally checking continuation and native drift."""

import hashlib
import importlib.util
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
WHOLE = ROOT.parent / 'whole-plan'
OUT = ROOT / 'whole-results'
GUARDED_FINAL_LIMIT = 1500
spec = importlib.util.spec_from_file_location('whole_plan_summary', WHOLE / 'analyze.py')
summary = importlib.util.module_from_spec(spec)
spec.loader.exec_module(summary)
summary.ROOT = OUT


def load_runs():
    """Verify new inputs/certificates and preserve the original table contract."""
    manifest = json.loads((OUT / 'manifest.json').read_text())
    assert manifest['active'] is None and len(manifest['completed']) == 36
    for name, digest in manifest['protocol']['source_sha256'].items():
        current = ROOT.parent / name
        if hashlib.sha256(current.read_bytes()).hexdigest() != digest:
            current = OUT / 'source-snapshots' / (digest + '.py')
        assert hashlib.sha256(current.read_bytes()).hexdigest() == digest, name
    for name, digest in manifest['protocol']['plans_sha256'].items():
        assert hashlib.sha256((OUT / name).read_bytes()).hexdigest() == digest
    rows = []
    for entry in manifest['completed']:
        d = json.loads((OUT / entry['output']).read_text())
        if d['status'] == 'complete':
            assert d['final_topology_verified'] and d['input_unchanged']
            assert d['final_optimization']['converged'] is True
            assert d['final_optimization'].get('scope', 'global') == 'global'
            expected_limits = (GUARDED_FINAL_LIMIT, 1500) if d['method'] == 'guarded' else (1500,)
            assert d['final_optimization']['max_iterations'] in expected_limits
            if d['method'] == 'native':
                original = np.load((WHOLE / entry['output']).with_suffix('.npz'))
                current = np.load((OUT / entry['output']).with_suffix('.npz'))
                assert np.array_equal(original['atom_ids'], current['atom_ids'])
                assert np.array_equal(original['xyz'], current['xyz']), 'Native control drifted'
        calls = [c for a in d.get('attempts', []) for c in a.get('backend_calls', [])]
        if d['status'] == 'timed_out':
            calls += d.get('backend_calls', [])
        rows.append(dict(entry, replay_seconds=d.get('elapsed_seconds'),
            final_energy=d.get('final_energy'), rg_angstrom=d.get('final_radius_of_gyration_angstrom'),
            optimizer_calls=len(calls), completed_attempts=sum('seconds' in a for a in d.get('attempts', [])),
            prepared_trials=sum(t.get('policy') == 'prep' for c in calls for t in c['trials']),
            native_fallbacks=sum('native_fallback_reason' in c for c in calls),
            strain_retries=sum(any(t.get('noise_scale') == .01 for t in c['trials']) for c in calls),
            final_recoveries=sum(bool(c.get('final_recovery')) for c in calls),
            continuations=sum('continuation' in c for c in calls),
            successful_continuations=sum(c.get('continuation', {}).get('validation', {}).get('valid', False)
                                         for c in calls),
            placement_seconds=sum(c.get('seconds', 0) for c in calls if c['stage'] == 'placement'),
            growth_seconds=sum(c.get('seconds', 0) for c in calls if c['stage'] == 'relaxation'),
            final_seconds=sum(c.get('seconds', 0) for c in calls if c['stage'] == 'final')))
    return manifest, rows


def main():
    """Write the same all-work, acceptance and conformation comparisons as before."""
    summary.load_runs = load_runs
    summary.main()
    (OUT / 'analysis-provenance.json').write_text(json.dumps({
        'wrapper_sha256': hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        'parent_analysis_sha256': hashlib.sha256((WHOLE / 'analyze.py').read_bytes()).hexdigest(),
        'manifest_sha256': hashlib.sha256((OUT / 'manifest.json').read_bytes()).hexdigest(),
        'native_control_coordinates_match_previous_bitwise': True,
        'source_and_plan_hashes_verified': True}, indent=2) + '\n')


if __name__ == '__main__':
    main()
