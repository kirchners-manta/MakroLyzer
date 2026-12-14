"""Capture pre-final and first native-final endpoints from the actual replay.

Run from polymer_analysis/. Captures are trusted local diagnostic pickles, never
accepted XYZ exports. Retain the native force field briefly to record its actual
endpoint gradient before comparing any rebuilt field used in later experiments.
"""

import argparse
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import pickle
import sys
import time
import warnings

import numpy as np
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parent
WHOLE = ROOT.parent / 'whole-plan'
sys.path.insert(0, str(WHOLE))
from backend import ReplayBackend, coordinates
from MakroLyzer.builder_modules import globalHelpers as helpers
from MakroLyzer.builder_modules.lignin.builder import LigninBuilder
from MakroLyzer.builder_modules.lignin.growth import LigninStrand
from MakroLyzer.builder_modules.lignin.geometry import validate_geometry


class Captured(BaseException):
    """Stop after the first native final result, before old recovery/retry work."""


def without_times(value):
    """Remove only profiling times when checking deterministic replay contracts."""
    if isinstance(value, dict):
        return {k: without_times(v) for k, v in value.items()
                if not k.endswith('seconds') and k != 'timings'}
    if isinstance(value, list):
        return [without_times(v) for v in value]
    return value


def main():
    """Replay one declared job's first attempt and persist both exact endpoints."""
    parser = argparse.ArgumentParser()
    parser.add_argument('job', help='Existing whole-plan job JSON filename')
    args = parser.parse_args()
    previous = json.loads((WHOLE / args.job).read_text())
    name = Path(args.job).stem
    output = ROOT / 'captures' / name
    output.mkdir(parents=True, exist_ok=False)
    native = helpers._optimize_structure
    manifest = []

    class CaptureBackend(ReplayBackend):
        """Preserve all original intermediate behavior and intercept only final UFF."""

        def __call__(self, graph, max_iterations=1500, **kwargs):
            trace = helpers._OPTIMIZATION_CONTEXT.get()
            if trace['stage'] != 'final':
                return super().__call__(graph, max_iterations, **kwargs)
            assert without_times(trace['calls'][:-1]) == without_times(
                previous['attempts'][0]['optimizer_calls'][:-1]), 'Replay drift before final stage'
            fields = []
            original_builder = AllChem.UFFGetMoleculeForceField

            def retained_field(molecule, *args, **options):
                """Keep the real molecule/field alive without altering its calculation."""
                field = original_builder(molecule, *args, **options)
                fields.append((molecule, field))
                return field

            def save(stage, target, metadata):
                """Persist independent chemistry, coordinates and original final arguments."""
                path = output / f'{stage}.pkl'
                payload = {'graph': deepcopy(target), 'kwargs': deepcopy(kwargs),
                           'max_iterations': max_iterations,
                           'metadata': dict(name=name, stage=stage, source_job=args.job,
                                            source_method=previous['method'], **metadata)}
                with path.open('xb') as stream:
                    pickle.dump(payload, stream, protocol=5)
                manifest.append({'file': str(path.relative_to(ROOT)),
                                 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()})

            save('pre', graph, {'source_noise_seed': kwargs['noise_seed']})
            AllChem.UFFGetMoleculeForceField = retained_field
            began = time.perf_counter()
            try:
                result = native(graph, max_iterations, **kwargs)
            finally:
                AllChem.UFFGetMoleculeForceField = original_builder
            seconds = time.perf_counter() - began
            point = coordinates(result)
            energy = result.graph['uff_optimization']['final_energy']
            matches = []
            for molecule, field in fields:
                actual = float(field.CalcEnergy(tuple(point.ravel())))
                if abs(actual - energy) < 1e-6:
                    matches.append((actual, np.array(field.CalcGrad(tuple(point.ravel())))))
            assert matches, 'Cannot recover selected native endpoint field'
            selected_energy, gradient = matches[0]
            quality = validate_geometry(result)
            expected = (previous['attempts'][0]['backend_calls'][-1].get('first_final_validation')
                        if previous['method'] == 'guarded' else previous['attempts'][0]['validation'])
            assert quality == expected, 'Native final outcome drift'
            save('post', result, {'native_seconds': seconds, 'validation': quality,
                 'native_field_energy': selected_energy,
                 'native_grad_inf': float(np.max(abs(gradient))),
                 'native_grad_rms': float(np.sqrt(np.mean(gradient ** 2)))})
            np.savez(output / 'native-gradient.npz', gradient=gradient, xyz=point)
            raise Captured()

    backend = CaptureBackend(native, previous['method'])
    raw = json.loads(Path(previous['plan']).read_text())
    strand = LigninStrand.from_dict(raw)
    worker = LigninBuilder(raw, relaxation=previous['relaxation'], placement=previous['placement'])
    worker.validate_recipe()
    helpers._optimize_structure = backend
    try:
        with helpers.optimization_trace(previous['base_seed'], intermediate_iterations=500, timings=True):
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                worker.replay_plan(strand)
    except Captured:
        pass
    finally:
        helpers._optimize_structure = native
    assert len(manifest) == 2
    (output / 'manifest.json').write_text(json.dumps({
        'source_job': args.job, 'replay_numerics_match': True, 'snapshots': manifest}, indent=2) + '\n')
    print(name + ': pre/post captured and original outcome reproduced', flush=True)


if __name__ == '__main__':
    main()
