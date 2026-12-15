"""Measure residual forces and gradient consistency at captured final states."""

import json
from pathlib import Path
import pickle

import numpy as np

from methods import coordinates, make_field, continuation_field
from compare import gradient_check
from experiment import angle_diagnostics

ROOT = Path(__file__).resolve().parent


def main():
    """Record both well-behaved and problematic derivatives without filtering cases."""
    rows = []
    for folder in sorted((ROOT / 'captures').iterdir()):
        assert (folder / 'manifest.json').exists(), 'Wait for capture completion'
        with (folder / 'pre.pkl').open('rb') as stream:
            pre = pickle.load(stream)
        for stage in ('pre', 'post'):
            with (folder / f'{stage}.pkl').open('rb') as stream:
                saved = pickle.load(stream)
            graph = saved['graph']
            xyz = coordinates(graph)
            if stage == 'pre':
                # This is the actual initial point used by the first native
                # final minimization, including its original 0.001-A noise.
                xyz += np.random.default_rng(saved['kwargs']['noise_seed']).normal(0, .001, xyz.shape)
            moving = np.ones(len(graph), dtype=bool)
            molecule, field = make_field(graph, xyz, moving)
            energy = float(field.CalcEnergy())
            gradient = np.array(field.CalcGrad())
            row = {'case': folder.name, 'stage': stage, 'energy': energy,
                   'grad_inf': float(np.max(abs(gradient))),
                   'grad_rms': float(np.sqrt(np.mean(gradient ** 2))),
                   'angles': angle_diagnostics(graph, xyz)}
            if stage == 'post':
                original = np.load(folder / 'native-gradient.npz')['gradient']
                row['rebuilt_energy_difference'] = energy - saved['metadata']['native_field_energy']
                row['rebuilt_gradient_inf_difference'] = float(np.max(abs(original - gradient)))
                molecule, field = continuation_field(graph, pre['graph'], pre['kwargs']['noise_seed'])
                energy = float(field.CalcEnergy())
                gradient = np.array(field.CalcGrad())
                row['energy'] = energy
                row['original_field_gradient_inf_difference'] = float(np.max(abs(original - gradient)))
                assert row['original_field_gradient_inf_difference'] < 1e-8
                row['grad_inf'] = float(np.max(abs(gradient)))
                row['grad_rms'] = float(np.sqrt(np.mean(gradient ** 2)))
            try:
                row['derivative_check'] = gradient_check(field, xyz, moving)
                row['derivatives_pass'] = True
            except AssertionError as error:
                row.update(derivatives_pass=False, derivative_check_error=str(error))
            rows.append(row)
            print(folder.name, stage, f"gradient={row['grad_inf']:.6g}",
                  'derivatives_pass=' + str(row['derivatives_pass']), flush=True)
    (ROOT / 'diagnostics.json').write_text(json.dumps(rows, indent=2) + '\n')


if __name__ == '__main__':
    main()
