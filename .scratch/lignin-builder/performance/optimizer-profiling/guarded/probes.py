"""Distinguish stopping, near-linearity and adapter/cache hypotheses in isolation."""

import json
from pathlib import Path
import pickle
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from compare import make_field
from experiment import angle_diagnostics


def main():
    """Check the captured bad endpoint using a fresh UFF field and derivative ladder."""
    root = Path(__file__).resolve().parent.parent
    output = root / 'guarded/endpoint-probes.json'
    if output.exists():
        raise ValueError('Choose a fresh diagnostic directory')
    with (root / 'beta-global/beta-global-n14-seed0.pkl').open('rb') as stream:
        saved = pickle.load(stream)
    graph = saved['graph']
    xyz = np.load(root / 'beta-global-n14-seed0-lbfgsb-r0.npz')['intermediate']
    moving = np.ones(len(graph), dtype=bool)
    molecule, field = make_field(graph, xyz, moving)
    x = xyz.ravel()
    energy = float(field.CalcEnergy(tuple(x)))
    gradient = np.array(field.CalcGrad(tuple(x)))
    previous = json.loads((root / 'beta-global-n14-seed0-lbfgsb-r0.json').read_text())
    assert abs(energy - previous['intermediate_energy']) < 1e-8
    assert abs(np.max(abs(gradient)) - previous['intermediate_grad_inf']) < 1e-5
    # Derivative behavior at this nearly linear endpoint is probed over several
    # scales. A correct adapter must agree where the finite differences resolve
    # the sharp variation; broad steps need not approximate a local derivative.
    selected = np.argsort(abs(gradient))[-6:]
    checks = []
    for h in (1e-4, 1e-6, 1e-8, 1e-10):
        values = []
        for index in selected:
            delta = np.zeros_like(x)
            delta[index] = h
            numeric = (field.CalcEnergy(tuple(x + delta)) -
                       field.CalcEnergy(tuple(x - delta))) / (2 * h)
            values.append({'index': int(index), 'analytic': float(gradient[index]),
                           'numeric': float(numeric),
                           'scaled_error': abs(float(numeric - gradient[index])) /
                           max(1, abs(float(numeric)), abs(float(gradient[index])))})
        checks.append({'step_angstrom': h, 'values': values})
    # A displacement of the angle's central atom probes sensitivity directly.
    # Keep topology and UFF identical; these are observations, not optimization.
    straight = angle_diagnostics(graph, xyz)
    center = list(graph).index(straight['atom_ids'][1])
    sensitivity = []
    for scale in (0.0, 1e-6, 1e-4, 1e-3):
        point = xyz.copy()
        point[center, 0] += scale
        e = float(field.CalcEnergy(tuple(point.ravel())))
        grad = np.array(field.CalcGrad(tuple(point.ravel())))
        sensitivity.append({'central_atom_x_displacement_angstrom': scale,
                            'energy': e, 'max_gradient': float(np.max(abs(grad))),
                            'angles': angle_diagnostics(graph, point)})
    result = {'fresh_field_energy': energy, 'fresh_field_max_gradient': float(np.max(abs(gradient))),
              'matches_original_field': True, 'derivative_ladder': checks,
              'near_linear_sensitivity': sensitivity}
    output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'derivative_ladder'}, indent=2))


if __name__ == '__main__':
    main()
