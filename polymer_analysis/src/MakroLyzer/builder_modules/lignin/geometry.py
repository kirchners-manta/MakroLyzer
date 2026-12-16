"""Geometry alternatives and acceptance checks for automatic lignin replay."""

import networkx as nx
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation

from MakroLyzer.builder_modules.globalHelpers import molecule_from_graph
from MakroLyzer.dictionaries import dictVdW


BOND_TOLERANCE = 0.25
CLASH_SCALE = 0.6


def vary_incoming_torsions(graph, incoming_ids, rng):
    """Rotate new components around interunit bridge bonds in place.

    A bridge is the sole connection to the moving component. Rotating around
    that bond preserves bond lengths, adjacent angles and intrinsic closures.
    Existing units stay fixed; cyclic interunit connections are never cut.
    rng is a local numpy Generator seeded for this replay attempt.
    """
    incoming_ids = set(incoming_ids)
    for left, right in list(nx.bridges(graph)):
        if graph.nodes[left]['monomer_id'] == graph.nodes[right]['monomer_id']:
            continue
        cut = nx.Graph(graph)
        cut.remove_edge(left, right)
        members = nx.node_connected_component(cut, right)
        if not all(graph.nodes[node]['monomer_id'] in incoming_ids for node in members):
            members = nx.node_connected_component(cut, left)
        if not all(graph.nodes[node]['monomer_id'] in incoming_ids for node in members):
            continue
        a = np.array([graph.nodes[left][key] for key in ('x', 'y', 'z')])
        b = np.array([graph.nodes[right][key] for key in ('x', 'y', 'z')])
        axis = b - a
        length = np.linalg.norm(axis)
        if not np.isfinite(length) or length < 1e-8:
            continue  # Final geometry validation will reject a degenerate bond.
        rotation = Rotation.from_rotvec(axis / length * rng.uniform(-np.pi, np.pi))
        for node in members:
            point = np.array([graph.nodes[node][key] for key in ('x', 'y', 'z')])
            graph.nodes[node].update(zip(('x', 'y', 'z'), map(float, rotation.apply(point - a) + a)))


def validate_geometry(graph, *, require_final=True, require_convergence=True):
    """Check convergence, finite coordinates, UFF bond lengths and severe clashes.

    Bond errors are relative to UFF equilibrium lengths (25% limit). Nonbonded
    pairs at less than 60% of their summed van der Waals radii are rejected;
    directly bonded and common-neighbor (1–3) pairs are excluded. Coordinates
    and radii are in angstrom. These are acceptance checks, not a physical
    accuracy guarantee. No minimization runs here, including when loading files.
    require_final=False inspects finite energies, bonds and clashes for placement
    ranking only; it does not certify convergence or final acceptance.
    require_convergence=False permits a native iteration-limit result (status 1)
    as a starting structure; unrestricted scope and geometry checks still apply.
    """
    from rdkit.Chem import AllChem

    nodes = list(graph)
    positions = np.asarray([[graph.nodes[node].get(key, np.nan) for key in ('x', 'y', 'z')]
                            for node in nodes], dtype=float)
    result = {'valid': False, 'reasons': [], 'bond_tolerance': BOND_TOLERANCE,
              'clash_scale': CLASH_SCALE}
    if not len(nodes) or not np.isfinite(positions).all():
        result['reasons'].append('Coordinates are missing or nonfinite.')
        return result
    optimization = graph.graph.get('uff_optimization', {})
    if not isinstance(optimization, dict):
        result['reasons'].append('UFF diagnostics are malformed.')
        return result
    if require_final and optimization.get('scope', 'global') != 'global':
        result['reasons'].append('Final geometry requires unrestricted UFF optimization.')
    converged = (optimization.get('converged') is True
                 and type(optimization.get('status')) is int and optimization['status'] == 0)
    iteration_limit = (optimization.get('converged') is False
                       and type(optimization.get('status')) is int and optimization['status'] == 1)
    if require_final and not (converged or (not require_convergence and iteration_limit)):
        result['reasons'].append('Final UFF optimization did not converge.')
    energies = [optimization.get(name, np.nan) for name in ('initial_energy', 'final_energy')]
    if any(type(value) not in (int, float) for value in energies) or not np.isfinite(energies).all():
        result['reasons'].append('UFF energies are missing or nonfinite.')
    molecule = molecule_from_graph(graph)
    errors = []
    worst_bond = None
    for bond in molecule.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        params = AllChem.GetUFFBondStretchParams(molecule, a, b)
        if params is None:
            result['reasons'].append('A bond has no UFF reference length.')
            continue
        equilibrium = params[1]
        distance = float(np.linalg.norm(positions[a] - positions[b]))
        error = abs(distance / equilibrium - 1)
        errors.append(error)
        if worst_bond is None or error > worst_bond['relative_error']:
            worst_bond = {'atoms': [nodes[a], nodes[b]],
                          'units': [graph.nodes[nodes[a]].get('monomer_id'),
                                    graph.nodes[nodes[b]].get('monomer_id')],
                          'distance_angstrom': distance, 'reference_angstrom': equilibrium,
                          'relative_error': float(error)}
    result['max_relative_bond_error'] = float(max(errors, default=0))
    result['worst_bond'] = worst_bond
    if result['max_relative_bond_error'] > BOND_TOLERANCE:
        result['reasons'].append('A bond length exceeds the UFF-relative tolerance.')
    radii_table = dictVdW()
    radii = [radii_table[graph.nodes[node]['element']] for node in nodes]
    clashes = 0
    worst_clash = None
    # A spatial index avoids an all-pairs distance matrix for long strands.
    for a, b in cKDTree(positions).query_pairs(2 * max(radii) * CLASH_SCALE):
        left, right = nodes[a], nodes[b]
        if graph.has_edge(left, right) or set(graph[left]).intersection(graph[right]):
            continue
        distance = float(np.linalg.norm(positions[a] - positions[b]))
        threshold = CLASH_SCALE * (radii[a] + radii[b])
        if distance < threshold:
            clashes += 1
            ratio = distance / threshold
            if worst_clash is None or ratio < worst_clash['threshold_ratio']:
                worst_clash = {'atoms': [left, right],
                               'units': [graph.nodes[left].get('monomer_id'),
                                         graph.nodes[right].get('monomer_id')],
                               'distance_angstrom': distance, 'threshold_angstrom': threshold,
                               'threshold_ratio': float(ratio)}
    result['severe_clashes'] = clashes
    result['worst_clash'] = worst_clash
    if clashes:
        result['reasons'].append('Severe nonbonded contacts remain.')
    result['valid'] = not result['reasons']
    return result
