"""Shared helpers for recipe-based structure builders."""

import json
from contextlib import contextmanager
from contextvars import ContextVar
from copy import deepcopy
from pathlib import Path


_OPTIMIZATION_OBSERVER = ContextVar('builder_optimization_observer', default=None)


@contextmanager
def optimization_observer(callback):
    """Temporarily notify callback(stage, graph) before UFF without changing it."""
    token = _OPTIMIZATION_OBSERVER.set({'callback': callback, 'stage': 'seed'})
    try:
        yield
    finally:
        _OPTIMIZATION_OBSERVER.reset(token)


_OPTIMIZATION_CONTEXT = ContextVar('builder_optimization_context', default=None)


@contextmanager
def optimization_trace(seed=0, *, intermediate_iterations=None):
    """Collect every optimizer call, including calls inside placement routines.

    The context is local to this replay. A deterministic noise stream provides
    distinct minimization starts on retry, without changing ordinary callers.
    Yields a record dictionary, retained even if a call raises an exception.
    intermediate_iterations optionally caps placement/growth minimizations;
    seed-only and final relaxation retain the caller's full iteration limit.
    """
    trace = {'seed': seed, 'stage': 'seed', 'step': None, 'calls': [],
             'intermediate_iterations': intermediate_iterations}
    token = _OPTIMIZATION_CONTEXT.set(trace)
    try:
        yield trace
    finally:
        _OPTIMIZATION_CONTEXT.reset(token)


def optimization_stage(stage, step=None):
    """Label subsequent optimizer calls in an active replay trace."""
    trace = _OPTIMIZATION_CONTEXT.get()
    if trace is not None:
        trace.update(stage=stage, step=step)
    # Status also covers explicit recipes, which do not collect retry traces.
    observer = _OPTIMIZATION_OBSERVER.get()
    if observer is not None:
        observer['stage'] = stage


def read_recipe(recipe_file):
    """Read a UTF-8 JSON recipe and return its dictionary.

    Accepts a string or path-like file path. The JSON root must be an object;
    individual builders validate their own recipe fields.

    Example recipe::

        {"monomer": ["G", "G"], "linker": ["4-O-beta"]}

    File access errors propagate to the caller. Invalid JSON or a non-object
    root raises ValueError with the recipe path for context.
    """
    path = Path(recipe_file)
    with path.open(encoding='utf-8') as file:
        try:
            recipe = json.load(file, object_pairs_hook=_unique_fields)
        except json.JSONDecodeError as exc:
            raise ValueError(
                f"Invalid JSON in recipe '{path}' at line {exc.lineno}, "
                f"column {exc.colno}: {exc.msg}"
            ) from exc

    if not isinstance(recipe, dict):
        raise ValueError(f"Recipe '{path}' must contain a JSON object.")
    return recipe


def _unique_fields(pairs):
    """Reject duplicate JSON fields rather than silently changing user input."""
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f'Duplicate JSON field: {key}.')
        result[key] = value
    return result


def molecule_from_graph(graph):
    """Return a sanitized, closed-shell RDKit molecule from explicit bonds.

    Atoms follow graph iteration order, with all hydrogens explicit. Neither
    coordinates nor force-field parameters are needed. This is the shared
    chemical validation boundary for theoretical and coordinate builders;
    the graph and its original Kekule bond orders are left unchanged.
    """
    from rdkit import Chem

    nodes = list(graph)
    if not nodes:
        raise ValueError("Cannot validate an empty molecular graph.")
    # Graph IDs may contain gaps after atom deletion. RDKit instead numbers
    # atoms consecutively from 0; this mapping connects the two representations.
    # The same node order is used later to copy coordinates back correctly.
    indices = {node: index for index, node in enumerate(nodes)}
    # RWMol is an editable RDKit molecule: first populate atoms, then bonds.
    molecule = Chem.RWMol()
    for node in nodes:
        data = graph.nodes[node]
        atom = Chem.Atom(data['element'])
        atom.SetNoImplicit(True)  # Do not invent hydrogens absent from the graph.
        # Use a stored formal charge, or neutral atoms when none is specified.
        atom.SetFormalCharge(int(data.get('formal_charge', 0)))
        molecule.AddAtom(atom)
    # Transfer explicit connectivity; never infer bonds from atom distances.
    # left/right are the two graph node IDs at the ends of each bond.
    bond_types = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
    for left, right, data in graph.edges(data=True):
        order = data.get('bond_order')
        if order not in bond_types:
            raise ValueError(f"Missing or unsupported bond_order {order!r} on {(left, right)}.")
        molecule.AddBond(indices[left], indices[right], bond_types[order])
    # Convert to a regular molecule and let RDKit assign chemical properties
    # such as valence, aromaticity and hybridization, needed for force-field typing.
    molecule = molecule.GetMol()
    Chem.SanitizeMol(molecule)
    # This helper is intended for closed-shell builder products. An incomplete
    # valence can be interpreted as a radical, so reject it before optimization.
    if any(atom.GetNumRadicalElectrons() for atom in molecule.GetAtoms()):
        raise ValueError("Expected a closed-shell structure; check atom valences.")
    return molecule


def optimize_structure(graph, max_iterations=1500):
    """Return a UFF-relaxed graph copy, with diagnostics in uff_optimization.

    max_iterations bounds each minimization. Energies are in kcal/mol and
    coordinates in angstrom. An active optimization_trace also collects internal
    placement calls, selected results and individual minimization attempts.
    Ordinary callers retain deterministic seed-zero noise and existing behavior.
    """
    trace = _OPTIMIZATION_CONTEXT.get()
    observer = _OPTIMIZATION_OBSERVER.get()
    if observer is not None:
        observer['callback'](observer['stage'], graph)
    record = None
    noise_seed = 0
    if trace is not None:
        # A growing strand is relaxed again after later additions. An optional
        # shorter intermediate pass avoids repeatedly converging the whole
        # molecule; the final pass keeps the caller's full budget.
        intermediate = trace.get('intermediate_iterations')
        if intermediate is not None and trace['stage'] in ('placement', 'relaxation'):
            max_iterations = min(max_iterations, intermediate)
        noise_seed = trace['seed'] + len(trace['calls'])
        record = {'stage': trace['stage'], 'step': trace['step'],
                  'atom_count': len(graph), 'max_iterations': max_iterations}
        trace['calls'].append(record)
    try:
        result = _optimize_structure(graph, max_iterations, noise_seed=noise_seed)
    except (ValueError, RuntimeError) as error:
        if record is not None:
            record.update(error=str(error), status='failed')
        raise
    if record is not None:
        record.update(deepcopy(result.graph['uff_optimization']))
    return result


def _optimize_structure(graph, max_iterations=1500, *, noise_seed=0):
    """Return a UFF-relaxed graph copy, retaining IDs, attributes and bonds.

    Requires RDKit and explicit hydrogens. Small reproducible coordinate noise
    breaks exactly linear initial angles. Store convergence and energies in
    graph.graph['uff_optimization']; energies are in kcal/mol. If the iteration
    limit is reached, warn and return the latest geometry.
    """
    import warnings
    import numpy as np
    from rdkit import Chem
    from rdkit.Chem import AllChem

    if isinstance(max_iterations, bool) or not isinstance(max_iterations, int) or max_iterations <= 0:
        raise ValueError("max_iterations must be a positive integer.")
    if not graph:
        raise ValueError("Cannot optimize an empty graph.")
    nodes = list(graph)
    molecule = molecule_from_graph(graph)
    # UFF needs parameters for every atom type, not just an element name.
    if not AllChem.UFFHasAllMoleculeParams(molecule):
        raise ValueError("UFF parameters are unavailable for one or more atoms.")

    positions = np.asarray([
        [graph.nodes[node][key] for key in ('x', 'y', 'z')] for node in nodes
    ], dtype=float)
    if not np.isfinite(positions).all():
        raise ValueError("Optimization requires finite coordinates.")
    # Add tiny displacements so exactly linear angles can bend. Keep the
    # original coordinates for a retry if this leaves severely strained bonds.
    starting_positions = positions.copy()
    positions += np.random.default_rng(noise_seed).normal(0, 0.001, positions.shape)
    # A conformer stores one set of 3D coordinates for the molecule's atoms.
    # Constructed geometry is used directly, rather than generating a new one.
    conformer = Chem.Conformer(len(nodes))
    conformer.Set3D(True)
    for index, position in enumerate(positions):
        conformer.SetAtomPosition(index, tuple(map(float, position)))
    molecule.AddConformer(conformer)
    # Include interactions between disconnected fragments if any are present.
    # All atoms remain free to move; no positional constraints are imposed.
    force_field = AllChem.UFFGetMoleculeForceField(molecule, ignoreInterfragInteractions=False)
    if force_field is None:
        raise ValueError("Could not construct the UFF force field.")
    # Initial energy refers to the slightly perturbed starting coordinates.
    # Minimize updates the conformer in place: 0 means converged, 1 means
    # the iteration limit was reached and more iterations may be required.
    initial_energy = float(force_field.CalcEnergy())
    status = force_field.Minimize(maxIts=max_iterations)
    final_energy = float(force_field.CalcEnergy())
    minimizations = [{'status': status, 'initial_energy': initial_energy, 'final_energy': final_energy}]
    optimized = molecule.GetConformer().GetPositions()
    if not np.isfinite(optimized).all() or not np.isfinite([initial_energy, final_energy]).all():
        raise RuntimeError("UFF produced nonfinite coordinates or energies.")

    # Near-linear starting angles can trap UFF even when it reports convergence.
    # Detect severe bond strain against UFF's own equilibrium lengths, then
    # retry from the input with a larger reproducible displacement. Retain the
    # lower-energy result; each minimization respects the iteration limit.
    strained = False
    for bond in molecule.GetBonds():
        left, right = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        _, equilibrium = AllChem.GetUFFBondStretchParams(molecule, left, right)
        length = np.linalg.norm(optimized[left] - optimized[right])
        if abs(length - equilibrium) > 0.15 * equilibrium:
            strained = True
            break
    if strained:
        retry_positions = starting_positions + np.random.default_rng(noise_seed).normal(
            0, 0.01, starting_positions.shape,
        )
        conformer = molecule.GetConformer()
        for index, position in enumerate(retry_positions):
            conformer.SetAtomPosition(index, tuple(map(float, position)))
        retry_field = AllChem.UFFGetMoleculeForceField(molecule, ignoreInterfragInteractions=False)
        retry_initial = float(retry_field.CalcEnergy())
        retry_status = retry_field.Minimize(maxIts=max_iterations)
        retry_energy = float(retry_field.CalcEnergy())
        minimizations.append({'status': retry_status,
                              'initial_energy': retry_initial if np.isfinite(retry_initial) else None,
                              'final_energy': retry_energy if np.isfinite(retry_energy) else None})
        retry_optimized = molecule.GetConformer().GetPositions()
        if (np.isfinite(retry_optimized).all()
                and np.isfinite([retry_initial, retry_energy]).all()
                and retry_energy < final_energy):
            initial_energy, final_energy = retry_initial, retry_energy
            status, optimized = retry_status, retry_optimized

    # Keep the original graph untouched. Transfer only x/y/z; retain its atom
    # labels, IDs, bond orders and all other existing attributes.
    result = graph.copy()
    for node, position in zip(nodes, optimized):
        result.nodes[node].update(zip(('x', 'y', 'z'), map(float, position)))
    # Store diagnostics on the graph itself, separate from individual atoms.
    # These describe this optimization call, not the entire construction history.
    result.graph['uff_optimization'] = {
        'converged': status == 0, 'status': status,
        'initial_energy': initial_energy, 'final_energy': final_energy,
        'max_iterations': max_iterations,
        'minimizations': minimizations,
    }
    # A finite geometry may still be useful without convergence. Return it with
    # an explicit warning instead of silently treating the step as successful.
    if status != 0:
        warnings.warn(
            f"UFF did not converge within {max_iterations} iterations; returning latest geometry.",
            RuntimeWarning, stacklevel=2,
        )
    return result
