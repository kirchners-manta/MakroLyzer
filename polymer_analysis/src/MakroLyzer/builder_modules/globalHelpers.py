"""Shared helpers for recipe-based structure builders."""

import json
from contextlib import contextmanager
from contextvars import ContextVar
from copy import deepcopy
from pathlib import Path
from time import perf_counter


_OPTIMIZATION_OBSERVER = ContextVar('builder_optimization_observer', default=None)


@contextmanager
def optimization_observer(callback):
    """Notify callback(stage, graph, movable_atoms=...) before scoped UFF calls.

    Unrestricted calls retain the original two-argument notification. Staged
    placement also supplies phase=screen/refine/retry when a trace is active.
    """
    token = _OPTIMIZATION_OBSERVER.set({'callback': callback, 'stage': 'seed'})
    try:
        yield
    finally:
        _OPTIMIZATION_OBSERVER.reset(token)


_OPTIMIZATION_REGION = ContextVar('builder_optimization_region', default=None)


@contextmanager
def optimization_region(selector):
    """Scope a callable selecting movable graph-node IDs for nested UFF calls.

    The selector receives each actual trial graph, so internal connector trials
    retain their own chemistry, coordinates and atom-to-index mapping.
    """
    token = _OPTIMIZATION_REGION.set(selector)
    try:
        yield
    finally:
        _OPTIMIZATION_REGION.reset(token)


_OPTIMIZATION_CONTEXT = ContextVar('builder_optimization_context', default=None)


@contextmanager
def optimization_trace(seed=0, *, intermediate_iterations=None, timings=False, optimizer='native', event_callback=None,
                       require_convergence=True):
    """Collect every optimizer call, including calls inside placement routines.

    The context is local to this replay. A deterministic noise stream provides
    distinct minimization starts on retry, without changing ordinary callers.
    Yields a record dictionary, retained even if a call raises an exception.
    intermediate_iterations optionally caps placement/growth minimizations;
    seed-only and final relaxation retain the caller's full iteration limit.
    optimizer selects the experimental lignin guarded intermediate optimizer;
    native remains the default. timings=True adds wall-clock measurements for profiling; ordinary traces
    remain deterministic and do not contain elapsed times. event_callback, when
    supplied, receives the start, finish or failure record and corresponding graph.
    require_convergence controls whether guarded final recovery is needed for an
    otherwise valid native result that reached its iteration limit.
    """
    trace = {'seed': seed, 'stage': 'seed', 'step': None, 'calls': [],
             'intermediate_iterations': intermediate_iterations, 'timings': timings,
             'event_callback': event_callback}
    if optimizer not in ('native', 'guarded'):
        raise ValueError("optimizer must be 'native' or 'guarded'.")
    if optimizer == 'guarded':
        from MakroLyzer.builder_modules.lignin.guarded import GuardedOptimizer
        trace['backend'] = GuardedOptimizer(_optimize_structure, require_convergence=require_convergence)
    token = _OPTIMIZATION_CONTEXT.set(trace)
    try:
        yield trace
    finally:
        _OPTIMIZATION_CONTEXT.reset(token)


@contextmanager
def optimization_phase(phase):
    """Label calls within one placement pass without resetting its noise stream."""
    trace = _OPTIMIZATION_CONTEXT.get()
    previous = trace.get('phase') if trace is not None else None
    if trace is not None:
        trace['phase'] = phase
    try:
        yield
    finally:
        if trace is not None:
            if previous is None:
                trace.pop('phase', None)
            else:
                trace['phase'] = previous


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


def optimize_structure(graph, max_iterations=1500, *, movable_nodes=None):
    """Return a UFF-relaxed graph copy, with diagnostics in uff_optimization.

    max_iterations bounds each minimization. Energies are in kcal/mol and
    coordinates in angstrom. An active optimization_trace also collects internal
    placement calls, selected results and individual minimization attempts.
    movable_nodes optionally limits movement to graph-node IDs; all atoms and
    their interactions remain in UFF. A scoped region selector supplies the set
    for internal calls. Ordinary callers retain deterministic seed-zero behavior.
    """
    trace = _OPTIMIZATION_CONTEXT.get()
    selector = _OPTIMIZATION_REGION.get()
    if movable_nodes is None and selector is not None:
        movable_nodes = selector(graph)
    if movable_nodes is not None:
        movable_nodes = frozenset(movable_nodes)
        if not movable_nodes or not movable_nodes <= set(graph):
            raise ValueError('Movable nodes must be a nonempty subset of the graph.')
    observer = _OPTIMIZATION_OBSERVER.get()
    if observer is not None:
        options = {} if movable_nodes is None else {'movable_atoms': len(movable_nodes)}
        if trace is not None and trace.get('phase') is not None:
            options['phase'] = trace['phase']
        observer['callback'](observer['stage'], graph, **options)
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
        if trace.get('phase') is not None:
            record['phase'] = trace['phase']
        if movable_nodes is not None:
            record.update(scope='local', movable_atoms=len(movable_nodes),
                          fixed_atoms=len(graph) - len(movable_nodes))
        trace['calls'].append(record)
        if trace['event_callback'] is not None:
            trace['event_callback']('started', deepcopy(record), graph)
    started = perf_counter() if trace is not None and trace['timings'] else None
    try:
        # Do not pass a new keyword on the old path: preserve existing callers
        # and their deterministic all-atom behavior exactly.
        options = {} if movable_nodes is None else {'movable_nodes': movable_nodes}
        if started is not None:
            options['collect_timings'] = True
        backend = trace.get('backend') if trace is not None else None
        if backend is None:
            result = _optimize_structure(graph, max_iterations, noise_seed=noise_seed, **options)
        else:
            result = backend(graph, max_iterations, stage=trace['stage'],
                             diagnostics=record, noise_seed=noise_seed, **options)
    except (ValueError, RuntimeError) as error:
        if record is not None:
            record.update(error=str(error), status='failed')
            if started is not None:
                record['elapsed_seconds'] = perf_counter() - started
            if trace['event_callback'] is not None:
                trace['event_callback']('failed', deepcopy(record), graph)
        raise
    if record is not None:
        record.update(deepcopy(result.graph['uff_optimization']))
        if started is not None:
            record['elapsed_seconds'] = perf_counter() - started
        if trace['event_callback'] is not None:
            trace['event_callback']('finished', deepcopy(record), result)
    return result


def _optimize_structure(graph, max_iterations=1500, *, noise_seed=0, movable_nodes=None,
                        collect_timings=False):
    """Return a UFF-relaxed graph copy, retaining IDs, attributes and bonds.

    Requires RDKit and explicit hydrogens. Small reproducible coordinate noise
    breaks exactly linear initial angles. Store convergence and energies in
    graph.graph['uff_optimization']; energies are in kcal/mol. If the iteration
    limit is reached, warn and return the latest geometry. movable_nodes limits
    perturbations and movement to graph IDs; collect_timings adds profiling-only
    wall times without changing the optimization. Fixed atoms stay in the field.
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
    # Noise must never displace a frozen atom, even before minimization. Keep
    # the original random array shape so the unrestricted path is unchanged.
    moving = np.array([movable_nodes is None or node in movable_nodes for node in nodes])
    noise = np.random.default_rng(noise_seed).normal(0, 0.001, positions.shape)
    positions[moving] += noise[moving]
    # A conformer stores one set of 3D coordinates for the molecule's atoms.
    # Constructed geometry is used directly, rather than generating a new one.
    conformer = Chem.Conformer(len(nodes))
    conformer.Set3D(True)
    for index, position in enumerate(positions):
        conformer.SetAtomPosition(index, tuple(map(float, position)))
    molecule.AddConformer(conformer)
    # Include interactions between disconnected fragments if any are present.
    # Frozen atoms stay present, including their interactions with movable atoms.
    field_started = perf_counter() if collect_timings else 0
    force_field = AllChem.UFFGetMoleculeForceField(molecule, ignoreInterfragInteractions=False)
    if force_field is None:
        raise ValueError("Could not construct the UFF force field.")
    if movable_nodes is not None:
        for index in np.flatnonzero(~moving):
            force_field.AddFixedPoint(int(index))
        force_field.Initialize()
    field_seconds = perf_counter() - field_started if collect_timings else 0
    # Initial energy refers to the slightly perturbed starting coordinates.
    # Minimize updates the conformer in place: 0 means converged, 1 means
    # the iteration limit was reached and more iterations may be required.
    initial_energy = float(force_field.CalcEnergy())
    minimize_started = perf_counter() if collect_timings else 0
    status = force_field.Minimize(maxIts=max_iterations)
    minimize_seconds = perf_counter() - minimize_started if collect_timings else 0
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
        retry_positions = starting_positions.copy()
        noise = np.random.default_rng(noise_seed).normal(0, 0.01, starting_positions.shape)
        retry_positions[moving] += noise[moving]
        conformer = molecule.GetConformer()
        for index, position in enumerate(retry_positions):
            conformer.SetAtomPosition(index, tuple(map(float, position)))
        field_started = perf_counter() if collect_timings else 0
        retry_field = AllChem.UFFGetMoleculeForceField(molecule, ignoreInterfragInteractions=False)
        if movable_nodes is not None:
            for index in np.flatnonzero(~moving):
                retry_field.AddFixedPoint(int(index))
            retry_field.Initialize()
        if collect_timings:
            field_seconds += perf_counter() - field_started
        retry_initial = float(retry_field.CalcEnergy())
        minimize_started = perf_counter() if collect_timings else 0
        retry_status = retry_field.Minimize(maxIts=max_iterations)
        if collect_timings:
            minimize_seconds += perf_counter() - minimize_started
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
    if collect_timings:
        result.graph['uff_optimization']['timings'] = {
            'force_field_seconds': field_seconds, 'minimize_seconds': minimize_seconds}
    if movable_nodes is not None:
        result.graph['uff_optimization'].update(
            scope='local', movable_atoms=int(moving.sum()), fixed_atoms=int((~moving).sum()))
    # A finite geometry may still be useful without convergence. Return it with
    # an explicit warning instead of silently treating the step as successful.
    if status != 0:
        warnings.warn(
            f"UFF did not converge within {max_iterations} iterations; returning latest geometry.",
            RuntimeWarning, stacklevel=2,
        )
    return result
