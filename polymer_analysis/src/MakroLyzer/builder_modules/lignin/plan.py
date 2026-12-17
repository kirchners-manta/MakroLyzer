"""Versioned coordinate-free lignin plans and chemistry-preserving replay checks.

The native format stores the chemical graph as well as construction provenance.
Loading verifies both representations, then restores the saved graph, including
its atom identities and additional JSON attributes. No geometry runs on load.
"""

from collections import Counter
from dataclasses import asdict
import json
from pathlib import Path

from MakroLyzer.graphs import GraphManager
from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.lignin.growth import LigninStrand


PLAN_MODE = 'lignin-plan'
PLAN_VERSION = 1


def strand_to_dict(strand):
    """Return an independent JSON-compatible native plan for a LigninStrand."""
    graph = strand.graph
    return _json_data({
        'mode': PLAN_MODE,
        'schema_version': PLAN_VERSION,
        **({'ralph-rules': True} if strand.ralph_rules else {}),
        'strand_id': strand.strand_id,
        'seed': {'monomer_id': strand.seed[0], 'monomer_type': strand.seed[1]},
        'steps': [asdict(step) for step in strand.history],
        'topology': {
            'atoms': [{'id': node, 'data': dict(data)} for node, data in graph.nodes(data=True)],
            'bonds': [{'atoms': [left, right], 'data': dict(data)}
                      for left, right, data in graph.edges(data=True)],
            'data': dict(graph.graph),
        },
        'paths': [asdict(path) for path in strand.paths],
        'motifs': [asdict(motif) for motif in strand.motifs],
        'heads': {'main': strand.main_head, 'branches': strand.branch_heads},
        'allocation': {
            'next_monomer_id': strand._next_monomer_id,
            'next_atom_id': strand._next_atom_id,
        },
    })


def strand_from_dict(data):
    """Validate a native plan and return its restored coordinate-free strand.

    Replay chemistry only to check references, prerequisites and saved state.
    Restore the actual saved graph after that check; never infer bonds from
    coordinates or silently replace inconsistent saved chemistry with a replay.
    Unsupported versions and malformed/inconsistent plans raise ValueError.
    """
    data = _json_data(data)
    fields = {'mode', 'schema_version', 'strand_id', 'seed', 'steps', 'topology',
              'paths', 'motifs', 'heads', 'allocation'}
    if isinstance(data, dict) and 'ralph-rules' in data:
        fields.add('ralph-rules')
    _fields(data, fields, 'Lignin plan')
    if data['mode'] != PLAN_MODE:
        raise ValueError(f"Unsupported lignin recipe mode: {data['mode']!r}.")
    if type(data['schema_version']) is not int or data['schema_version'] != PLAN_VERSION:
        raise ValueError(f"Unsupported lignin plan schema_version: {data['schema_version']!r}.")
    _fields(data['seed'], {'monomer_id', 'monomer_type'}, 'Plan seed')
    strand = LigninStrand(data['seed']['monomer_type'], strand_id=data['strand_id'],
                          monomer_id=data['seed']['monomer_id'], ralph_rules=data.get('ralph-rules', False))
    if not isinstance(data['steps'], list):
        raise ValueError('Plan steps must be a list.')
    for index, record in enumerate(data['steps']):
        if not isinstance(record, dict):
            raise ValueError(f'Plan step {index} must be an object.')
        incoming = record.get('incoming')
        if (not isinstance(incoming, list) or not incoming
                or any(not isinstance(unit, list) or len(unit) != 2 for unit in incoming)):
            raise ValueError(f'Plan step {index} requires ordered [monomer ID, type] incoming entries.')
        if not {'linker', 'target_id', 'start_branch'}.issubset(record):
            raise ValueError(f'Plan step {index} is missing linker, target_id or start_branch.')
        try:
            step = strand.add(record['linker'], tuple(unit[1] for unit in incoming),
                              target_id=record['target_id'], start_branch=record['start_branch'])
        except ValueError as error:
            raise ValueError(f'Invalid lignin plan step {index}: {error}') from error
        # JSON comparison distinguishes booleans/floats from integer IDs and
        # checks every role, head update and precursor reference, not just types.
        if _canonical(asdict(step)) != _canonical(record):
            raise ValueError(f'Plan step {index} has inconsistent identities, roles or head updates.')

    expected = strand_to_dict(strand)
    for field in ('paths', 'motifs', 'heads', 'allocation'):
        if _canonical(data[field]) != _canonical(expected[field]):
            raise ValueError(f'Saved lignin plan {field} does not match its construction history.')
    saved = _read_topology(data['topology'])
    _validate_saved_graph(strand.graph, saved)
    # The validated serialized graph is authoritative, retaining attributes
    # that are not involved in chemical reconstruction (for example annotations).
    strand._graph = saved
    return strand


def save_plan(strand, path, *, overwrite=False):
    """Write a native plan as UTF-8 JSON, protecting existing files by default."""
    if not isinstance(overwrite, bool):
        raise ValueError('overwrite must be a boolean.')
    text = json.dumps(strand_to_dict(strand), indent=2, ensure_ascii=False, allow_nan=False) + '\n'
    path = Path(path)
    with path.open('w' if overwrite else 'x', encoding='utf-8') as file:
        file.write(text)
    return path


def load_plan(path):
    """Read and validate a native plan, returning a strand without running UFF."""
    return strand_from_dict(globalHelpers.read_recipe(path))


def matching_atoms(expected, actual):
    """Verify formula/connectivity/orders and map expected IDs to actual IDs.

    Atom identity is (monomer_id, atom_label), including numbered template
    hydrogens. This checks unit/site identity rather than unconstrained graph
    isomorphism, and permits geometry replay to allocate different atom IDs.
    Raise ValueError if either identity or chemistry differs.
    """
    expected_atoms = _atom_identities(expected)
    actual_atoms = _atom_identities(actual)
    expected_formula = Counter(data['element'] for _, data in expected.nodes(data=True))
    actual_formula = Counter(data['element'] for _, data in actual.nodes(data=True))
    if expected_formula != actual_formula:
        raise ValueError('Lignin formula differs from the theoretical plan.')
    if expected_atoms.keys() != actual_atoms.keys():
        raise ValueError('Lignin unit/atom identities differ from the theoretical plan.')
    mapping = {node: actual_atoms[identity] for identity, node in expected_atoms.items()}
    for left, right in mapping.items():
        a, b = expected.nodes[left], actual.nodes[right]
        if any(a.get(key, 0 if key == 'formal_charge' else None)
               != b.get(key, 0 if key == 'formal_charge' else None)
               for key in ('element', 'monomer_type', 'template_label', 'formal_charge')):
            raise ValueError('Lignin atom chemistry differs from the theoretical plan.')
    inverse = {node: identity for identity, node in actual_atoms.items()}
    expected_keys = {node: identity for identity, node in expected_atoms.items()}
    def bonds(graph, identities):
        return {frozenset((identities[left], identities[right])): data.get('bond_order')
                for left, right, data in graph.edges(data=True)}
    if bonds(expected, expected_keys) != bonds(actual, inverse):
        raise ValueError('Lignin connectivity or bond orders differ from the theoretical plan.')
    return mapping


def _validate_saved_graph(expected, saved):
    """Check saved atom IDs, scientific metadata and bonds against valid history."""
    if set(expected) != set(saved):
        raise ValueError('Saved topology atom IDs do not match the construction history.')
    keys = ('index', 'element', 'atom_label', 'template_label', 'monomer_id', 'monomer_type', 'degree')
    for node in expected:
        data = saved.nodes[node]
        if any(key not in data for key in keys) or _canonical(
                {key: data.get(key) for key in keys}) != _canonical(
                {key: expected.nodes[node][key] for key in keys}):
            raise ValueError(f'Saved topology has inconsistent identity or degree at atom {node}.')
        if {'x', 'y', 'z'}.intersection(data):
            raise ValueError('A theoretical lignin plan must not contain coordinates.')
        if 'formal_charge' in data and type(data['formal_charge']) is not int:
            raise ValueError('Formal charges must be integers.')
    matching_atoms(expected, saved)
    for left, right, data in expected.edges(data=True):
        if (not saved.has_edge(left, right) or _canonical({
                key: saved.edges[left, right].get(key) for key in ('bond_order', 'linkage')
        }) != _canonical({key: data.get(key) for key in ('bond_order', 'linkage')})):
            raise ValueError('Saved topology bonds do not match the construction history.')
    globalHelpers.molecule_from_graph(saved)


def _read_topology(data):
    """Decode an explicit graph, rejecting duplicate or dangling references."""
    _fields(data, {'atoms', 'bonds', 'data'}, 'Plan topology')
    if not isinstance(data['atoms'], list) or not isinstance(data['bonds'], list):
        raise ValueError('Plan topology atoms and bonds must be lists.')
    if not isinstance(data['data'], dict):
        raise ValueError('Plan topology data must be an object.')
    graph = GraphManager()
    graph.graph.update(data['data'])
    for atom in data['atoms']:
        _fields(atom, {'id', 'data'}, 'Topology atom')
        identity = atom['id']
        if type(identity) is not int or identity < 0 or identity in graph:
            raise ValueError('Topology atom IDs must be unique nonnegative integers.')
        if not isinstance(atom['data'], dict):
            raise ValueError('Topology atom data must be an object.')
        graph.add_node(identity, **atom['data'])
    for bond in data['bonds']:
        _fields(bond, {'atoms', 'data'}, 'Topology bond')
        atoms = bond['atoms']
        if (not isinstance(atoms, list) or len(atoms) != 2
                or any(type(node) is not int or node not in graph for node in atoms)
                or atoms[0] == atoms[1] or graph.has_edge(*atoms)):
            raise ValueError('Topology bond references must be distinct existing atoms without duplicates.')
        if not isinstance(bond['data'], dict):
            raise ValueError('Topology bond data must be an object.')
        graph.add_edge(*atoms, **bond['data'])
    return graph


def _atom_identities(graph):
    """Index atom/site identities and reject missing or ambiguous labels."""
    result = {}
    for node, data in graph.nodes(data=True):
        try:
            if not {'element', 'monomer_type', 'template_label'}.issubset(data):
                raise ValueError('Missing lignin atom chemistry metadata.')
            identity = (data['monomer_id'], data['atom_label'])
            if type(identity[0]) is not int or not isinstance(identity[1], str):
                raise ValueError('Lignin atom identities require an integer monomer ID and string label.')
            if identity in result:
                raise ValueError(f'Ambiguous lignin atom identity: {identity!r}.')
            result[identity] = node
        except KeyError as error:
            raise ValueError('Missing lignin unit/atom identity.') from error
    return result


def _fields(data, names, context):
    """Require an explicit versioned object shape, including empty collections."""
    if not isinstance(data, dict) or set(data) != names:
        raise ValueError(f'{context} requires fields: {", ".join(sorted(names))}.')


def _json_data(data):
    """Copy to finite JSON primitives; normalize immutable tuples to lists."""
    try:
        return json.loads(json.dumps(data, allow_nan=False))
    except (TypeError, ValueError) as error:
        raise ValueError('Lignin plans must contain finite JSON-compatible values.') from error


def _canonical(data):
    """Compare JSON records without depending on dictionary insertion order."""
    return json.dumps(data, sort_keys=True, allow_nan=False)
