"""Coordinate-independent lignin strand growth and construction bookkeeping.

The chemical graph is authoritative. Paths and heads describe how to continue
construction; they do not turn intrinsic motif rings into structural branches.
search_ensembles() exposes bounded target-guided sampling through ligninSearch.
"""

from copy import deepcopy
from dataclasses import dataclass, replace
from itertools import product
from typing import Optional, Tuple

from MakroLyzer.builder_modules.globalHelpers import molecule_from_graph
from MakroLyzer.builder_modules.lignin.connections import LINKAGE_OPERATIONS, apply_linkage
from MakroLyzer.builder_modules.lignin.helpers import _find_attachment_atom
from MakroLyzer.builder_modules.lignin.monomers import LIGNIN_MONOMERS, load_lignin_monomer


# Ralph et al. Figure 2c,d identifies the free phenol on these specific
# providers. The other O4 atoms can participate in the motif's ether bonds.
_RALPH_PHENOL_ROLES = {
    'biphenyl-ether-5-O-4': 'aryl',
    'dibenzodioxocin-5-5/4-O-beta': 'beta_bridge',
}


def _ralph_phenol_units(motif, participants):
    """Return IDs of providers that must keep their C4–OH for this motif."""
    required = _RALPH_PHENOL_ROLES.get(motif)
    if required is None:
        return set()
    return {unit for role, unit in participants if role.split('_', 1)[1] == required}


def _missing_phenols(graph, required):
    """Return required unit IDs lacking single-bonded C4–O4–H in the product."""
    free = set()
    for oxygen, data in graph.nodes(data=True):
        unit = data['monomer_id']
        if unit not in required or data['template_label'] != 'O_4':
            continue
        neighbors = {graph.nodes[node]['template_label'] for node in graph[oxygen]
                     if graph.nodes[node]['monomer_id'] == unit
                     and graph.edges[oxygen, node]['bond_order'] == 1}
        if neighbors == {'C_4', 'H_O4'} and len(graph[oxygen]) == 2:
            free.add(unit)
    return tuple(sorted(required - free))


@dataclass(frozen=True)
class Addition:
    """One chemically eligible choice: existing target, linker and new unit types."""

    target_id: int
    linker: str
    incoming_types: Tuple[str, ...]


@dataclass(frozen=True)
class GrowthPath:
    """A main or branch continuation, with units assigned to this path only.

    Path zero is the main path, with no parent or attachment. Other paths record
    their parent path and existing attachment unit. Descendants stay distinct for
    head/depth tracking but are included in their primary side branch's size.
    """

    id: int
    parent_id: Optional[int]
    attachment_id: Optional[int]
    depth: int
    monomer_ids: Tuple[int, ...]

    @property
    def head(self):
        """Return this path's designated continuation monomer ID."""
        return self.monomer_ids[-1]


@dataclass(frozen=True)
class MotifInstance:
    """A named motif with explicit provider roles and complete interunit bonds.

    id is its formation step. Atom-pair references are independent of edge linkage
    labels and can include a reused precursor bond. Intramolecular bond orders
    remain in the chemical graph rather than a second editable representation.
    """

    id: int
    name: str
    participants: Tuple[Tuple[str, int], ...]
    interunit_bonds: Tuple[Tuple[int, int], ...]


@dataclass(frozen=True)
class GrowthStep:
    """One successful addition, retaining identities and head updates for replay.

    incoming is an ordered tuple of (monomer ID, H/G/S type). participants includes
    any existing precursor partner. consumed_motif_ids records absorbed precursor
    classifications while retaining their original formation steps in history.
    """

    id: int
    linker: str
    target_id: int
    incoming: Tuple[Tuple[int, str], ...]
    participants: Tuple[Tuple[str, int], ...]
    path_id: int
    start_branch: bool
    previous_head: int
    new_head: int
    consumed_motif_ids: Tuple[int, ...]


@dataclass(frozen=True)
class UnitAvailability:
    """A current unit's sites and eligible additions under the requested filters.

    free_sites lists sites supporting at least one complete permitted addition,
    not every hydrogen-bearing position. Empty additions means unavailable under
    these filters; changing allowed chemistry or the graph requires a new query.
    """

    monomer_id: int
    monomer_type: str
    free_sites: Tuple[str, ...]
    possible_linkers: Tuple[str, ...]
    additions: Tuple[Addition, ...]


class LigninStrand:
    """Grow one connected, coordinate-free strand from an H/G/S seed.

    strand_id scopes monomer/atom identities when several strands are collected.
    monomer_id chooses the seed ID; new unit and atom IDs are allocated internally.
    Use add() to extend a designated head or explicitly start a branch. Graph
    snapshots and immutable records prevent callers from bypassing the chemistry.
    """

    def __init__(self, monomer_type, *, strand_id=0, monomer_id=0, ralph_rules=False):
        _nonnegative_integer(strand_id, 'strand_id')
        _nonnegative_integer(monomer_id, 'monomer_id')
        if type(ralph_rules) is not bool:
            raise ValueError('ralph-rules must be a boolean.')
        graph = load_lignin_monomer(monomer_type, monomer_id, coordinates=False)
        molecule_from_graph(graph)
        self._strand_id = strand_id
        self._ralph_rules = ralph_rules
        self._seed = (monomer_id, monomer_type)
        self._graph = graph
        self._paths = {0: GrowthPath(0, None, None, 0, (monomer_id,))}
        self._unit_paths = {monomer_id: 0}
        self._history = ()
        self._motifs = ()
        self._next_monomer_id = monomer_id + 1
        self._next_atom_id = max(graph) + 1

    @property
    def strand_id(self):
        """Return the strand's identity within an ensemble."""
        return self._strand_id

    @property
    def seed(self):
        """Return the initial (monomer ID, type), retained for plan replay."""
        return self._seed

    @property
    def ralph_rules(self):
        """Return whether this strand enforces the optional phenolic OH rules."""
        return self._ralph_rules

    def _required_phenols(self):
        """Derive protected units from existing motif roles, without cached state."""
        return {unit for motif in self._motifs
                for unit in _ralph_phenol_units(motif.name, motif.participants)}

    def ralph_rule_violations(self):
        """Return unit IDs violating the phenolic rules in the current topology."""
        required = self._required_phenols()
        return _missing_phenols(self._graph, required) if required else ()

    @property
    def graph(self):
        """Return an independent snapshot of current atoms, bonds and metadata."""
        return deepcopy(self._graph)

    @property
    def monomers(self):
        """Return current monomer IDs mapped to their H/G/S origin types."""
        return dict(sorted({
            data['monomer_id']: data['monomer_type']
            for _, data in self._graph.nodes(data=True)
        }.items()))

    @property
    def main_head(self):
        """Return the main continuation monomer ID, including when blocked."""
        return self._paths[0].head

    @property
    def branch_heads(self):
        """Return branch-head monomer IDs in branch-creation order."""
        return tuple(path.head for path in self._paths.values() if path.id != 0)

    @property
    def paths(self):
        """Return immutable main/branch paths in creation order."""
        return tuple(self._paths.values())

    @property
    def history(self):
        """Return immutable, ordered successful construction steps."""
        return self._history

    @property
    def motifs(self):
        """Return current motif instances, excluding absorbed precursors."""
        return self._motifs

    @property
    def whole_branches(self):
        """Return primary side-branch IDs mapped to all their descendant units.

        Each side-branch monomer occurs once. A branch of three units with a
        two-unit subbranch therefore contains five units, not two observations.
        The main-path attachment unit is excluded.
        """
        result = {path.id: [] for path in self._paths.values() if path.parent_id == 0}
        for path in self._paths.values():
            if path.id == 0:
                continue
            root = path
            while root.parent_id != 0:
                root = self._paths[root.parent_id]
            result[root.id].extend(path.monomer_ids)
        return {identity: tuple(units) for identity, units in result.items()}

    def copy(self):
        """Return an isolated strand candidate, including all construction state."""
        return deepcopy(self)

    def describe(self):
        """Measure current formula/mass, composition, motifs and branching.

        Returns JSON-compatible data through the shared characterization module;
        the same definitions are used for ensemble target evaluation.
        """
        from MakroLyzer.builder_modules.lignin.statistics import describe_strand
        return describe_strand(self)

    def to_dict(self):
        """Return a versioned JSON-compatible plan with topology and history."""
        from MakroLyzer.builder_modules.lignin.plan import strand_to_dict
        return strand_to_dict(self)

    @classmethod
    def from_dict(cls, data):
        """Validate and restore a native plan without calculating coordinates."""
        from MakroLyzer.builder_modules.lignin.plan import strand_from_dict
        return strand_from_dict(data)

    def save(self, path, *, overwrite=False):
        """Save the native JSON plan; existing files are protected by default."""
        from MakroLyzer.builder_modules.lignin.plan import save_plan
        return save_plan(self, path, overwrite=overwrite)

    @classmethod
    def load(cls, path):
        """Read a native JSON plan and restore its validated growth state."""
        from MakroLyzer.builder_modules.lignin.plan import load_plan
        return load_plan(path)

    def add(self, linker, incoming_types, *, target_id=None, start_branch=False):
        """Apply one addition and return its immutable GrowthStep.

        incoming_types is one H/G/S string, or the ordered types for a composite
        operation. target_id defaults to the main head. With start_branch=False,
        the selected unit must be a designated head and only that head advances.
        With start_branch=True, preserve every previous head and create a branch
        at the selected unit. Any failure leaves the entire state unchanged.
        """
        if not isinstance(start_branch, bool):
            raise ValueError('start_branch must be a boolean.')
        target_id = self.main_head if target_id is None else target_id
        parent = self._target_path(target_id)
        if not start_branch and parent.head != target_id:
            raise ValueError('An internal monomer requires start_branch=True; select a head to extend it.')
        operation, kinds = _addition_input(linker, incoming_types)
        candidate, incoming_ids, next_atom, participants = self._trial(linker, kinds, target_id)

        # All potentially failing chemistry and metadata preparation happens
        # before committing the graph, counters, paths, motifs or history.
        paths = dict(self._paths)
        if start_branch:
            path_id = len(paths)
            path = GrowthPath(path_id, parent.id, target_id, parent.depth + 1, incoming_ids)
        else:
            path_id = parent.id
            path = replace(parent, monomer_ids=parent.monomer_ids + incoming_ids)
        paths[path_id] = path
        unit_paths = dict(self._unit_paths)
        unit_paths.update((identity, path_id) for identity in incoming_ids)
        bonds = set(_interunit_bonds(candidate)) - set(_interunit_bonds(self._graph))
        absorbed = ()
        if linker == 'spirodienone-beta-1':
            # Completion reuses an existing beta ether. Include its partner
            # explicitly and classify the completed trimer once, not as the
            # trimer plus the very same precursor ether a second time.
            beta = _find_attachment_atom(candidate, 'C_b', target_id)
            oxygen = next(node for node in candidate[beta]
                           if candidate.nodes[node]['template_label'] == 'O_4'
                           and candidate.nodes[node]['monomer_id'] != target_id)
            partner = candidate.nodes[oxygen]['monomer_id']
            participants += (('existing_phenol_partner', partner),)
            precursor_bond = tuple(sorted((beta, oxygen)))
            bonds.add(precursor_bond)
            absorbed = tuple(motif.id for motif in self._motifs
                             if motif.name == 'beta-O-4' and precursor_bond in motif.interunit_bonds)
        motifs = tuple(motif for motif in self._motifs if motif.id not in absorbed)
        # Supported additions preserve other motifs' characteristic connections.
        # Reject an unexpected loss rather than retain stale scientific counts.
        for motif in motifs:
            if any(not candidate.has_edge(*bond) or candidate.edges[bond]['bond_order'] != 1
                   for bond in motif.interunit_bonds):
                raise ValueError('Addition would invalidate an existing motif connection.')
        step_id = len(self._history)
        motif = MotifInstance(step_id, operation.motif, participants, tuple(sorted(bonds)))
        step = GrowthStep(
            step_id, linker, target_id, tuple(zip(incoming_ids, kinds)), participants,
            path_id, start_branch, parent.head, path.head, absorbed,
        )

        self._graph = candidate
        self._paths = paths
        self._unit_paths = unit_paths
        self._motifs = motifs + (motif,)
        self._history += (step,)
        self._next_monomer_id += len(incoming_ids)
        self._next_atom_id = next_atom
        return step

    def eligible_additions(self, monomer_id=None, *, monomer_types=LIGNIN_MONOMERS,
                           linkers=None, max_new_units=None):
        """Return chemically valid additions at one unit, or all existing units.

        Enumerate permitted incoming types in deterministic order and trial the
        production topology operations on private copies. This includes actual
        precursor and tail-preservation rules rather than label-only guesses.
        max_new_units optionally limits composite additions to the remaining
        budget. Queries never allocate IDs or change this strand.
        """
        kinds = _selection(monomer_types, LIGNIN_MONOMERS, 'monomer')
        names = _selection(tuple(LINKAGE_OPERATIONS) if linkers is None else linkers,
                           LINKAGE_OPERATIONS, 'linker')
        if max_new_units is not None:
            _nonnegative_integer(max_new_units, 'max_new_units')
        targets = tuple(self.monomers) if monomer_id is None else (monomer_id,)
        for identity in targets:
            self._target_path(identity)
        result = []
        for identity in targets:
            for name in names:
                count = len(LINKAGE_OPERATIONS[name].incoming_roles)
                if max_new_units is not None and count > max_new_units:
                    continue
                for incoming in product(kinds, repeat=count):
                    try:
                        self._trial(name, incoming, identity)
                    except ValueError:
                        # A consumed site or an incompatible provider is an
                        # expected negative result; programming errors propagate.
                        continue
                    result.append(Addition(identity, name, incoming))
        return tuple(result)

    def availability(self, monomer_id, **filters):
        """Return sites and possible linkers from current, validated additions."""
        additions = self.eligible_additions(monomer_id, **filters)
        names = tuple(dict.fromkeys(addition.linker for addition in additions))
        sites = tuple(sorted({site for name in names for site in LINKAGE_OPERATIONS[name].chain_sites}))
        return UnitAvailability(monomer_id, self.monomers[monomer_id], sites, names, additions)

    def head_availability(self, **filters):
        """Return fresh availability for every head, retaining blocked head IDs.

        Filters describe allowed chemistry or the remaining unit budget. An empty
        additions tuple marks a tip unavailable under that query, not deleted.
        """
        return {identity: self.availability(identity, **filters)
                for identity in (self.main_head, *self.branch_heads)}

    @property
    def blocked_heads(self):
        """Return tips with no supported H/G/S addition, preserving their IDs."""
        return tuple(identity for identity, view in self.head_availability().items() if not view.additions)

    def _target_path(self, monomer_id):
        """Resolve an existing unit's assigned path, rejecting invalid selections."""
        _nonnegative_integer(monomer_id, 'monomer_id')
        if monomer_id not in self._unit_paths:
            raise ValueError(f'Unknown monomer ID: {monomer_id}.')
        return self._paths[self._unit_paths[monomer_id]]

    def _trial(self, linker, kinds, target_id):
        """Build and check a private product, returning its IDs and providers."""
        operation = LINKAGE_OPERATIONS[linker]
        incoming = []
        next_atom = self._next_atom_id
        incoming_ids = tuple(range(self._next_monomer_id, self._next_monomer_id + len(kinds)))
        for identity, kind in zip(incoming_ids, kinds):
            graph = load_lignin_monomer(kind, identity, next_atom, coordinates=False)
            incoming.append(graph)
            next_atom = max(graph) + 1
        candidate = apply_linkage(self._graph, linker, incoming,
                                  chain_monomer_id=target_id, place=False)
        participants = (
            (f'chain_{operation.chain_role}', target_id),
            *((f'incoming_{role}', identity)
              for role, identity in zip(operation.incoming_roles, incoming_ids)),
        )
        if self._ralph_rules:
            # Check both newly protected units and those from earlier motifs.
            # This catches etherification in either order before committing.
            required = self._required_phenols() | _ralph_phenol_units(operation.motif, participants)
            invalid = _missing_phenols(candidate, required) if required else ()
            if invalid:
                raise ValueError(f'ralph-rules requires free C4–OH on units {invalid}.')
        # Reserve template IDs even when tail atoms were removed. New hydroxyl
        # atoms can extend allocation beyond all incoming templates.
        next_atom = max(next_atom, max(candidate) + 1)
        return candidate, incoming_ids, next_atom, participants


def search_ensembles(targets, **settings):
    """Generate ranked ensembles through the growth model's search implementation.

    targets is a LigninTargets or versioned request dictionary. Keyword settings
    control seed, candidate/proposal/restart/backtrack limits, retained count,
    trial batches, exploration and branch-depth preference. See ligninSearch's
    search_ensembles() for defaults and units; returns its SearchResult.
    """
    from MakroLyzer.builder_modules.lignin.search import search_ensembles as search
    return search(targets, **settings)


def _addition_input(linker, incoming_types):
    """Validate one requested directional operation and its ordered unit types."""
    if not isinstance(linker, str) or linker not in LINKAGE_OPERATIONS:
        raise ValueError(f'Unsupported linker: {linker!r}.')
    kinds = (incoming_types,) if isinstance(incoming_types, str) else incoming_types
    operation = LINKAGE_OPERATIONS[linker]
    if not isinstance(kinds, (tuple, list)) or len(kinds) != len(operation.incoming_roles):
        raise ValueError(f'{linker!r} requires {len(operation.incoming_roles)} incoming monomer type(s).')
    for kind in kinds:
        if not isinstance(kind, str) or kind not in LIGNIN_MONOMERS:
            raise ValueError(f'Unsupported monomer: {kind!r}.')
    return operation, tuple(kinds)


def _selection(values, supported, label):
    """Normalize an ordered, optionally empty query filter and reject bad names."""
    values = (values,) if isinstance(values, str) else values
    if not isinstance(values, (tuple, list)):
        raise ValueError(f'Allowed {label} names must be a list or tuple.')
    for value in values:
        if not isinstance(value, str) or value not in supported:
            raise ValueError(f'Unsupported {label}: {value!r}.')
    return tuple(dict.fromkeys(values))


def _nonnegative_integer(value, label):
    """Validate an identity or budget, excluding booleans and fractional counts."""
    if isinstance(value, bool) or not isinstance(value, int) or value < 0:
        raise ValueError(f'{label} must be a nonnegative integer.')


def _interunit_bonds(graph):
    """Return stable ordered atom pairs for physical bonds between unit IDs."""
    return tuple(sorted(tuple(sorted((left, right))) for left, right in graph.edges
                        if graph.nodes[left]['monomer_id'] != graph.nodes[right]['monomer_id']))
