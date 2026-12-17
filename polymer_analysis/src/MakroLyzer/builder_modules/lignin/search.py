"""Bounded, reproducible search over coordinate-free lignin ensembles.

Search proposes additions through LigninStrand.add(), so chemical eligibility
and rollback use the production connectors. Partial ensembles guide exploration;
only complete, hard-valid ensembles enter the ranked pool. No geometry runs.
"""

from collections import Counter
from copy import deepcopy
from dataclasses import dataclass, field
from itertools import product
from inspect import signature
from math import fsum, isfinite
from numbers import Real
from random import Random
from typing import Tuple

import networkx as nx

from MakroLyzer.builder_modules.lignin.progress import report as report_progress
from MakroLyzer.builder_modules.lignin.connections import LINKAGE_OPERATIONS
from MakroLyzer.builder_modules.lignin.growth import LigninStrand
from MakroLyzer.builder_modules.lignin.targets import LigninTargets
from MakroLyzer.builder_modules.lignin.sampling import SamplingGuide
from MakroLyzer.builder_modules.lignin.monomers import LIGNIN_MONOMERS


ETHER = 'beta-O-4'
SPIRO = 'spirodienone-beta-1'


class EnsembleCandidate:
    """One retained ensemble and its final fit report, isolated from other trials.

    strands returns independent LigninStrands, ready for inspection, native-plan
    saving or later 3D replay. report returns an independent measurement/fit
    snapshot. Editing a returned strand cannot invalidate the stored candidate.
    id records the completion number in this search, not its final rank.
    """

    def __init__(self, identity, strands, report):
        self.id = identity
        self._strands = tuple(strand.copy() for strand in strands)
        self._report = deepcopy(report)

    @property
    def strands(self):
        """Return independent copies of all retained strand plans."""
        return tuple(strand.copy() for strand in self._strands)

    @property
    def report(self):
        """Return the final requested/actual measurements and tolerance checks."""
        return deepcopy(self._report)


@dataclass(frozen=True)
class SearchResult:
    """Ranked candidates plus actual effort and reproducibility information.

    status is targets_met, targets_not_met, or search_exhausted when no complete
    hard-valid candidate was found. Exhaustion is not proof of infeasibility.
    diagnostics records termination separately from fit success. settings and
    request preserve normalized inputs; the automatic builder CLI is separate.
    """

    status: str
    candidates: Tuple[EnsembleCandidate, ...]
    diagnostics: dict
    settings: dict
    request: dict

    @property
    def best(self):
        """Return the highest-ranked candidate, or None after unsuccessful search."""
        return self.candidates[0] if self.candidates else None


@dataclass(frozen=True)
class _Proposal:
    """A budget-sized directional addition whose chemistry is still to be tried."""

    strand_index: int
    target_id: int
    linker: str
    incoming: tuple
    start_branch: bool


@dataclass
class _Frame:
    """A private growth checkpoint with untried proposals and viable alternatives."""

    strands: tuple
    remaining: int
    options: list
    children: list = field(default_factory=list)


def _integer(value, name, minimum):
    """Validate an integer setting against its lower bound, excluding booleans."""
    if isinstance(value, bool) or not isinstance(value, int) or value < minimum:
        raise ValueError(f'{name} must be an integer >= {minimum}.')


def _fraction(value, name):
    """Validate a finite probability or depth multiplier in the closed unit interval."""
    if (isinstance(value, bool) or not isinstance(value, Real)
            or not 0 <= value <= 1 or not isfinite(value)):
        raise ValueError(f'{name} must be finite and between 0 and 1.')


def _rank(report):
    """All tolerances met first, then weighted error; undefined error ranks last."""
    score = report['score']
    return (not report['targets_met'], score is None,
            score if score is not None else float('inf'))


def search_ensembles(targets, *, seed=0, candidate_limit=20, keep=5,
                     proposal_limit=5000, restart_limit=20, backtrack_limit=50,
                     trials_per_step=6, exploration=0.2, branch_depth_factor=0.5):
    """Generate and retain ranked theoretical ensembles under explicit budgets.

    targets is a LigninTargets or versioned lignin-targets dictionary. seed is a
    nonnegative integer. candidate_limit bounds completed growth attempts
    considered for retention (including duplicates); keep bounds distinct results. proposal_limit
    bounds all chemical addition trials, including rejected/unselected trials.
    restart_limit bounds failed growth attempts retried after the first start;
    backtrack_limit bounds checkpoint returns per attempt. trials_per_step is the
    desired number of valid alternatives sampled before choosing a continuation.
    Each batch tries at most eight times that many chemical trials, still within
    the global proposal limit. Invalid chemistry cannot consume all batch slots.

    exploration is the probability of choosing a random viable continuation
    instead of the best sampled guidance. Branch starts are sampled with weight
    branch_depth_factor**attachment_path_depth; extensions have weight one.
    Factor zero skips starts below the main path, and one removes depth bias.
    All options are ordered deterministically before seeded random selection.

    Each completion starts a fresh attempt, allowing different strand sizes and
    monomer origins. Partial mass guidance extrapolates by remaining unit count;
    final ranking always uses the unmodified shared target evaluation. Returns
    SearchResult, with no global-optimality or exhaustive-coverage claim.
    """
    settings = dict(seed=seed, candidate_limit=candidate_limit, keep=keep,
                    proposal_limit=proposal_limit, restart_limit=restart_limit,
                    backtrack_limit=backtrack_limit, trials_per_step=trials_per_step,
                    exploration=exploration, branch_depth_factor=branch_depth_factor)
    settings = normalize_search_settings(settings)
    # Normalize and isolate the caller's request, including mutable dictionaries.
    if isinstance(targets, LigninTargets):
        targets = targets.to_dict()
    targets = LigninTargets.from_dict(targets)
    return _Search(targets, settings).run()


def normalize_search_settings(options):
    """Validate settings without running search; fill defaults from its API."""
    if not isinstance(options, dict):
        raise ValueError('Search settings must be an object.')
    try:
        arguments = signature(search_ensembles).bind(None, **options)
    except TypeError as error:
        raise ValueError(f'Invalid search settings: {error}') from error
    arguments.apply_defaults()
    settings = dict(arguments.arguments)
    del settings['targets']
    for name in ('seed', 'proposal_limit', 'restart_limit', 'backtrack_limit'):
        _integer(settings[name], name, 0)
    for name in ('candidate_limit', 'keep', 'trials_per_step'):
        _integer(settings[name], name, 1)
    for name in ('exploration', 'branch_depth_factor'):
        _fraction(settings[name], name)
        settings[name] = float(settings[name])
    return settings


class _Search:
    """Own one RNG, bounded search stack, candidate pool and effort counters."""

    def __init__(self, targets, settings):
        self.targets = targets
        self.request = targets.to_dict()
        self.settings = settings
        self.rng = Random(settings['seed'])
        self.guide = SamplingGuide(targets)
        self.kinds = tuple(kind for kind in LIGNIN_MONOMERS if kind in targets.allowed_monomers)
        self.pool = []
        self.seen = {}
        self.stats = dict(starts=0, restarts=0, proposals=0, accepted_additions=0,
                          chemistry_rejections=0, precursor_rejections=0, backtracks=0,
                          completed=0, duplicates=0, distinct=0,
                          largest_partial_units=0, refinements=0, improvements=0)

    def _report_progress(self):
        """Publish actual search effort; budget counts are not a time percentage."""
        best = self.pool[0]._report['status'] if self.pool else 'no complete candidate yet'
        report_progress(
            f"Search: {self.stats['proposals']}/{self.settings['proposal_limit']} proposals, "
            f"{self.stats['completed']}/{self.settings['candidate_limit']} complete candidates; "
            f'best fit: {best}', force=False)

    def run(self):
        """Complete independent attempts until a recorded stopping limit fires."""
        report_progress('Searching theoretical ensembles (remaining time unknown)')
        reason = 'candidate_limit'
        while self.stats['completed'] < self.settings['candidate_limit']:
            # Seed-only ensembles require no addition trials, even with budget 0.
            if (self.targets.total_units > self.targets.strand_count
                    and self.stats['proposals'] >= self.settings['proposal_limit']):
                reason = 'proposal_limit'
                break
            self.stats['starts'] += 1
            parent = None
            # Alternate fresh exploration with suffix regrowth of an unmet
            # retained candidate. This repairs fit, rather than backtracking
            # only when chemical growth becomes impossible.
            if (self.pool and not self.pool[0]._report['targets_met'] and self.stats['completed'] % 2
                    and any(strand.history for strand in self.pool[0]._strands)):
                parent = self.pool[0]
            initial = self._refinement(parent) if parent is not None else self._seeds()
            strands = self._walk(initial) if initial is not None else None
            if strands is None:
                if self.stats['proposals'] >= self.settings['proposal_limit']:
                    reason = 'proposal_limit'
                    break
                if self.stats['restarts'] >= self.settings['restart_limit']:
                    reason = 'restart_limit'
                    break
                self.stats['restarts'] += 1
                continue
            self.stats['completed'] += 1
            report = self.targets.evaluate(strands)
            if parent is not None and _rank(report) < _rank(parent._report):
                self.stats['improvements'] += 1
            if not report['hard_constraints_met']:
                raise RuntimeError('Search completed an ensemble violating its hard constraints.')
            graphs = tuple(_identity_graph(strand) for strand in strands)
            fingerprint = tuple(sorted(nx.weisfeiler_lehman_graph_hash(
                graph, node_attr='label', edge_attr='label') for graph in graphs))
            bucket = self.seen.setdefault(fingerprint, [])
            if any(_same_ensemble(graphs, previous) for previous in bucket):
                self.stats['duplicates'] += 1
                continue
            bucket.append(graphs)
            self.stats['distinct'] += 1
            self.pool.append(EnsembleCandidate(self.stats['completed'], strands, report))
            self.pool.sort(key=lambda candidate: _rank(candidate._report))
            self._report_progress()
            del self.pool[self.settings['keep']:]
        status = self.pool[0]._report['status'] if self.pool else 'search_exhausted'
        report_progress(f"Search finished: {status}; {self.stats['proposals']} proposals, "
                        f"{self.stats['completed']} complete candidates; stopped at {reason}")
        return SearchResult(status, tuple(self.pool), dict(self.stats, stop_reason=reason),
                            dict(self.settings), deepcopy(self.request))

    def _seeds(self):
        """Sample origins with soft composition guidance, preserving exploration."""
        result, counts = [], Counter()
        for identity in range(self.targets.strand_count):
            weights = [self.guide.origin_weights(counts, (kind,)) for kind in self.kinds]
            kind = self.rng.choices(self.kinds, weights=weights if any(weights) else None)[0]
            counts[kind] += 1
            result.append(LigninStrand(kind, strand_id=identity, ralph_rules=self.targets.ralph_rules))
        self.stats['largest_partial_units'] = max(self.stats['largest_partial_units'], len(result))
        return tuple(result)

    def _refinement(self, parent):
        """Replay a prefix of one retained strand and resample its suffix.

        Replaying public additions preserves heads, nested paths and precursor
        bookkeeping. Every replayed addition is charged to the same global
        chemistry budget. Other strands remain isolated and unchanged.
        """
        strands = list(parent.strands)
        choices = [index for index, strand in enumerate(strands) if strand.history]
        if not choices:
            return self._seeds()
        self.stats['refinements'] += 1
        index = self.rng.choice(choices)
        old = strands[index]
        cut = self.rng.randrange(len(old.history))
        prefix = LigninStrand(old.seed[1], strand_id=old.strand_id, monomer_id=old.seed[0],
                              ralph_rules=old.ralph_rules)
        for step in old.history[:cut]:
            if self.stats['proposals'] >= self.settings['proposal_limit']:
                return None
            self.stats['proposals'] += 1
            self._report_progress()
            prefix.add(step.linker, tuple(kind for _, kind in step.incoming),
                       target_id=step.target_id, start_branch=step.start_branch)
            self.stats['accepted_additions'] += 1
        strands[index] = prefix
        return tuple(strands)

    def _frame(self, strands, remaining):
        """Enumerate syntactic choices; chemical trials stay inside the budget."""
        options = []
        if remaining:
            origins = Counter(kind for strand in strands for kind in strand.monomers.values())
            motifs = Counter(motif.name for strand in strands for motif in strand.motifs)
            motif_weights = self.guide.motif_weights(motifs)
            assignment_weights = {kinds: self.guide.origin_weights(origins, kinds)
                                  for size in (1, 2) for kinds in product(self.kinds, repeat=size)}
            for index, strand in enumerate(strands):
                for path in strand.paths:
                    for unit in path.monomer_ids:
                        modes = (False, True) if unit == path.head else (True,)
                        for start in modes:
                            weight = self.settings['branch_depth_factor'] ** path.depth if start else 1
                            if not weight:
                                continue
                            for name, operation in LINKAGE_OPERATIONS.items():
                                size = len(operation.incoming_roles)
                                if size > remaining:
                                    continue
                                allowed = operation.motif in self.targets.allowed_motifs
                                # A forbidden beta ether is permitted only as a
                                # temporary precursor, reserving a completion unit.
                                precursor = (operation.motif == ETHER and SPIRO in
                                             self.targets.allowed_motifs and remaining >= 2)
                                if not allowed and not precursor:
                                    continue
                                for kinds in product(self.kinds, repeat=size):
                                    options.append((_Proposal(index, unit, name, kinds, start),
                                                    weight * assignment_weights[kinds]))
            # Normalize each canonical category separately. Neither reverse
            # aliases nor the 3^2 assignments of a composite get extra sampling
            # probability merely because they have more representations.
            totals = Counter()
            for proposal, weight in options:
                totals[LINKAGE_OPERATIONS[proposal.linker].motif] += weight
            options = [(proposal, weight / totals[LINKAGE_OPERATIONS[proposal.linker].motif]
                        * motif_weights[LINKAGE_OPERATIONS[proposal.linker].motif])
                       for proposal, weight in options]
        return _Frame(strands, remaining, options)

    def _walk(self, seeds):
        """Try sampled continuations with bounded return to earlier checkpoints."""
        current_units = sum(len(strand.monomers) for strand in seeds)
        stack = [self._frame(seeds, self.targets.total_units - current_units)]
        backtracks = 0
        fallback = None
        while stack:
            frame = stack[-1]
            if not frame.remaining:
                return fallback[1] if fallback is not None else frame.strands
            if not frame.children:
                self._sample_children(frame)
            # Remember validated completions even when guidance explores a
            # smaller addition instead. A two-unit composite must compete with
            # two one-unit additions on fit, rather than win by finishing early.
            for quality, strands, remaining in frame.children:
                if not remaining and (fallback is None or quality < fallback[0]):
                    fallback = (quality, strands)
            if frame.children:
                if self.rng.random() < self.settings['exploration']:
                    index = self.rng.randrange(len(frame.children))
                else:
                    best = min(child[0] for child in frame.children)
                    index = self.rng.choice([i for i, child in enumerate(frame.children)
                                             if child[0] == best])
                _, strands, remaining = frame.children.pop(index)
                stack.append(self._frame(strands, remaining))
                # Older checkpoints require more returns than the remaining
                # backtrack allowance permits. Dropping them bounds retained
                # graph/choice memory without removing a reachable retry.
                window = self.settings['backtrack_limit'] - backtracks + 1
                if len(stack) > window:
                    del stack[:-window]
                continue
            if self.stats['proposals'] >= self.settings['proposal_limit']:
                return fallback[1] if fallback is not None else None
            if frame.options:
                continue  # This trial batch was chemically blocked; try the rest.
            if len(stack) == 1 or backtracks >= self.settings['backtrack_limit']:
                return fallback[1] if fallback is not None else None
            stack.pop()
            backtracks += 1
            self.stats['backtracks'] += 1
        return fallback[1] if fallback is not None else None

    def _sample_children(self, frame):
        """Seek valid alternatives under a local and global chemical trial cap."""
        target_count = self.settings['trials_per_step']
        for _ in range(8 * target_count):
            if len(frame.children) >= target_count:
                break
            if not frame.options or self.stats['proposals'] >= self.settings['proposal_limit']:
                break
            index = self.rng.choices(range(len(frame.options)),
                                    weights=[weight for _, weight in frame.options])[0]
            proposal, _ = frame.options.pop(index)
            self.stats['proposals'] += 1
            self._report_progress()
            strand = frame.strands[proposal.strand_index].copy()
            try:
                strand.add(proposal.linker, proposal.incoming,
                           target_id=proposal.target_id, start_branch=proposal.start_branch)
            except ValueError:
                self.stats['chemistry_rejections'] += 1
                continue
            strands = list(frame.strands)
            strands[proposal.strand_index] = strand
            strands = tuple(strands)
            remaining = frame.remaining - len(proposal.incoming)
            # Existing motifs only disappear through recorded precursor uptake.
            # Every forbidden ether therefore needs at least one future unit;
            # final products must contain no forbidden classification at all.
            pending = sum(motif.name not in self.targets.allowed_motifs
                          for item in strands for motif in item.motifs)
            if pending > remaining:
                self.stats['precursor_rejections'] += 1
                continue
            self.stats['accepted_additions'] += 1
            self.stats['largest_partial_units'] = max(self.stats['largest_partial_units'],
                                                      self.targets.total_units - remaining)
            frame.children.append((self._guidance(strands, remaining), strands, remaining))

    def _guidance(self, strands, remaining):
        """Use shared observables, with projected masses for unfinished ensembles.

        Multiplying current masses by final/current unit count avoids rewarding
        a small partial ensemble merely for being closer to a small mass target.
        This projection is a sampling heuristic, not a reported final descriptor.
        Undefined branch/motif observations get a finite missing-value penalty
        while growth can still supply them. Complete candidates use final rank.
        """
        report = self.targets.evaluate(strands)
        if not remaining:
            return _rank(report)
        factor = self.targets.total_units / report['actual']['total_units']
        terms = []
        for check in report['targets']:
            value = check['actual']
            if check['name'] in ('Mn', 'Mw'):
                value *= factor
                width = check['value'] * check['tolerance']
            else:
                width = check['tolerance']
            value = 0 if value is None else value
            error = (value - check['value']) / width
            terms.append(check['priority'] * error * error)
        return (False, False, _finite_sum(terms))


def _finite_sum(terms):
    """Keep extreme user priorities from overflowing heuristic arithmetic."""
    try:
        return fsum(terms)
    except OverflowError:
        return float('inf')


def _identity_graph(strand):
    """Encode chemistry, motif ownership and path designation without raw IDs.

    Auxiliary unit/path/motif nodes let ordinary labeled graph isomorphism
    compare atom-level chemistry together with main/branch ancestry and heads.
    Creation order, allocation IDs and construction history are not labels.
    """
    source = strand.graph
    graph = nx.Graph()
    for unit, kind in strand.monomers.items():
        graph.add_node(('unit', unit), label=repr(('unit', kind)))
    for atom, data in source.nodes(data=True):
        graph.add_node(('atom', atom), label=repr(('atom', data['element'],
                       data['template_label'], data.get('formal_charge', 0))))
        graph.add_edge(('atom', atom), ('unit', data['monomer_id']), label='atom_owner')
    for left, right, data in source.edges(data=True):
        graph.add_edge(('atom', left), ('atom', right),
                       label=repr(('bond', float(data['bond_order']))))
    for path in strand.paths:
        node = ('path', path.id)
        graph.add_node(node, label=repr(('path', path.depth, path.parent_id is None)))
        for unit in path.monomer_ids:
            graph.add_edge(node, ('unit', unit),
                           label=repr(('member', unit == path.head, unit == path.monomer_ids[0])))
        if path.parent_id is not None:
            graph.add_edge(node, ('path', path.parent_id), label='parent')
            graph.add_edge(node, ('unit', path.attachment_id), label='attachment')
    for index, motif in enumerate(strand.motifs):
        node = ('motif', index)
        graph.add_node(node, label=repr(('motif', motif.name)))
        for number, (a, b) in enumerate(motif.interunit_bonds):
            bond = ('motif_bond', index, number)
            graph.add_node(bond, label='motif_bond')
            graph.add_edge(node, bond, label='owns')
            graph.add_edge(bond, ('atom', a), label='endpoint')
            graph.add_edge(bond, ('atom', b), label='endpoint')
    return graph


def _same_ensemble(left, right):
    """Match molecules up to permutation, verifying hashes with exact isomorphism."""
    remaining = list(right)
    for graph in left:
        for index, candidate in enumerate(remaining):
            if nx.is_isomorphic(graph, candidate,
                                node_match=lambda a, b: a['label'] == b['label'],
                                edge_match=lambda a, b: a['label'] == b['label']):
                remaining.pop(index)
                break
        else:
            return False
    return not remaining
