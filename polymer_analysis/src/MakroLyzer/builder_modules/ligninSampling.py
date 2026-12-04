"""Discrete count preferences for target-guided lignin proposal sampling.

Counts are preferences, not extra hard constraints. Final chemistry and target
success are always checked on the actual product by LigninTargets.evaluate().
The small convex allocations here need no optimizer dependency.
"""

from collections import Counter
from heapq import heappop, heappush
from math import ceil, exp, floor, fsum, log

from MakroLyzer.builder_modules.ligninConnectionLogic import LINKAGE_OPERATIONS
from MakroLyzer.builder_modules.ligninStatistics import MOTIFS


# Complete reverse operations expose the effective added-unit cost of each
# final named motif. Forward spirodienone reclassifies one precursor ether:
# +1 unit, -1 ether, +1 spirodienone preserves the same total cost (2 - 1).
MOTIF_COSTS = {name: max(len(op.incoming_roles) for op in LINKAGE_OPERATIONS.values()
                        if op.motif == name) for name in MOTIFS}


def _scaled_weights(specs):
    """Scale quadratic weights without overflow for very tight user tolerances."""
    logs = {name: log(spec['priority']) - 2*log(spec['tolerance'])
            for name, spec in specs.items()}
    maximum = max(logs.values(), default=0)
    return {name: exp(value - maximum) for name, value in logs.items()}


def _allocate(names, total, denominator, specs, weights, *, within):
    """Minimize a separable quadratic over integer category counts with fixed sum.

    Convex marginal costs allow one-at-a-time allocation from a heap. When
    within=True, each supplied target's tolerance interval also bounds its count.
    Omitted categories have zero fit cost; ties distribute counts evenly.
    Returns None when the requested intervals cannot admit this integer sum.
    """
    counts, upper = {}, {}
    for name in names:
        spec = specs.get(name)
        low, high = 0, total
        if within and spec:
            low = max(0, ceil((spec['value'] - spec['tolerance'])*denominator - 1e-10))
            high = min(total, floor((spec['value'] + spec['tolerance'])*denominator + 1e-10))
        if low > high:
            return None
        counts[name], upper[name] = low, high
    remaining = total - sum(counts.values())
    if remaining < 0 or sum(upper.values()) < total:
        return None
    heap = []
    def push(name):
        count = counts[name]
        if count < upper[name]:
            center = specs[name]['value'] if name in specs else 0
            # Cost(n+1)-cost(n), computed analytically to avoid cancellation.
            marginal = weights.get(name, 0) * ((2*count+1)/denominator**2 - 2*center/denominator)
            heappush(heap, (marginal, count, name))
    for name in names:
        push(name)
    for _ in range(remaining):
        if not heap:
            return None
        _, _, name = heappop(heap)
        counts[name] += 1
        push(name)
    return counts


def preferred_counts(names, total, specs):
    """Choose origin counts, preferring all supplied tolerances before error."""
    if not specs:
        return None
    weights = _scaled_weights(specs)
    return (_allocate(names, total, total, specs, weights, within=True)
            or _allocate(names, total, total, specs, weights, within=False))


def preferred_motifs(names, added_units, specs):
    """Choose a feasible final motif denominator and preferred occurrence counts.

    Across the current catalogue, U-S = sum(count[motif]*MOTIF_COSTS[motif]).
    For each possible denominator, single- and two-unit category totals are
    fixed. Integer allocation then minimizes the supplied fraction errors.
    This checks count/stoichiometry compatibility, not full chemical feasibility.
    """
    if not specs or added_units == 0:
        return None
    weights = _scaled_weights(specs)
    singles = tuple(name for name in names if MOTIF_COSTS[name] == 1)
    doubles = tuple(name for name in names if MOTIF_COSTS[name] == 2)
    prior = {name: specs[name]['value'] for name in names if name in specs}
    omitted = set(names) - set(prior)
    prior.update(dict.fromkeys(omitted, max(0, 1-sum(prior.values()))/len(omitted) if omitted else 0))
    norm = sum(prior.values()) or 1
    expected_total = added_units / (1 + sum(prior[name] for name in doubles)/norm)
    best = None
    for denominator in range((added_units+1)//2, added_units+1):
        two = added_units - denominator
        one = denominator - two
        for within in (True, False):
            first = _allocate(singles, one, denominator, specs, weights, within=within)
            second = _allocate(doubles, two, denominator, specs, weights, within=within)
            if first is None or second is None:
                continue
            counts = {**first, **second}
            met = all(abs(counts.get(name, 0)/denominator - spec['value']) <= spec['tolerance'] + 1e-12
                      for name, spec in specs.items())
            score = fsum(weights[name]*(counts.get(name, 0)/denominator-spec['value'])**2
                         for name, spec in specs.items())
            rank = (not met, score, abs(denominator - expected_total))
            if best is None or rank < best[0]:
                best = (rank, counts)
            if within:
                break  # A valid interval-constrained optimum exists for this denominator.
    return best[1] if best else None


class SamplingGuide:
    """Prefer remaining origin/motif deficits without changing allowed chemistry."""

    def __init__(self, targets):
        request = targets.to_dict()
        specs = request['targets']
        self.origin_count = len(targets.allowed_monomers)
        self.origins = preferred_counts(targets.allowed_monomers, targets.total_units,
                                        specs.get('composition', {}))
        self.motifs = preferred_motifs(targets.allowed_motifs,
                                       targets.total_units-targets.strand_count,
                                       specs.get('motif_ratios', {}))

    def origin_weights(self, current, incoming):
        """Weight an ordered assignment without favoring the number of combinations.

        Sequential deficits account for two incoming units of the same type.
        A small positive floor keeps soft-count alternatives chemically reachable.
        """
        if self.origins is None:
            return self.origin_count ** -len(incoming)
        used = Counter()
        weight = 1.0
        for kind in incoming:
            gap = self.origins[kind] - current[kind] - used[kind]
            weight *= max(gap, 0.02) / max(sum(self.origins.values())-sum(current.values())-sum(used.values()), 1)
            used[kind] += 1
        return weight

    def motif_weights(self, current):
        """Give underrepresented motifs the sampling mass of their remaining count."""
        if self.motifs is None:
            return dict.fromkeys(MOTIFS, 1.0)
        weights = {name: max(self.motifs.get(name, 0)-current[name], 0.02)
                   for name in MOTIFS}
        # Forward spirodienone may need a temporary beta ether even when that
        # category's FINAL preference is already filled (or is forbidden).
        pending = max(self.motifs.get('spirodienone-beta-1', 0)-current['spirodienone-beta-1'], 0)
        weights['beta-O-4'] += pending
        return weights
