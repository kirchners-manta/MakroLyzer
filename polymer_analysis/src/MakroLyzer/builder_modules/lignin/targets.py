"""Validate ensemble targets and evaluate existing theoretical ensembles.

This is the fitting interface used by bounded search, not a generator. JSON
mode lignin-targets/version 1 is separate from replayable lignin-plan files.
Fractions, branching density, branch size and dispersity have absolute tolerances;
Mn/Mw use relative tolerances. Priorities weight squared normalized deviations.
"""

from copy import deepcopy
import json
from math import ceil, floor, fsum, isclose, isfinite
from numbers import Real
from pathlib import Path

from MakroLyzer.builder_modules.lignin.connections import LINKAGE_OPERATIONS
from MakroLyzer.builder_modules.lignin.statistics import DESCRIPTOR_UNITS, MOTIFS, describe_ensemble
from MakroLyzer.builder_modules.lignin.monomers import LIGNIN_MONOMERS, load_lignin_monomer
from MakroLyzer.dictionaries import dictMass


SCALARS = ('branching_density', 'mean_branch_size', 'Mn', 'Mw', 'dispersity')


def _mapping(value, name, allowed):
    """Reject wrong containers and misspelled fields at the input boundary."""
    if not isinstance(value, dict) or set(value) - set(allowed):
        raise ValueError(f'{name} must be an object with fields {tuple(allowed)}.')
    return value


def _number(value, name, *, minimum=0, strict=False):
    """Require a finite real number, excluding booleans and numeric strings."""
    if (isinstance(value, bool) or not isinstance(value, Real) or not isfinite(value)
            or (value <= minimum if strict else value < minimum)):
        raise ValueError(f'{name} must be finite and {">" if strict else ">="} {minimum}.')
    return float(value)


def _motif(name):
    """Group directional aliases by their catalogued final chemical motif."""
    if not isinstance(name, str) or name not in LINKAGE_OPERATIONS:
        raise ValueError(f'Unknown motif: {name!r}.')
    return LINKAGE_OPERATIONS[name].motif


def _allowed(values, name, canonicalize):
    """Validate a hard allow-list, detecting duplicate directional aliases."""
    if not isinstance(values, (tuple, list)) or (not values and name == 'allowed_monomers'):
        raise ValueError(f'{name} must be a list (monomer types cannot be empty).')
    result = tuple(canonicalize(value) for value in values)
    if len(set(result)) != len(result):
        raise ValueError(f'{name} contains duplicate categories.')
    return result


def _monomer(value):
    if not isinstance(value, str) or value not in LIGNIN_MONOMERS:
        raise ValueError(f'Unknown monomer type: {value!r}.')
    return value


def _spec(value, name):
    """Normalize one explicitly supplied value/tolerance/optional priority."""
    _mapping(value, name, ('value', 'tolerance', 'priority'))
    if not {'value', 'tolerance'} <= value.keys():
        raise ValueError(f'{name} needs value and tolerance.')
    target = _number(value['value'], name, strict=name in ('Mn', 'Mw', 'mean_branch_size'))
    tolerance = _number(value['tolerance'], f'{name} tolerance', strict=True)
    priority = _number(value.get('priority', 1), f'{name} priority', strict=True)
    if name in ('composition', 'motif_ratios') and (target > 1 or tolerance > 1):
        raise ValueError('Fractions and their absolute tolerances must be <= 1.')
    if name in ('Mn', 'Mw') and tolerance >= 1:
        raise ValueError('Mass relative tolerances must be between 0 and 1.')
    if name in ('Mn', 'Mw') and target * tolerance == 0:
        raise ValueError('Mass tolerance is too small to represent in g/mol.')
    if name in ('mean_branch_size', 'dispersity') and target < 1:
        raise ValueError(f'{name} must be >= 1.')
    return {'value': target, 'tolerance': tolerance, 'priority': priority}


def _interval(spec, name):
    """Return the allowed interval, converting relative mass error to g/mol."""
    width = spec['tolerance'] * (spec['value'] if name in ('Mn', 'Mw') else 1)
    return spec['value'] - width, spec['value'] + width


class LigninTargets:
    """Exact counts, hard allowed chemistry and optional soft ensemble targets.

    Use from_dict()/load() for versioned JSON input, or keyword construction.
    Counts are positive integers and total_units >= strand_count. Target groups
    composition/motif_ratios map categories to value/tolerance/priority objects;
    scalar targets use the same object. Missing targets are unconstrained.
    Evaluation measures supplied LigninStrands; it does not grow or modify them.
    """

    def __init__(self, total_units, strand_count, *, allowed_monomers=LIGNIN_MONOMERS,
                 allowed_motifs=MOTIFS, targets=None, ralph_rules=False):
        for name, count in (('total_units', total_units), ('strand_count', strand_count)):
            if isinstance(count, bool) or not isinstance(count, int) or count < 1:
                raise ValueError(f'{name} must be a positive integer.')
        if total_units < strand_count:
            raise ValueError('total_units must be >= strand_count.')
        if type(ralph_rules) is not bool:
            raise ValueError('ralph-rules must be a boolean.')
        self.total_units = total_units
        self.strand_count = strand_count
        self.ralph_rules = ralph_rules
        self.allowed_monomers = _allowed(allowed_monomers, 'allowed_monomers', _monomer)
        self.allowed_motifs = _allowed(allowed_motifs, 'allowed_motifs', _motif)
        if not self.allowed_motifs and total_units != strand_count:
            raise ValueError('An empty allowed_motifs list permits only seed strands.')
        targets = {} if targets is None else targets
        _mapping(targets, 'targets', ('composition', 'motif_ratios', *SCALARS))
        self._targets = {}
        for name, value in targets.items():
            if name in ('composition', 'motif_ratios'):
                if not isinstance(value, dict):
                    raise ValueError(f'{name} must map category names to targets.')
                normalized = {}
                for category, spec in value.items():
                    category = _monomer(category) if name == 'composition' else _motif(category)
                    if category in normalized:
                        raise ValueError(f'Duplicate {name} category: {category}.')
                    normalized[category] = _spec(spec, name)
                self._targets[name] = normalized
            else:
                self._targets[name] = _spec(value, name)
        self._validate_intervals()

    @classmethod
    def from_dict(cls, data):
        """Validate a complete lignin-targets/version 1 request dictionary."""
        _mapping(data, 'request', ('mode', 'schema_version', 'total_units', 'strand_count',
                                   'allowed_monomers', 'allowed_motifs', 'targets', 'ralph-rules'))
        if (data.get('mode') != 'lignin-targets'
                or type(data.get('schema_version')) is not int or data['schema_version'] != 1):
            raise ValueError('Expected mode lignin-targets and schema_version 1.')
        if not {'total_units', 'strand_count'} <= data.keys():
            raise ValueError('total_units and strand_count are required.')
        if 'targets' in data and data['targets'] is None:
            raise ValueError('targets must be an object; omit it for no targets.')
        return cls(**{key: value for key, value in data.items()
                      if key not in ('mode', 'schema_version', 'ralph-rules')},
                   ralph_rules=data.get('ralph-rules', False))

    @classmethod
    def load(cls, filename):
        """Load and validate target JSON; duplicate object fields are errors."""
        def unique(pairs):
            result = {}
            for key, value in pairs:
                if key in result:
                    raise ValueError(f'Duplicate JSON field: {key}.')
                result[key] = value
            return result
        with Path(filename).open(encoding='utf-8') as handle:
            return cls.from_dict(json.load(handle, object_pairs_hook=unique))

    def to_dict(self):
        """Return an independent normalized request suitable for JSON storage."""
        data = {'mode': 'lignin-targets', 'schema_version': 1,
                'total_units': self.total_units, 'strand_count': self.strand_count,
                'allowed_monomers': list(self.allowed_monomers),
                'allowed_motifs': list(self.allowed_motifs),
                'targets': deepcopy(self._targets)}
        # Keep the canonical default request compatible with old fit reports.
        if self.ralph_rules:
            data['ralph-rules'] = True
        return data

    def _validate_intervals(self):
        """Reject demonstrable contradictions without claiming search feasibility."""
        for name, categories, allowed in (
                ('composition', LIGNIN_MONOMERS, self.allowed_monomers),
                ('motif_ratios', MOTIFS, self.allowed_motifs)):
            lows, highs = [], []
            specs = self._targets.get(name, {})
            if name == 'motif_ratios' and not specs:
                continue
            for category in categories:
                low, high = _interval(specs[category], name) if category in specs else (0, 1)
                low, high = max(0, low), min(1, high)
                if category not in allowed:
                    high = min(high, 0)
                if low > high:
                    raise ValueError(f'{name} target conflicts with allowed chemistry.')
                # Composition has an exact integer denominator; check reachable
                # count intervals, including full-list totals and rounding.
                if name == 'composition':
                    low = ceil(low * self.total_units - 1e-10)
                    high = floor(high * self.total_units + 1e-10)
                lows.append(low)
                highs.append(high)
            total = self.total_units if name == 'composition' else 1
            if sum(lows) > total or sum(highs) < total or any(a > b for a, b in zip(lows, highs)):
                raise ValueError(f'{name} tolerance intervals cannot sum to the required total.')

        # A tree of n>=3 regions has at most n-3 extra arms. Concentrating
        # all nonseed units in one strand maximizes that bound; contracting
        # cyclic regions can only reduce the number of regions available.
        max_arms = max(self.total_units - self.strand_count - 2, 0)
        for name, bounds in (('branching_density', (0, 100 * max_arms / self.total_units)),
                             ('mean_branch_size', (1, self.total_units - self.strand_count))):
            if name in self._targets:
                low, high = _interval(self._targets[name], name)
                if max(low, bounds[0]) > min(high, bounds[1]):
                    raise ValueError(f'{name} is incompatible with the exact unit/strand counts.')
        self._validate_mass_intervals()

    def _validate_mass_intervals(self):
        """Check moment intervals jointly, including one-strand and seed-only cases."""
        intervals = {name: _interval(spec, name) for name, spec in self._targets.items()
                     if name in ('Mn', 'Mw', 'dispersity')}
        mn = intervals.get('Mn', (0, float('inf')))
        mw = intervals.get('Mw', (0, float('inf')))
        masses = dictMass()
        seed_by_type = {kind: fsum(masses[data['element']] for _, data in
                                   load_lignin_monomer(kind, coordinates=False).nodes(data=True))
                        for kind in self.allowed_monomers}
        bounds = {}
        for kind in self.allowed_monomers:
            spec = self._targets.get('composition', {}).get(kind)
            low, high = _interval(spec, 'composition') if spec else (0, 1)
            bounds[kind] = (ceil(max(0, low) * self.total_units - 1e-10),
                            floor(min(1, high) * self.total_units + 1e-10))

        def template_total(reverse):
            # Allocate remaining integer counts cheapest/dearest first. With
            # three origins this gives exact composition-constrained mass bounds
            # for the unreacted templates, not a proposed growth distribution.
            counts = {kind: limits[0] for kind, limits in bounds.items()}
            remaining = self.total_units - sum(counts.values())
            for kind in sorted(bounds, key=seed_by_type.get, reverse=reverse):
                take = min(remaining, bounds[kind][1] - counts[kind])
                counts[kind] += take
                remaining -= take
            return fsum(counts[kind] * seed_by_type[kind] for kind in counts)

        seed_masses = [mass for kind, mass in seed_by_type.items() if bounds[kind][1]]
        # All supported reactions retain six ring carbons per original unit.
        # Their only net mass gain over templates is at most one O per added
        # unit (beta ether); the greatest loss is C3H4 (acyclic diol). These conservative
        # bounds reject impossible masses without asserting a realizable fit.
        additions = self.total_units - self.strand_count
        largest_loss = additions * (3 * masses['C'] + 4 * masses['H'])
        mean_min = max(self.total_units * 6 * masses['C'],
                       template_total(False) - largest_loss) / self.strand_count
        mean_max = (template_total(True) + additions * masses['O']) / self.strand_count
        largest_max = (additions + 1) * max(seed_masses) + additions * masses['O']
        mn = (max(mn[0], mean_min), min(mn[1], mean_max))
        mw = (max(mw[0], mean_min), min(mw[1], largest_max))
        # When every strand is a seed, no chemistry can change the masses.
        if self.total_units == self.strand_count:
            mn = (max(mn[0], min(seed_masses)), min(mn[1], max(seed_masses)))
            mw = (max(mw[0], min(seed_masses)), min(mw[1], max(seed_masses)))
        if mn[0] > mn[1] or mw[0] > mw[1]:
            raise ValueError('Mass targets conflict with the exact unit/strand counts and chemistry bounds.')
        # For positive masses, 1 <= Mw/Mn < N (and exactly 1 for N=1).
        lower_ratio = mw[0] / mn[1]
        upper_ratio = mw[1] / mn[0] if mn[0] else float('inf')
        requested = intervals.get('dispersity', (1, float('inf')))
        low = max(1, lower_ratio, requested[0])
        high = min(upper_ratio, requested[1], self.strand_count)
        if low > high or (self.strand_count > 1 and low >= self.strand_count):
            raise ValueError('Mn, Mw and dispersity intervals cannot describe these strands.')

    def _derived_moments(self):
        """Report the missing central mass moment without adding a fit objective."""
        supplied = {key: self._targets[key]['value'] for key in ('Mn', 'Mw', 'dispersity')
                    if key in self._targets}
        if len(supplied) != 2:
            return {}
        if 'dispersity' not in supplied:
            return {'dispersity': supplied['Mw'] / supplied['Mn']}
        if 'Mw' not in supplied:
            return {'Mw': supplied['Mn'] * supplied['dispersity']}
        return {'Mn': supplied['Mw'] / supplied['dispersity']}

    def evaluate(self, strands):
        """Compare measurements with every constraint and return a JSON report.

        Hard failures are reported separately from soft fit. Each supplied target
        has its own tolerance flag. Score is the sum of priority*(error/width)^2;
        an undefined requested observable makes the score null and fit unmet.
        No search or geometry takes place and no strand is modified.
        """
        strands = tuple(strands)
        actual = describe_ensemble(strands)
        hard = []
        for name in ('total_units', 'strand_count'):
            if actual[name] != getattr(self, name):
                hard.append(f'{name}: expected {getattr(self, name)}, got {actual[name]}.')
        for name, allowed in (('composition_counts', self.allowed_monomers),
                              ('motif_counts', self.allowed_motifs)):
            forbidden = [key for key, count in actual[name].items() if count and key not in allowed]
            if forbidden:
                hard.append(f'{name}: forbidden categories {forbidden}.')
        if self.ralph_rules:
            for strand in strands:
                invalid = strand.ralph_rule_violations()
                if invalid:
                    hard.append(f'ralph-rules: strand {strand.strand_id} requires free C4–OH on units {invalid}.')
        checks, errors = [], []
        for name, specs in self._targets.items():
            entries = specs.items() if name in ('composition', 'motif_ratios') else ((None, specs),)
            for category, spec in entries:
                measured = actual[name][category] if category is not None else actual[name]
                width = spec['tolerance'] * (spec['value'] if name in ('Mn', 'Mw') else 1)
                deviation = measured - spec['value'] if measured is not None else None
                normalized = deviation / width if deviation is not None else None
                if normalized is not None and not isfinite(normalized):
                    normalized = None
                met = normalized is not None and (abs(normalized) <= 1 or
                                                  isclose(abs(normalized), 1, abs_tol=1e-10))
                check = {'name': name, 'category': category, **spec, 'actual': measured,
                         'units': DESCRIPTOR_UNITS[name],
                         'tolerance_kind': 'relative' if name in ('Mn', 'Mw') else 'absolute',
                         'deviation': deviation, 'normalized_deviation': normalized, 'met': met}
                if measured is None:
                    check['reason'] = ('No complete motifs exist.' if name == 'motif_ratios'
                                       else 'No whole side branches exist.')
                elif normalized is None:
                    check['reason'] = 'Normalized deviation exceeds floating-point range.'
                else:
                    errors.append(spec['priority'] * normalized * normalized)
                checks.append(check)
        hard_met = not hard
        soft_met = all(check['met'] for check in checks)
        try:
            score = fsum(errors) if all(check['normalized_deviation'] is not None
                                        for check in checks) else None
        except OverflowError:
            score = None
        if score is not None and not isfinite(score):
            score = None
        return {'request': self.to_dict(), 'actual': actual, 'hard_constraints_met': hard_met,
                'hard_failures': hard, 'targets': checks, 'targets_met': soft_met,
                'score': score, 'derived_targets': self._derived_moments(),
                'score_reason': None if score is not None else
                                ('A requested observable is undefined or the numerical score '
                                 'exceeds floating-point range.'),
                'status': 'hard_constraints_failed' if not hard_met else
                          ('targets_met' if soft_met else 'targets_not_met')}
