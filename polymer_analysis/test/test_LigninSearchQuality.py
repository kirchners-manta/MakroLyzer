"""Lock down the reachable mixed-target failure reported in ligninTests.

These are the user's scientific targets and original budgets, independent of
untracked result files. Quality checks use actual chemically valid products.
"""

import pytest

from MakroLyzer.builder_modules.lignin.growth import LigninStrand, search_ensembles
from MakroLyzer.builder_modules.lignin.targets import LigninTargets


MOTIF_TARGETS = {
    'beta-O-4': (.60, .05),
    'phenylcoumaran-beta-5': (.10, .03),
    'resinol-beta-beta': (.08, .03),
    'spirodienone-beta-1': (.05, .03),
    '1,2-diarylpropane-1,3-diol-beta-1': (.05, .03),
    'biphenyl-ether-5-O-4': (.07, .03),
    'dibenzodioxocin-5-5/4-O-beta': (.05, .03),
}


def mixed_targets(units, strands):
    """The original requested composition, seven-motif mixture and dispersity."""
    return LigninTargets(units, strands, targets={
        'composition': {kind: {'value': value, 'tolerance': .1}
                        for kind, value in (('G', .5), ('S', .3), ('H', .2))},
        'motif_ratios': {name: {'value': value, 'tolerance': tolerance}
                         for name, (value, tolerance) in MOTIF_TARGETS.items()},
        'dispersity': {'value': 1.3, 'tolerance': .25}})


@pytest.mark.parametrize('units,strands', [(25, 4), (78, 5)])
def test_original_mixed_targets_fit_with_the_original_search_budget(units, strands):
    target = mixed_targets(units, strands)
    result = search_ensembles(target, seed=42, candidate_limit=20, keep=5, proposal_limit=5000)
    assert result.best is not None
    assert result.best.report['targets_met'], result.best.report['targets']
    assert result.diagnostics['proposals'] <= 5000
    # Verify the retained product, not just a predicted quota or edited report.
    plans = [LigninStrand.from_dict(s.to_dict()) for s in result.best.strands]
    assert target.evaluate(plans) == result.best.report


def test_catalogue_representations_do_not_bias_motif_sampling_probability():
    from collections import Counter
    from MakroLyzer.builder_modules.lignin.connections import LINKAGE_OPERATIONS
    from MakroLyzer.builder_modules.lignin.search import _Search, normalize_search_settings
    engine = _Search(LigninTargets(6, 1), normalize_search_settings({}))
    frame = engine._frame(engine._seeds(), 5)
    totals = Counter()
    for proposal, weight in frame.options:
        totals[LINKAGE_OPERATIONS[proposal.linker].motif] += weight
    # With no motif objective, each category gets equal total sampling mass,
    # including categories with one alias or two ordered incoming units.
    assert len(totals) == 7
    assert list(totals.values()) == pytest.approx([1]*7)
    directions = Counter()
    for proposal, weight in frame.options:
        directions[proposal.linker] += weight
    assert directions['spirodienone-beta-1'] == pytest.approx(directions['spirodienone-1-beta'])


def test_invalid_trials_do_not_consume_valid_alternative_slots():
    from MakroLyzer.builder_modules.lignin.search import _Search, normalize_search_settings
    target = LigninTargets(4, 1, allowed_monomers=['S'],
                           allowed_motifs=['beta-O-4', 'phenylcoumaran-beta-5'])
    engine = _Search(target, normalize_search_settings({'seed':0, 'trials_per_step':3}))
    frame = engine._frame(engine._seeds(), 3)
    engine._sample_children(frame)
    assert len(frame.children) == 3
    assert engine.stats['chemistry_rejections'] > 0
    assert engine.stats['proposals'] == engine.stats['accepted_additions'] + engine.stats['chemistry_rejections']
    assert engine.stats['proposals'] > 3


def test_discrete_preferences_respect_composite_unit_costs_and_all_ratio_windows():
    from MakroLyzer.builder_modules.lignin.sampling import MOTIF_COSTS, SamplingGuide
    for units, strands in ((25,4), (78,5)):
        target = mixed_targets(units, strands)
        guide = SamplingGuide(target)
        assert sum(guide.origins.values()) == units
        assert sum(count*MOTIF_COSTS[name] for name,count in guide.motifs.items()) == units-strands
        denominator = sum(guide.motifs.values())
        for name,(value,tolerance) in MOTIF_TARGETS.items():
            assert abs(guide.motifs[name]/denominator-value) <= tolerance


def test_unmet_fit_is_refined_without_exceeding_the_shared_chemistry_budget(monkeypatch):
    original = LigninStrand.add
    calls = []
    def observe(self, *args, **kwargs):
        calls.append(1)
        return original(self, *args, **kwargs)
    monkeypatch.setattr(LigninStrand, 'add', observe)
    # This discrete all-G ether ensemble cannot realize D=1.2 exactly. It must
    # retain its best valid approximation, while still trying suffix refinement.
    target = LigninTargets(6,2,allowed_monomers=['G'],allowed_motifs=['beta-O-4'],
                           targets={'dispersity':{'value':1.2,'tolerance':.03}})
    result = search_ensembles(target, seed=0, candidate_limit=8, proposal_limit=500)
    assert result.diagnostics['refinements'] > 0
    assert len(calls) == result.diagnostics['proposals'] <= 500
    assert result.status == 'targets_not_met'
    assert all(c.report['hard_constraints_met'] for c in result.candidates)


def test_refinement_replays_a_real_branched_prefix_without_mutating_the_parent():
    from MakroLyzer.builder_modules.lignin.search import EnsembleCandidate, _Search, normalize_search_settings
    strand = LigninStrand('G', monomer_id=1)
    strand.add('beta-O-4','G')
    strand.add('beta-O-4','S')
    strand.add('biphenyl-ether-4-O-5','G',target_id=2,start_branch=True)
    strand.add('4-O-beta','H',target_id=4)
    target = LigninTargets(5,1,targets={'branching_density':{'value':40,'tolerance':.1}})
    candidate = EnsembleCandidate(1, (strand,), target.evaluate([strand]))
    assert not candidate.report['targets_met']
    before = strand.to_dict()
    engine = _Search(target, normalize_search_settings({'seed':0}))
    prefix = engine._refinement(candidate)[0]
    assert 1 <= len(prefix.monomers) < len(strand.monomers)
    assert prefix.history == strand.history[:len(prefix.history)]
    assert LigninStrand.from_dict(prefix.to_dict()).to_dict() == prefix.to_dict()
    assert candidate.strands[0].to_dict() == before
    assert engine.stats['proposals'] == engine.stats['accepted_additions'] == len(prefix.history)
