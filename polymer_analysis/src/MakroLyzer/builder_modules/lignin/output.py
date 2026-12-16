"""Readable run folders and RDKit depictions for automatic lignin ensembles.

Formatting uses the shared fit report and native plans. SVG coordinates are
computed on isolated RDKit molecules, leaving all saved 3D coordinates intact.
"""

from collections import Counter
from pathlib import Path
from urllib.parse import quote

from MakroLyzer.builder_modules.BuilderBase import BuilderOutputHandler
from MakroLyzer.builder_modules.globalHelpers import molecule_from_graph
from MakroLyzer.builder_modules.lignin.growth import LigninStrand


INFO_TEXT = """MakroLyzer lignin builder output
================================

Start with report.md. Open it in a Markdown viewer or a text editor.
Its first table compares your targets with the achieved values and deviations.
It then gives ensemble statistics and each strand's composition, mass, motifs,
and branching in compact summaries, with links to its files.

structures/
    Verified 3D XYZ coordinates, one file per strand. XYZ stores positions only;
    it does not preserve bonds or motif assignments. This folder is empty for a
    topology-only run or when no complete ensemble passes geometry validation.

structure-vis/
    strand_X_units.svg shows H/G/S circles and motif-colored connections,
    with a legend. These show topology only, not a 3D conformation.
    SVG chemical drawings, one per reported strand. Open in a browser or vector
    graphics editor. These are schematic 2D depictions, not projections of the
    final 3D conformation. Atom symbols are black and yellow bonds connect
    different units. No stereochemistry is inferred from 3D.
    Drawings can also describe theoretical candidates without valid 3D coordinates;
    report.md states explicitly when that is the case.

construction-histories/{archive}
    Complete machine-readable archive for MakroLyzer: normalized parameters,
    retained candidate plans with atoms/bonds, statistics, selected coordinates,
    search effort, software versions and detailed geometry/retry diagnostics.
    You do not need to read or edit it to review a normal run. Keep it if you want
    to load/validate the result or build the saved ensemble in 3D later:
    MakroLyzer -buildLignin construction-histories/{archive}
    Run this from the run folder, or supply the full archive path. This creates
    a new run from the reported ensemble without repeating the search.
    Plans include construction history; loading in Python alone does not run
    optimization or resume a search.

construction-histories/strandX.json
    One native construction plan per reported strand (X is its strand ID).
    Includes atoms/bonds, motifs, branches and ordered construction steps.
    Use directly with MakroLyzer -buildLignin to build 3D coordinates later.
    After geometry failure these describe the reported theoretical candidate;
    an exhausted search has no individual strand plans.

Geometry success and target fit are separate: a valid 3D ensemble may miss a
requested statistical target. With require_convergence=false, a completed run may
include starting structures that passed geometry checks but did not reach UFF
convergence; report.md and affected XYZ comments explicitly warn about this. If 3D construction fails, report.md instead labels
any displayed candidate as THEORETICAL, and no failed coordinates are exported.
An exhausted search may have no strands or drawings at all.

A repeated run creates a new numbered folder and preserves earlier results.
"""


def write_run(result, directory, *, xyz_name='lignin.xyz', archive_name='ensemble.json'):
    """Create a fresh run directory containing human and machine-readable output.

    directory is a preferred folder name; existing folders/files cause a numeric
    suffix to be added. Filenames are basenames inside that folder. Returns the
    actual folder. Every run, including failed search/geometry, gets a report
    and guide. Archives and replayable per-strand plans go in
    construction-histories/. XYZ uses the result's validated renderer.
    """
    archive_name, xyz_name = Path(archive_name).name, Path(xyz_name).name
    if Path(archive_name).suffix.lower() != '.json':
        raise ValueError('The complete ensemble archive filename must end in .json.')
    # Keep the configurable ensemble archive distinct from individual plans.
    if Path(archive_name).stem.startswith('strand') and Path(archive_name).stem[6:].isdigit():
        raise ValueError('Archive names strandX.json are reserved for individual strand plans.')
    preferred = Path(directory)
    if not preferred.name or preferred.name in ('.', '..'):
        raise ValueError('Output directory must name a run folder, such as my-lignin.')
    folder, number = preferred, 1
    while True:
        try:
            folder.mkdir(parents=True, exist_ok=False)
            break
        except FileExistsError:
            folder = preferred.with_name(f'{preferred.name}_{number}')
            number += 1
    (folder/'structures').mkdir()
    (folder/'structure-vis').mkdir()
    histories = folder/'construction-histories'
    histories.mkdir()
    (folder/'info.txt').write_text(INFO_TEXT.format(archive=archive_name), encoding='utf-8')
    result.render(BuilderOutputHandler(folder/'structures'/xyz_name), report_file=histories/archive_name)
    data = result.data
    candidate = _reported_candidate(data)
    images = {}
    schematics = {}
    drawing_errors = []
    if candidate is not None:
        for plan in candidate['plans']:
            strand = LigninStrand.from_dict(plan)
            from MakroLyzer.builder_modules.lignin.schematics import draw_unit_schematic
            schematic = folder/'structure-vis'/f'strand_{strand.strand_id}_units.svg'
            draw_unit_schematic(strand, schematic)
            schematics[strand.strand_id] = schematic.relative_to(folder).as_posix()
            # Save the same candidate shown in the report, including failure fallback.
            strand.save(histories/f'strand{strand.strand_id}.json')
            image = folder/'structure-vis'/f'strand_{strand.strand_id}.svg'
            try:
                draw_strand(strand, image)
            except (ValueError, RuntimeError) as error:
                drawing_errors.append(f'Strand {strand.strand_id}: {error}')
            else:
                images[strand.strand_id] = image.relative_to(folder).as_posix()
    text = format_report(data, images, folder, schematics=schematics)
    if drawing_errors:
        text += '\n## Unavailable 2D drawings\n\n' + '\n'.join(f'- {error}' for error in drawing_errors) + '\n'
    (folder/'report.md').write_text(text, encoding='utf-8')
    return folder


def _reported_candidate(data):
    """Select the realized/theoretical choice, or the best theory after failure."""
    selected = data['selected_candidate_id']
    if selected is not None:
        return next(candidate for candidate in data['candidates'] if candidate['id'] == selected)
    return data['candidates'][0] if data['candidates'] else None


def draw_strand(strand, path):
    """Draw saved chemistry as a plain 2D SVG with yellow interunit bonds.

    Carbon-bound hydrogens are implicit and OH remains readable. Atoms are
    black, with no monomer annotations or caption. No bonds are inferred from
    XYZ and no geometry optimization is invoked. Canvas size follows the 2D
    drawing extent.
    """
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    graph = strand.graph
    molecule = molecule_from_graph(graph)
    for atom, (_, data) in zip(molecule.GetAtoms(), graph.nodes(data=True)):
        atom.SetIntProp('lignin_unit', data['monomer_id'])
    molecule = Chem.RemoveHs(molecule)
    Chem.RemoveStereochemistry(molecule)
    rdDepictor.Compute2DCoords(molecule)
    positions = molecule.GetConformer().GetPositions()
    extent = positions.max(axis=0) - positions.min(axis=0)
    width = max(700, min(12000, int(extent[0] * 40 + 140)))
    height = max(450, min(12000, int(extent[1] * 40 + 140)))
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    options = drawer.drawOptions()
    options.addStereoAnnotation = False
    # Keep chemical symbols monochrome; only interunit bonds carry color.
    options.useBWAtomPalette()
    # Suppress red boxes for crowded 2D labels; 3D validation is separate.
    options.flagCloseContactsDist = 0
    bonds = [bond.GetIdx() for bond in molecule.GetBonds()
             if bond.GetBeginAtom().GetIntProp('lignin_unit') != bond.GetEndAtom().GetIntProp('lignin_unit')]
    drawer.DrawMolecule(molecule,
                        highlightAtoms=[], highlightBonds=bonds,
                        highlightBondColors={bond: (1.0, 0.85, 0.25) for bond in bonds})
    drawer.FinishDrawing()
    Path(path).write_text(drawer.GetDrawingText(), encoding='utf-8')


def _number(value):
    """Format numerical display only; all comparisons use the existing exact report."""
    if value is None:
        return 'not defined'
    # Round display values only and avoid a misleading negative zero.
    return '0' if abs(value) < 0.0005 else f'{value:.3f}'.rstrip('0').rstrip('.')


def _table(headers, rows):
    """Create a Markdown table while protecting cell separators and newlines."""
    def cell(value):
        return str(value).replace('|', r'\|').replace('\n', ' ')
    return ['| ' + ' | '.join(map(cell, headers)) + ' |',
            '| ' + ' | '.join('---' for _ in headers) + ' |',
            *['| ' + ' | '.join(map(cell, row)) + ' |' for row in rows], '']


def _target_rows(data, report):
    """Convert fit checks into readable units, including percentage-point errors."""
    actual = report['actual'] if report is not None else {}
    rows = []
    for key, label in (('total_units', 'Total monomer units'), ('strand_count', 'Strands')):
        value = actual.get(key)
        wanted = data['request'][key]
        rows.append((label, str(wanted), _number(value),
                     _number(value - wanted) if value is not None else 'not available',
                     'exact', 'yes' if value == wanted else 'no', 'hard constraint'))
    for check in report['targets'] if report else _unmeasured_targets(data['request']):
        name, category = check['name'], check['category']
        fractional = name in ('composition', 'motif_ratios')
        label = f"{'Origin' if name == 'composition' else 'Motif'}: {category}" if fractional else {
            'Mn': 'Mn (g/mol)', 'Mw': 'Mw (g/mol)', 'dispersity': 'Dispersity (Mw/Mn)',
            'branching_density': 'Branching density (per 100 units)',
            'mean_branch_size': 'Mean whole side-branch size (units)'}[name]
        wanted, measured, deviation = check['value'], check['actual'], check['deviation']
        if fractional:
            requested = f'{_number(100*wanted)}%'
            achieved = f'{_number(100*measured)}%' if measured is not None else 'not defined'
            error = f'{_number(100*deviation)} pp' if deviation is not None else 'not defined'
            tolerance = f"±{_number(100*check['tolerance'])} pp"
        else:
            requested, achieved, error = _number(wanted), _number(measured), _number(deviation)
            suffix = '%' if name in ('Mn', 'Mw') else ''
            tolerance = f"±{_number(check['tolerance'] * (100 if suffix else 1))}{suffix}"
        rows.append((label, requested, achieved, error, tolerance,
                     'yes' if check['met'] else 'no', _number(check['priority'])))
    return rows


def _unmeasured_targets(request):
    """Keep every requested target visible when search produced no ensemble."""
    result = []
    for name, specs in request.get('targets', {}).items():
        entries = specs.items() if name in ('composition', 'motif_ratios') else ((None, specs),)
        for category, spec in entries:
            result.append({'name': name, 'category': category, **spec,
                           'actual': None, 'deviation': None, 'met': False})
    return result


def _fraction(value):
    """Render undefined percentages explicitly rather than inventing zero."""
    return f'{_number(100*value)}%' if value is not None else 'not defined'


def _formula(formula):
    """Display the saved elemental counts in conventional C/H-first order."""
    order = [key for key in ('C', 'H') if key in formula]
    order += sorted(set(formula) - set(order))
    return ''.join(f'{key}{formula[key] if formula[key] != 1 else ""}' for key in order)


def format_report(data, images, folder, *, schematics=None):
    """Format target comparison first, then compact chemical strand summaries.

    For geometry failure, report the best theoretical candidate with an explicit
    label; never call its values realized. Undefined observations stay undefined.
    Detailed paths, bonds and construction history remain in the JSON archive.
    """
    candidate = _reported_candidate(data)
    report = data['report'] if data['report'] is not None else (candidate['report'] if candidate else None)
    scope = ('Realized ensemble' if data['status'] == 'complete' else
             'THEORETICAL ensemble; no verified 3D realization')
    if candidate is None:
        scope = 'No complete ensemble was found; actual values are unavailable.'
    lines = ['# Lignin builder report', '', f"Run status: **{data['status']}**. {scope}.", '']
    # Derive the warning from the selected coordinates, including when a saved
    # result is loaded. Completed output must never imply UFF convergence.
    unfinished = [str(entry['strand_id']) for entry in data['coordinates']
                  if entry['optimization'].get('converged') is False]
    if unfinished:
        lines += ['**WARNING: UFF did not converge for strand(s) ' + ', '.join(unfinished)
                  + '.** Geometry checks passed, but these starting structures are '
                  'not fully minimized. See the archive for energies, iteration limits and UFF status.', '']
    if candidate is not None:
        lines += [f"Candidate: {candidate['id']}. Target fit: **{report['status']}**.", '']
    lines += _table(('Target', 'Requested', 'Actual', 'Deviation (actual − target)',
                     'Tolerance', 'Met?', 'Priority'), _target_rows(data, report))
    lines += ['Fractions use percentages; **pp** means percentage points. Mass tolerances are relative.',
              'Values have at most three decimal places; the JSON archive retains full precision.', '']
    if report is not None:
        for check in report['targets']:
            if check.get('reason'):
                lines += [f"- {check['name']}: {check['reason']}"]
        actual = report['actual']
        lines += ['', '## Ensemble measurements', '']
        lines += _table(('Measurement', 'Value'), [
            ('Formula summed across strands', _formula(actual['formula'])),
            ('Mn (g/mol)', _number(actual['Mn'])), ('Mw (g/mol)', _number(actual['Mw'])),
            ('Dispersity', _number(actual['dispersity'])),
            ('Branching density (per 100 units)', _number(actual['branching_density'])),
            ('Whole side-branch sizes', ', '.join(map(str, actual['whole_branch_sizes'])) or 'none'),
            ('Mean whole side-branch size', _number(actual['mean_branch_size'])),
            ('Fit score', _number(report['score']))])
        lines += ['Branching density counts connections beyond two at each junction, per 100 units:',
                  'three connections contribute one, four contribute two. Cyclic regions are treated as single regions.',
                  'Whole side-branch sizes include nested descendants and depend on the designated main path.', '']
        lines += _composition_lines(actual)
        if report['hard_failures']:
            lines += ['Hard constraints: ' + '; '.join(report['hard_failures']), '']
        if report.get('score_reason'):
            lines += [report['score_reason'], '']
        records = {record['strand_id']: record for record in actual['strands']}
        files = {item['strand_id']: item['path'] for item in data['outputs']['xyz']}
        for plan in candidate['plans']:
            strand = LigninStrand.from_dict(plan)
            lines += _strand_lines(strand, records[strand.strand_id], images, files, folder, schematics=schematics)
    lines += ['## Search and geometry diagnostics', '',
              f"Geometry: **{data['geometry']['status']}**. Seed: {data['search']['settings']['seed']}.", '',
              'Geometry reports the outcome of 3D construction and validation. '
              'The seed controls the randomized theoretical search for reproducibility.', '']
    geometry_settings = data['geometry']['settings']
    lines += [('UFF convergence is required.' if geometry_settings.get('require_convergence', True)
               else 'UFF iteration-limit results may be exported with a warning when chemistry '
                    'and geometry checks pass. Other optimizer errors still reject the geometry.'), '']
    if geometry_settings.get('optimizer', 'native') == 'guarded':
        # Count work across failed as well as successful strand attempts.
        calls = [call for attempt in data['geometry']['attempts']
                 for call in attempt.get('optimizations', [])]
        trials = sum(len(call.get('guarded_trials', [])) for call in calls)
        fallbacks = sum(bool(call.get('guarded_fallback')) for call in calls)
        recoveries = sum(bool(call.get('guarded_final_recovery')) for call in calls)
        lines += ['Intermediate UFF uses the **experimental guarded optimizer**. '
                  'Native UFF performs final relaxation; speculative trials and '
                  'native fallbacks are recorded in the archive. Conformations '
                  'and runtime may differ from native optimization.', '',
                  f'Guarded work: **{trials}** trials, **{fallbacks}** native '
                  f'intermediate fallbacks, **{recoveries}** final recoveries.', '']
    if geometry_settings.get('placement', 'full') == 'staged':
        lines += ['Placement trials use **experimental staged UFF evaluation** (policy 1): '
                  '100-iteration screens, refinement of the best two products, '
                  'and expansion when the shortlist remains unsuitable. The matching '
                  'relaxed product warm-starts growth after topology verification. '
                  'The final unrestricted pass follows the configured convergence policy; '
                  'candidate choices and conformations may differ.', '']
    if geometry_settings.get('relaxation', 'global') == 'local':
        lines += ['Intermediate UFF uses **experimental local relaxation** (policy 1): '
                  'complete nearby units can move while distant atoms stay fixed. '
                  'All atoms retain their force-field interactions. The final pass is '
                  'unrestricted and must pass the usual acceptance checks. '
                  'Local step recovery and runtime limits are not yet implemented.', '']
    intermediate = geometry_settings.get('intermediate_iterations')
    if intermediate is not None:
        # Report the effective cap, including a lower CLI-wide UFF limit.
        final_limit = geometry_settings['max_iterations']
        lines += [f'UFF iteration limits per minimization: intermediate **{min(intermediate, final_limit)}**, '
                  f'final **{final_limit}**.', '',
                  'Intermediate passes may reach their iteration limit. Exported structures '
                  'must pass geometry checks and the configured final convergence policy.', '']
    # Count trial work separately from the additions retained in final structures.
    explanations = {
        'starts': 'Ensemble growth attempts begun, including refinements.',
        'restarts': 'New attempts after a failed growth attempt.',
        'proposals': 'Addition trials evaluated, including replayed refinement prefixes.',
        'accepted_additions': 'Trials passing chemistry and precursor checks; not all are retained.',
        'chemistry_rejections': 'Addition trials rejected by chemical validation.',
        'precursor_rejections': 'Trials leaving too few units to convert temporary forbidden motifs.',
        'backtracks': 'Returns to earlier growth checkpoints to try other continuations.',
        'completed': 'Complete ensembles generated, including duplicates and refinements.',
        'duplicates': 'Completed ensembles matching an earlier ensemble.',
        'distinct': 'Unique completed ensembles found, including those not retained.',
        'largest_partial_units': 'Largest total unit count reached across an ensemble, including completions.',
        'refinements': 'Attempts to improve a retained ensemble by regrowing part of one strand.',
        'improvements': 'Completed refinements ranked better than their parent ensemble.',
        'stop_reason': {
            'proposal_limit': 'Stopped because the addition-trial budget was reached.',
            'candidate_limit': 'Stopped because the requested number of complete ensembles was reached.',
            'restart_limit': 'Stopped after failed growth because no further restarts were allowed.',
        }.get(data['search']['diagnostics']['stop_reason'], 'Reason the search ended.'),
    }
    lines += _table(('Search counter', 'Value', 'Explanation'), [
        (name, value, explanations.get(name, ''))
        for name, value in data['search']['diagnostics'].items()])
    attempts = data['geometry']['attempts']
    lines += _table(('Candidate', 'Strand', 'Attempt', 'Outcome', 'Reason'), [
        (item['candidate_id'], item['strand_id'], item.get('attempt', 'cache'), item['status'],
         item.get('error', f"reused attempt {item['source_attempt']}" if 'source_attempt' in item else ''))
        for item in attempts])
    warnings = Counter(message for item in attempts for message in item.get('warnings', []))
    if warnings:
        lines += ['### Placement / optimization warnings', '']
        lines += _table(('Warning', 'Occurrences'), warnings.items())
    archive_path = Path(data['outputs']['report'])
    archive = archive_path.name
    archive_link = archive_path.relative_to(folder).as_posix()
    lines += [f'Full plans, atom/bond data and all optimizer traces: [{archive}]({quote(archive_link)}).',
              'See [info.txt](info.txt) for the output guide.', '']
    return '\n'.join(lines)


def _composition_lines(record):
    """Display every origin and named motif, including unconstrained categories."""
    lines = ['### Origin composition', '']
    lines += _table(('Origin', 'Units', 'Fraction'), [
        (kind, count, _fraction(record['composition'][kind])) for kind, count in record['composition_counts'].items()])
    lines += ['### Motif composition', '']
    lines += _table(('Motif', 'Occurrences', 'Fraction'), [
        (name, count, _fraction(record['motif_ratios'][name])) for name, count in record['motif_counts'].items()])
    return lines


def _strand_lines(strand, record, images, files, folder, *, schematics=None):
    """Show a structure and one compact property table for a saved strand.

    Origins include counts and percentages; only present motifs are listed.
    Atom-level detail and growth bookkeeping remain in the ensemble archive.
    """
    identity = strand.strand_id
    plan_link = f'construction-histories/strand{identity}.json'
    lines = [f'## Strand {identity}', '', f'[Construction plan (JSON)]({quote(plan_link)})', '']
    if identity in files:
        relative = Path(files[identity]).relative_to(folder).as_posix()
        lines += [f'[3D XYZ coordinates]({quote(relative)})', '']
    if schematics and identity in schematics:
        lines += [f'![Strand {identity}: H/G/S unit diagram]({quote(schematics[identity])})', '']
    if identity in images:
        lines += [f'![Strand {identity}: schematic chemical structure]({quote(images[identity])})', '']
    origins = '; '.join(f"{kind}: {count} ({_fraction(record['composition'][kind])})"
                        for kind, count in record['composition_counts'].items())
    motifs = '; '.join(f'{name}: {count}' for name, count in record['motif_counts'].items() if count)
    lines += _table(('Property', 'Value'), [
        ('Monomer units', record['total_units']), ('Formula', _formula(record['formula'])),
        ('Molar mass (g/mol)', _number(record['molar_mass'])),
        ('H/G/S composition', origins), ('Motifs (counts)', motifs or 'none'),
        ('Branching density (per 100 units)', _number(record['branching_density'])),
        ('Whole side-branch sizes (units)', ', '.join(map(str, record['whole_branch_sizes'])) or 'none'),
        ('Mean whole side-branch size (units)', _number(record['mean_branch_size']))])
    return lines
