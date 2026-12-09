"""Draw a linker XYZ structure with yellow motif highlights and position labels.

Run with --all to regenerate all cards and the overview, or with no arguments
to render beta-O-4.xyz beside this script. XYZ must
contain all hydrogens and coordinates in angstroms for a neutral molecule:
it stores no bonds, so connectivity and bond orders are inferred from geometry.
The drawing uses skeletal notation (implicit carbon-bound H, explicit OH),
without lone-pair dots or stereochemistry inferred from the 3D conformation.
"""

import argparse
from copy import deepcopy
from html import unescape
from pathlib import Path
import re
from textwrap import wrap
from xml.etree import ElementTree as ET

from rdkit import Chem
from rdkit.Chem import rdDepictor, rdDetermineBonds
from rdkit.Chem.Draw import rdMolDraw2D


# Mapped query atoms define the highlighted core, rather than relying on XYZ
# atom order. Unmapped atoms constrain its chemical context and stay uncoloured.
# Label tokens a/b/g are converted to Greek SVG text after RDKit places them.
MOTIFS = (
    (
        'biphenyl-ether-5-O-4',
        '[c:4]1(-[O:2]-[c:5]2[c]([OH])[c][c][c]([#6])[c]2)'
        '[c][c][c]([#6])[c][c]1',
        # Ring context distinguishes B’s C5 (beside its free phenol) from
        # A’s C4 (para to its side chain), without relying on XYZ order.
        {4: '4', 2: None, 5: '5'},
        {4: 'A', 5: 'B'},
    ),
    (
        '1,2-diarylpropane-1,3-diol-beta-1',
        '[c:1]-[CH:2](-[CH2:3]-[OH])-[CH:4](-[OH])-c',
        # A supplies the retained ring C1; B supplies the alpha/beta/gamma
        # diol backbone. A’s original side chain is absent.
        {1: '1', 2: 'b', 3: 'g', 4: 'a'},
        {1: 'A', 2: 'B', 3: 'B', 4: 'B'},
    ),
    (
        'beta-O-4',
        '[c:4]-[O:2]-[CH:1](-[CH2]-[OH])-[CH](-[O])-[#6]',
        {1: 'b', 2: None, 4: '4'},
        {1: 'B', 4: 'A'},
    ),
    (
        'phenylcoumaran-beta-5',
        '[c:5]1[c:4][O:6][CH:2](-c)[CH:1]1-[CH2]-[OH]',
        {1: 'b', 2: 'a', 4: '4', 5: '5', 6: None},
        {1: 'B', 2: 'B', 4: 'A', 5: 'A'},
    ),
    (
        'resinol-beta-beta',
        '[CH:1]12[CH:2](-c)[O:3][CH2:4][CH:5]1[CH:6](-c)[O:7][CH2:8]2',
        # Resinol's two halves have equivalent topology. For the supplied XYZ,
        # the first matched half is A, following the supplied XYZ atom order.
        {1: 'b', 2: 'a', 3: None, 4: "g'", 5: "b'", 6: "a'", 7: None, 8: 'g'},
        {1: 'A', 2: 'A', 4: 'B', 5: 'B',
         6: 'B', 8: 'A'},
    ),
    (
        'spirodienone-beta-1',
        '[C:1]12([CH:2]([CH:12](-[CH2]-[OH])-[O:13]-[c:14])'
        '[O:3][CH:4](-c)[CH:5]1-[CH2]-[OH])'
        '[CH:6]=[C:7]([O])-[C:8](=[O:9])-[C:10]([O])=[CH:11]2',
        # Include the spiro ring, dienone ring/carbonyl, and precursor beta ether.
        # Prime denotes the dienone unit; double prime denotes its ether partner.
        {1: "1'", 2: "a'", 3: None, 4: 'a', 5: 'b', 6: None,
         7: None, 8: None, 9: None, 10: None, 11: None,
         12: "b'", 13: None, 14: "4''"},
        {1: 'A', 2: 'A', 4: 'B', 5: 'B',
         12: 'A', 14: 'C'},
    ),
    (
        'dibenzodioxocin-5-5/4-O-beta',
        '[c:5]1-[c:15][c:14]-[O:16]-[CH:2](-[CH2]-[OH])'
        '-[CH:1](-c)-[O:6]-[c:4]1',
        # Highlight the complete eight-membered ring, including both ethers.
        # The alpha ether identifies A; the beta ether identifies C, so the
        # two phenolic roles do not depend on XYZ atom order. B is the bridge.
        {5: '5', 15: "5'", 14: "4'", 16: None, 2: 'b', 1: 'a', 6: None, 4: '4'},
        {5: 'A', 15: 'C', 14: 'C', 2: 'B',
         1: 'B', 4: 'A'},
    ),
)

LABEL_COLOURS = {'A': '#DC267F', 'B': '#785EF0', 'C': '#FE6100'}
FONT_FAMILY = 'Arial, Helvetica, sans-serif'

# Participants are chemical roles, independent of which unit was added first.
# A is pink, B purple, and C orange on every card and in the overview.
# These requirements describe the providers before the motif is completed.
PANEL_CONTENT = {
    'beta-O-4': {
        'title': 'β–O–4 ether',
        'participants': (
            ('A', 'HGS', ('4 (free phenolic OH)',)),
            ('B', 'HGS', ('β (α–β double bond)',)),
        ),
        'notes': (),
    },
    'phenylcoumaran-beta-5': {
        'title': 'Phenylcoumaran (β–5)',
        'participants': (
            ('A', 'HG', ('5 and free 4-OH',)),
            ('B', 'HGS', ('β (α–β double bond)',)),
        ),
        'notes': ('A: S has no C5-H.', 'A’s 4-OH forms the ether closure.'),
    },
    'resinol-beta-beta': {
        'title': 'Resinol (β–β)',
        'participants': (
            ('A', 'HGS', ('β and free γ-OH', 'α–β double bond')),
            ('B', 'HGS', ('β and free γ-OH', 'α–β double bond')),
        ),
        'notes': ('Both γ-OH groups form the cyclic ether bridges.',),
    },
    'spirodienone-beta-1': {
        'title': 'Spirodienone (β–1)',
        'participants': (
            ('A', 'HGS', ('1, free α-OH / 4-OH',)),
            ('B', 'HGS', ('β (α–β double bond)',)),
            ('C', 'HGS', ('4 in β-O-4 with A',)),
        ),
        'notes': ('A–C β-O-4 must already exist.', 'A forms the dienone ring.'),
    },
    '1,2-diarylpropane-1,3-diol-beta-1': {
        'title': '1,2-Diarylpropane-1,3-diol (β–1)',
        'participants': (
            ('A', 'HGS', ('1 with an isolated tail',)),
            ('B', 'HGS', ('β (α–β double bond)',)),
        ),
        'notes': ('A loses its isolated side chain.', 'Coproducts are omitted.'),
    },
    'biphenyl-ether-5-O-4': {
        'title': 'Biphenyl ether (5–O–4)',
        'participants': (
            ('A', 'HGS', ('4 (free phenolic OH)',)),
            ('B', 'HG', ('5 (free C5-H)',)),
        ),
        'notes': ('B: S has no C5-H.', 'A supplies the ether oxygen.'),
    },
    'dibenzodioxocin-5-5/4-O-beta': {
        'title': 'Dibenzodioxocin (5–5/4–O–β)',
        'participants': (
            ('A', 'HG', ('Free C5-H and 4-OH',)),
            ('B', 'HGS', ('α–β double bond',)),
            ('C', 'HG', ('Free C5-H and 4-OH',)),
        ),
        'notes': ('A5–C5 bond and two ether closures.', 'Eight-membered ring.'),
    },
}


def annotate_linkers(molecule):
    """Annotate supported motifs in place; return highlighted atom/bond indices.

    Highlight beta-O-4's three-atom C-beta--O--C4 path and complete cyclic
    cores for phenylcoumaran, resinol, spirodienone and dibenzodioxocin, and the acyclic diol
    backbone with its chain C1. Primed labels separate
    participating units; symmetric matches are labelled only once per core.
    """
    atoms = set()
    bonds = set()
    for name, smarts, labels, roles in MOTIFS:
        query = Chem.MolFromSmarts(smarts)
        seen = set()
        for match in molecule.GetSubstructMatches(query):
            mapped = {
                atom.GetAtomMapNum(): match[atom.GetIdx()]
                for atom in query.GetAtoms() if atom.GetAtomMapNum()
            }
            core = frozenset(mapped.values())
            if core in seen:
                continue
            seen.add(core)
            # Later, more specific motifs take precedence over their precursor
            # substructures when choosing the information panel (spirodienone).
            molecule.SetProp('_drawing_motif', name)
            atoms.update(core)
            # Transfer only bonds belonging to the mapped query core; this
            # avoids highlighting unrelated bonds between neighboring motifs.
            for bond in query.GetBonds():
                start, end = bond.GetBeginAtom(), bond.GetEndAtom()
                if start.GetAtomMapNum() and end.GetAtomMapNum():
                    bonds.add(molecule.GetBondBetweenAtoms(
                        match[start.GetIdx()], match[end.GetIdx()],
                    ).GetIdx())
            for number, label in labels.items():
                if label is not None:
                    atom = molecule.GetAtomWithIdx(mapped[number])
                    atom.SetProp('atomNote', label)
                    atom.SetProp('_linker_role', roles[number])
    return sorted(atoms), sorted(bonds)


def colour_position_labels(svg, molecule):
    """Colour SVG position notes by unit role and replace tokens with Greek.

    RDKit emits each note character separately, in atom order. Check that
    sequence before recolouring, so changes to its SVG format fail visibly
    instead of assigning a label to the wrong unit. Element symbols stay black.
    """
    notes = iter(
        (character, atom.GetProp('_linker_role'))
        for atom in molecule.GetAtoms() if atom.HasProp('atomNote')
        for character in atom.GetProp('atomNote')
    )
    greek = {'a': '&#945;', 'b': '&#946;', 'g': '&#947;', "'": '&#8242;'}

    def replace_note(match):
        """Replace one checked SVG note glyph with its coloured Greek glyph."""
        expected = next(notes, None)
        if expected is None or unescape(match[2]) != expected[0]:
            raise ValueError('RDKit SVG notes do not match the atom label sequence.')
        character, role = expected
        header = match[1].replace('fill:#000000', f'fill:{LABEL_COLOURS[role]}')
        header = header.replace("class='note'", f"class='note' data-role='{role}'")
        return header + greek.get(character, character) + match[3]

    svg = re.sub(r"(<text\b[^>]*class='note'[^>]*>)(.*?)(</text>)", replace_note, svg)
    if next(notes, None) is not None:
        raise ValueError('RDKit omitted position labels from the SVG.')
    return svg


def read_xyz(path):
    """Return a sanitized RDKit molecule inferred from a neutral XYZ file."""
    molecule = Chem.MolFromXYZBlock(path.read_text(encoding='utf-8'))
    if molecule is None or molecule.GetNumAtoms() == 0:
        raise ValueError(f'Cannot read a molecule from {path}.')

    # Recover single/double bonds before removing explicit hydrogens. Their
    # positions and valences are needed to distinguish OH, ether, and alkene.
    rdDetermineBonds.DetermineBonds(molecule, charge=0, embedChiral=False)
    Chem.SanitizeMol(molecule)
    if len(Chem.GetMolFrags(molecule)) != 1:
        raise ValueError('Expected one connected linker structure.')
    if any(atom.GetNumRadicalElectrons() for atom in molecule.GetAtoms()):
        raise ValueError('Expected a closed-shell structure with all hydrogens present.')

    # A relaxed model conformation is not an experimental stereo assignment.
    Chem.RemoveStereochemistry(molecule)
    return Chem.RemoveHs(molecule)


def add_information_panel(svg, motif):
    """Return SVG with participant eligibility and special conditions below the structure.

    Every figure has the same canvas and panel position for stable gallery
    navigation. Structures retain their scale unless they exceed the shared
    drawing area; those are reduced uniformly to fit without clipping.
    """
    namespace = 'http://www.w3.org/2000/svg'
    ET.register_namespace('', namespace)
    root = ET.fromstring(svg)
    _, _, old_width, old_height = map(float, root.attrib['viewBox'].split())
    width, structure_height = 920, 400
    scale = min(1, (width - 24) / old_width, structure_height / old_height)
    top = structure_height + 12
    height = top + 278
    root.set('width', f'{width:g}px')
    root.set('height', f'{height:g}px')
    root.set('viewBox', f'0 0 {width:g} {height:g}')
    root.set('data-motif', motif)

    # Center each molecule inside the same area while keeping bond lengths and
    # label sizes consistent across the supplied structures.
    drawing_width, drawing_height = old_width * scale, old_height * scale
    left, upper = (width - drawing_width) / 2, (structure_height - drawing_height) / 2
    drawing = ET.Element(f'{{{namespace}}}g', {
        'id': 'linker-structure',
        'transform': f'translate({left:g},{upper:g}) scale({scale:g})',
        # The overview fits the molecular canvas, rather than the padded card.
        'data-viewbox': f'{left:g} {upper:g} {drawing_width:g} {drawing_height:g}',
    })
    drawing.extend(list(root))
    root[:] = []
    ET.SubElement(root, f'{{{namespace}}}rect', {
        'width': str(width), 'height': str(height), 'fill': 'white',
    })
    root.append(drawing)
    panel = ET.SubElement(root, f'{{{namespace}}}g', {
        'id': 'linker-information', 'font-family': FONT_FAMILY,
        'font-size': '20', 'fill': '#222222',
    })

    def text(x, y, value, colour='#222222', bold=False, centered=True, font_size=20):
        """Add one line of native SVG text at the given pixel position."""
        node = ET.SubElement(panel, f'{{{namespace}}}text', {
            'x': str(x), 'y': str(y), 'fill': colour,
            'font-weight': 'bold' if bold else 'normal',
            'text-anchor': 'middle' if centered else 'start',
            'font-size': str(font_size),
        })
        node.text = value

    def items(x, y, values, wrap_width):
        """Centre wrapped points, adding one bullet per distinct requirement.

        Content entries are complete statements, not individual display lines:
        wrapping one statement must never create additional bullet points.
        """
        multiple = len(values) > 1
        for value in values:
            for index, chunk in enumerate(wrap(value, width=wrap_width,
                                               break_long_words=False, break_on_hyphens=False)):
                prefix = '• ' if multiple and index == 0 else ''
                text(x, y, prefix + chunk)
                y += 24
            y += 6

    def line(x1, y1, x2, y2, stroke_width=1.2):
        """Draw a gently uneven pencil-like rule, reproducible on every run."""
        dx, dy = x2 - x1, y2 - y1
        length = max(abs(dx), abs(dy))
        nx, ny = -dy / length, dx / length
        # A few small opposing bends resemble a pen stroke while keeping the
        # endpoints aligned. Fixed offsets avoid jitter between regenerations.
        path = f'M {x1},{y1} '
        for index in range(3):
            start, end = index / 3, (index + 1) / 3
            sign = 1 if index % 2 == 0 else -1
            first, second = start + 0.1, end - 0.1
            path += (f'C {x1 + dx * first + nx * 4 * sign},'
                     f'{y1 + dy * first + ny * 4 * sign} '
                     f'{x1 + dx * second - nx * 4 * sign},'
                     f'{y1 + dy * second - ny * 4 * sign} '
                     f'{x1 + dx * end},{y1 + dy * end} ')
        ET.SubElement(panel, f'{{{namespace}}}path', {
            'd': path, 'fill': 'none', 'stroke': '#A09B93',
            'stroke-width': str(stroke_width), 'stroke-linecap': 'round',
        })

    content = PANEL_CONTENT[motif]
    participants = content['participants']
    if len(participants) == 2:
        edges = (112, width * 0.38, width * 0.67)
    else:
        edges = (72, 72 + 628 / 3, 72 + 2 * 628 / 3, 700)
    special_edge = edges[-1]
    special_center = (special_edge + width - 12) / 2
    line(12, top, width - 12, top, stroke_width=2.4)
    for index, edge in enumerate(edges):
        line(edge, top, edge, height - 12, stroke_width=2.4 if index == len(edges) - 1 else 1.2)
    text(special_center, top + 30, 'Special conditions', bold=True)
    line(12, top + 46, special_edge, top + 46)
    for index, unit in enumerate('HGS'):
        text((12 + edges[0]) / 2, top + 72 + index * 32, unit, bold=True, centered=True)
    line(12, top + 150, special_edge, top + 150)
    line(edges[0], top + 194, special_edge, top + 194)
    for index, (role, types, sites) in enumerate(participants):
        center = (edges[index] + edges[index + 1]) / 2
        text(center, top + 30, f'Monolignol {role}', LABEL_COLOURS[role], True)
        for row, unit in enumerate('HGS'):
            text(center, top + 74 + row * 32, '✓' if unit in types else '✗',
                 centered=True, font_size=25)
        text(center, top + 182, 'Required sites', LABEL_COLOURS[role], True)
        items(center, top + 218, sites, wrap_width=20 if len(participants) == 3 else 22)
    items(special_center, top + 65, content['notes'], wrap_width=20 if len(participants) == 3 else 26)
    return ET.tostring(root, encoding='unicode')


def draw_linker(molecule):
    """Return an annotated SVG and eligibility panel without editing the input."""
    molecule = Chem.Mol(molecule)
    rdDepictor.Compute2DCoords(molecule)
    atoms, bonds = annotate_linkers(molecule)

    # Let RDKit fit the canvas to the molecule, including OH labels, instead
    # of leaving empty space around a fixed 900 x 600 rectangle.
    # Native SVG text supports Greek glyphs in the browser's sans-serif font.
    drawer = rdMolDraw2D.MolDraw2DSVG(-1, -1, noFreetype=True)
    options = drawer.drawOptions()
    options.useBWAtomPalette()
    options.bondLineWidth = 2
    options.scalingFactor = 40
    options.padding = 0.03
    options.annotationFontScale = 0.95
    yellow = (1.0, 0.9, 0.3)
    rdMolDraw2D.PrepareAndDrawMolecule(
        drawer, molecule, highlightAtoms=atoms, highlightBonds=bonds,
        highlightAtomColors={index: yellow for index in atoms},
        highlightBondColors={index: yellow for index in bonds},
    )
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText().replace('font-family:sans-serif', f'font-family:{FONT_FAMILY}')
    svg = colour_position_labels(svg, molecule)
    if molecule.HasProp('_drawing_motif'):
        svg = add_information_panel(svg, molecule.GetProp('_drawing_motif'))
    return svg


def draw_overview(drawings):
    """Return a compact overview of all seven structures, without their tables.

    Reuse the exact labeled molecular groups from the individual cards so
    overview chemistry and detailed drawings cannot drift apart.
    """
    namespace = 'http://www.w3.org/2000/svg'
    root = ET.Element(f'{{{namespace}}}svg', {
        'width': '920px', 'height': '1040px', 'viewBox': '0 0 920 1040',
    })
    ET.SubElement(root, f'{{{namespace}}}title').text = 'All seven lignin linker motifs'
    ET.SubElement(root, f'{{{namespace}}}rect', {
        'width': '920', 'height': '1040', 'fill': 'white',
    })
    for index, (motif, content) in enumerate(PANEL_CONTENT.items()):
        width, height = (920 - 36) / 2, 238
        x, y = 12 + (index % 2) * (width + 12), 12 + (index // 2) * 252
        if index == 6:
            # The final trimer gets the full last row rather than two empty tiles.
            x, width, height = 12, 896, 260
        tile = ET.SubElement(root, f'{{{namespace}}}g', {'data-motif': motif})
        lines = wrap(content['title'], width=100 if index == 6 else 48,
                     break_long_words=False, break_on_hyphens=False)
        for line, title in enumerate(lines):
            text = ET.SubElement(tile, f'{{{namespace}}}text', {
                'x': str(x + width / 2), 'y': str(y + 21 + line * 23),
                'text-anchor': 'middle', 'font-family': FONT_FAMILY,
                'font-size': '19', 'font-weight': 'bold', 'fill': '#222222',
            })
            text.text = title
        drawing = ET.fromstring(drawings[motif]).find(f"{{{namespace}}}g[@id='linker-structure']")
        if drawing is None:
            raise ValueError(f'Missing molecular drawing for {motif}.')
        image = ET.SubElement(tile, f'{{{namespace}}}svg', {
            'x': str(x + 4), 'y': str(y + 52), 'width': str(width - 8),
            'height': str(height - 52), 'viewBox': drawing.get('data-viewbox'),
        })
        drawing = deepcopy(drawing)
        drawing.attrib.pop('id')
        image.append(drawing)
    return ET.tostring(root, encoding='unicode')


def draw_all(directory):
    """Regenerate the supplied cards and their shared overview from XYZ inputs."""
    drawings = {}
    outputs = []
    for path in sorted(directory.glob('*.xyz')):
        svg = draw_linker(read_xyz(path))
        motif = ET.fromstring(svg).get('data-motif')
        if motif not in PANEL_CONTENT or motif in drawings:
            raise ValueError(f'Expected one recognized motif per supplied XYZ: {path}.')
        drawings[motif] = svg
        output = directory / 'pics' / path.with_suffix('.svg').name
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(svg, encoding='utf-8')
        outputs.append(output)
    output = directory / 'pics' / 'linkers-overview.svg'
    if set(drawings) != set(PANEL_CONTENT):
        raise ValueError('The overview needs one XYZ example of every supported motif.')
    output.write_text(draw_overview(drawings), encoding='utf-8')
    return outputs + [output]


def main():
    """Draw one XYZ, or regenerate all supplied cards and the overview."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        'xyz', nargs='?', type=Path,
        default=Path(__file__).resolve().with_name('beta-O-4.xyz'),
        help='Input XYZ file (default: beta-O-4.xyz beside this script).',
    )
    parser.add_argument('-o', '--output', type=Path, help='Output SVG filename.')
    parser.add_argument('--all', action='store_true', help='Regenerate all supplied cards and the overview.')
    args = parser.parse_args()
    if args.all:
        if args.output is not None or args.xyz != parser.get_default('xyz'):
            parser.error('--all uses the supplied XYZ files and cannot be combined with a path or --output.')
        try:
            for path in draw_all(Path(__file__).resolve().parent):
                print(f'Wrote {path}')
        except (OSError, ValueError, RuntimeError) as exc:
            parser.exit(1, f'Cannot regenerate linker gallery: {exc}\n')
        return
    output = args.output or args.xyz.parent / 'pics' / args.xyz.with_suffix('.svg').name
    if output.suffix.lower() != '.svg':
        parser.error('The output filename must end in .svg.')
    if output.resolve() == args.xyz.resolve():
        parser.error('The output must differ from the input file.')
    try:
        svg = draw_linker(read_xyz(args.xyz))
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(svg, encoding='utf-8')
    except (OSError, ValueError, RuntimeError) as exc:
        parser.exit(1, f'Cannot draw {args.xyz}: {exc}\n')
    print(f'Wrote {output}')


if __name__ == '__main__':
    main()
