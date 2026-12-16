"""Draw lignin units and motif-colored connections without molecular relaxation."""

from pathlib import Path

import networkx as nx
import numpy as np

from MakroLyzer.builder_modules.lignin.statistics import MOTIFS


# Fixed colors keep the same motif recognizable across strands and runs.
COLORS = {'beta-O-4': '#8e63b6', 'phenylcoumaran-beta-5': '#009e83',
          'resinol-beta-beta': '#e69f00', 'biphenyl-ether-5-O-4': '#377eb8',
          '1,2-diarylpropane-1,3-diol-beta-1': '#d55e00',
          'spirodienone-beta-1': '#cc79a7', 'dibenzodioxocin-5-5/4-O-beta': '#777777'}


def unit_graph(strand):
    """Return unit origins and adjacencies colored by final motif membership.

    Parallel atom bonds within a motif become one unit connection. Composite
    motifs retain their actual unit adjacencies (including cycles), rather than
    connecting every participant to every other participant. Absorbed precursor
    motifs are absent because the strand stores final motif ownership.
    """
    atoms = strand.graph
    graph = nx.Graph()
    graph.add_nodes_from((identity, {'origin': kind}) for identity, kind in strand.monomers.items())
    for motif in strand.motifs:
        for left, right in motif.interunit_bonds:
            a, b = atoms.nodes[left]['monomer_id'], atoms.nodes[right]['monomer_id']
            if a != b:
                if not graph.has_edge(a, b):
                    graph.add_edge(a, b, motifs=set())
                graph.edges[a, b]['motifs'].add(motif.name)
    return graph


def draw_unit_schematic(strand, path):
    """Save a unit schematic as SVG and return its path without changing strand.

    path names the SVG. A seeded spring layout represents connectivity only;
    it is not a projection of 3D coordinates. Circles show H/G/S origin, and the
    legend describes final canonical motifs. Distances carry no physical units.
    """
    from matplotlib import rc_context
    from matplotlib.figure import Figure
    from matplotlib.lines import Line2D
    from matplotlib.patches import Circle, FancyArrowPatch
    from matplotlib.font_manager import FontProperties
    from matplotlib.textpath import TextPath

    graph = unit_graph(strand)
    # A modest repulsion keeps long strands compact instead of spreading them
    # over a large canvas. The fixed seed keeps each topology reproducible.
    positions = nx.spring_layout(graph, seed=0, k=0.25, iterations=350)
    points = np.array(list(positions.values()))
    if len(points) > 1:
        distances = np.linalg.norm(points[:, None] - points[None, :], axis=2)
        distances[np.diag_indices_from(distances)] = np.inf
        # Ignore the single closest pair when scaling a large strand: one tight
        # cyclic region should not enlarge the whole diagram and shrink its legend.
        nearest = np.min(distances, axis=1)
        points /= np.percentile(nearest, 10) if len(points) > 10 else nearest.min()
    positions = dict(zip(graph, points))
    extent = np.ptp(points, axis=0) if len(points) else np.ones(2)
    # Keep exported pages manageable; font sizes are physical SVG points and
    # do not shrink as the graph's coordinate extent grows.
    width = min(16, max(7, float(extent[0]) * .4 + 2))
    height = min(14, max(5, float(extent[1]) * .4 + 2))
    figure = Figure(figsize=(width, height + 1.4))
    axes = figure.add_axes((.04, .18, .92, .78))
    present = {name for _, _, attrs in graph.edges(data=True) for name in attrs['motifs']}
    for a, b, attrs in graph.edges(data=True):
        names = sorted(attrs['motifs'])
        for index, name in enumerate(names):
            # Shared adjacencies with different motif ownership use parallel
            # arcs; repeated atom bonds in the same motif remain one line.
            curve = 0 if len(names) == 1 else (index - (len(names) - 1) / 2) * .2
            edge = FancyArrowPatch(positions[a], positions[b], arrowstyle='-',
                                   connectionstyle=f'arc3,rad={curve}', linewidth=4,
                                   color=COLORS[name], zorder=1)
            edge.set_gid(f'connection-{a}-{b}-{name}')
            axes.add_patch(edge)
    # Scale circles with the plotted extent so labels fit even when a large
    # topology is compressed onto the bounded SVG canvas.
    radius = max(.28, .10 * max((extent[0] + 1.2) / width, (extent[1] + 1.2) / height))
    axes.set_aspect('equal')
    axes.set_xlim(points[:, 0].min() - radius * 2, points[:, 0].max() + radius * 2)
    axes.set_ylim(points[:, 1].min() - radius * 2, points[:, 1].max() + radius * 2)
    axes.apply_aspect()
    # Measure the actual bold glyph instead of relying on nominal font size:
    # H, G and S have different glyph widths. Fit each to 90% of the diameter.
    center = axes.transData.transform((0, 0))
    edge = axes.transData.transform((radius, 0))
    diameter_points = 2 * np.linalg.norm(edge - center) * 72 / figure.dpi
    bold = FontProperties(weight='bold')
    for identity, attrs in graph.nodes(data=True):
        x, y = positions[identity]
        circle = Circle((x, y), radius, facecolor='white', edgecolor='#35314e', linewidth=2, zorder=2)
        circle.set_gid(f'unit-{identity}-{attrs["origin"]}')
        axes.add_patch(circle)
        bounds = TextPath((0, 0), attrs['origin'], size=1, prop=bold).get_extents()
        font_size = .9 * diameter_points / max(bounds.width, bounds.height)
        axes.text(x, y, attrs['origin'], ha='center', va='center', fontsize=font_size,
                  fontweight='bold', color='#35314e', zorder=3)
    axes.axis('off')
    handles = [Line2D([], [], color=COLORS[name], linewidth=4, label=name)
               for name in MOTIFS if name in present]
    if handles:
        figure.legend(handles=handles, loc='lower center', ncol=2, fontsize=12,
                      frameon=False, bbox_to_anchor=(.5, .015))
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with rc_context({'svg.fonttype': 'none'}):
        figure.savefig(path, format='svg', facecolor='white')
    figure.clear()
    return path


def write_saved_schematics(source, output_dir=None):
    """Draw a native strand plan, selected ensemble, or history directory.

    No search or UFF runs. For an ensemble, use the selected candidate, or the
    same best theoretical candidate as the normal report after geometry failure.
    output_dir is a run directory; images go in its structure-vis subdirectory.
    By default use the existing run beside construction-histories. Existing
    SVG files receive numbered suffixes; source histories are never changed.
    """
    from MakroLyzer.builder_modules.lignin.input import read_lignin_input
    from MakroLyzer.builder_modules.lignin.growth import LigninStrand
    from MakroLyzer.builder_modules.lignin.ensemble import LigninEnsembleResult
    from MakroLyzer.builder_modules.lignin.output import _reported_candidate

    source = Path(source)
    files = sorted(source.glob('strand*.json')) if source.is_dir() else [source]
    if not files:
        raise ValueError('History directory contains no strand*.json plans; supply an ensemble archive instead.')
    strands = []
    for file in files:
        data = read_lignin_input(file)
        if data.get('mode') == 'lignin-plan':
            strands.append(LigninStrand.from_dict(data))
        elif data.get('mode') == 'lignin-ensemble' and len(files) == 1:
            candidate = _reported_candidate(LigninEnsembleResult.from_dict(data).data)
            if candidate is None:
                raise ValueError('Ensemble has no complete candidate to draw.')
            strands.extend(LigninStrand.from_dict(plan) for plan in candidate['plans'])
        else:
            raise ValueError('Diagrams require saved native strand plans or an ensemble archive.')
    if len({s.strand_id for s in strands}) != len(strands):
        raise ValueError('History directory contains duplicate strand IDs.')
    base = source if source.is_dir() else source.parent
    if base.name == 'construction-histories':
        base = base.parent
    folder = (Path(output_dir) if output_dir is not None else base) / 'structure-vis'
    paths = []
    for strand in strands:
        path = folder / f'strand_{strand.strand_id}_units.svg'
        number = 1
        while path.exists():
            path = folder / f'strand_{strand.strand_id}_units_{number}.svg'
            number += 1
        paths.append(draw_unit_schematic(strand, path))
    return paths
