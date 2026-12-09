"""Coordinate-free strand and ensemble measurements shared by fitting/reporting.

Masses use explicit product formulas and the project's average atomic masses.
Branching density is an operational graph descriptor: cyclic unit regions are
contracted before counting extra arms; whole-branch lengths use saved paths.
"""

from collections import Counter
from math import fsum

import networkx as nx

from MakroLyzer.dictionaries import dictMass
from MakroLyzer.builder_modules.lignin.connections import LINKAGE_OPERATIONS
from MakroLyzer.builder_modules.lignin.monomers import LIGNIN_MONOMERS


MOTIFS = tuple(dict.fromkeys(op.motif for op in LINKAGE_OPERATIONS.values()))
DESCRIPTOR_UNITS = {
    'composition': 'fraction', 'motif_ratios': 'fraction',
    'branching_density': 'extra arms / 100 monomer units',
    'mean_branch_size': 'monomer units', 'molar_mass': 'g/mol',
    'Mn': 'g/mol', 'Mw': 'g/mol', 'dispersity': 'dimensionless',
}


def _fractions(counts):
    """Return fractions over all categories, or null when no instances exist."""
    total = sum(counts.values())
    return {key: value / total if total else None for key, value in counts.items()}


def describe_strand(strand):
    """Return JSON-compatible formula, mass, composition, motif and branch data.

    Input is a LigninStrand, including one restored from a validated native plan.
    Counts reflect its current product, not the number of historical additions.
    This reads an isolated graph snapshot and never places or optimizes atoms.
    """
    from MakroLyzer.builder_modules.lignin.growth import LigninStrand

    if not isinstance(strand, LigninStrand):
        raise ValueError('Expected a LigninStrand.')
    graph = strand.graph
    formula = dict(sorted(Counter(data['element'] for _, data in graph.nodes(data=True)).items()))
    masses = dictMass()
    mass = fsum(count * masses[element] for element, count in formula.items())
    composition = dict.fromkeys(LIGNIN_MONOMERS, 0)
    composition.update(Counter(strand.monomers.values()))
    motifs = dict.fromkeys(MOTIFS, 0)
    motifs.update(Counter(motif.name for motif in strand.motifs))

    # Multiple atom bonds between the same two units describe one adjacency.
    units = nx.Graph()
    units.add_nodes_from(strand.monomers)
    for left, right in graph.edges:
        a, b = graph.nodes[left]['monomer_id'], graph.nodes[right]['monomer_id']
        if a != b:
            units.add_edge(a, b)
    bridges = tuple(nx.bridges(units))
    cyclic = units.copy()
    cyclic.remove_edges_from(bridges)
    regions = {unit: region for region, members in enumerate(nx.connected_components(cyclic))
               for unit in members}
    forest = nx.Graph()
    forest.add_nodes_from(regions.values())
    forest.add_edges_from((regions[a], regions[b]) for a, b in bridges)
    extra_arms = sum(max(degree - 2, 0) for _, degree in forest.degree())
    sizes = [len(members) for members in strand.whole_branches.values()]
    count = len(strand.monomers)
    return {
        'strand_id': strand.strand_id, 'total_units': count,
        'units': dict(DESCRIPTOR_UNITS),
        'formula': formula, 'molar_mass': mass,
        'composition_counts': composition, 'composition': _fractions(composition),
        'motif_counts': motifs, 'motif_ratios': _fractions(motifs),
        'extra_arms': extra_arms, 'branching_density': 100 * extra_arms / count,
        'whole_branch_sizes': sizes,
        'mean_branch_size': fsum(sizes) / len(sizes) if sizes else None,
    }


def describe_ensemble(strands):
    """Measure distinct strands, each represented once, and pool their counts.

    Strand IDs must be unique; atom and monomer IDs are local to each strand.
    Mn and Mw are in g/mol, dispersity is dimensionless. Branch density pools
    extra arms/units, while mean branch size pools whole primary side branches.
    """
    strands = tuple(strands)
    if not strands:
        raise ValueError('An ensemble needs at least one strand.')
    records = [describe_strand(strand) for strand in strands]
    if len({record['strand_id'] for record in records}) != len(records):
        raise ValueError('Ensemble strand_id values must be unique.')
    counts = {}
    for name in ('formula', 'composition_counts', 'motif_counts'):
        pooled = Counter()
        for record in records:
            pooled.update(record[name])
        counts[name] = dict(sorted(pooled.items()))
    units = sum(record['total_units'] for record in records)
    arms = sum(record['extra_arms'] for record in records)
    sizes = [size for record in records for size in record['whole_branch_sizes']]
    masses = [record['molar_mass'] for record in records]
    total_mass = fsum(masses)
    mn = total_mass / len(records)
    mw = fsum(mass * mass for mass in masses) / total_mass
    return {
        'strands': records, 'total_units': units, 'strand_count': len(records),
        'units': dict(DESCRIPTOR_UNITS),
        **counts, 'composition': _fractions(counts['composition_counts']),
        'motif_ratios': _fractions(counts['motif_counts']),
        'extra_arms': arms, 'branching_density': 100 * arms / units,
        'whole_branch_sizes': sizes,
        'mean_branch_size': fsum(sizes) / len(sizes) if sizes else None,
        'Mn': mn, 'Mw': mw, 'dispersity': mw / mn,
    }
