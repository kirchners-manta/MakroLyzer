"""Complete lignin operations shared by theoretical growth and 3D building.

Directional names specify participant roles, not separate motif categories.
Chemical prerequisites and bond edits stay in the existing linker modules.
"""

from copy import deepcopy
from dataclasses import dataclass
from types import MappingProxyType
from typing import Callable, Tuple

import networkx as nx

from MakroLyzer.builder_modules.globalHelpers import molecule_from_graph
from .beta_O_4 import connect_4_O_beta, connect_beta_O_4
from .biphenyl_ether_5_O_4 import connect_biphenyl_ether_4_O_5, connect_biphenyl_ether_5_O_4
from .diarylpropane_diol_beta_1 import connect_diarylpropane_diol_1_beta, connect_diarylpropane_diol_beta_1
from .dibenzodioxocin_5_5_4_O_beta import connect_dibenzodioxocin_4_O_beta_5_5, connect_dibenzodioxocin_5_5_4_O_beta
from .phenylcoumaran_beta_5 import connect_phenylcoumaran_5_beta, connect_phenylcoumaran_beta_5
from .resinol_beta_beta import connect_resinol_beta_beta
from .spirodienone_beta_1 import connect_spirodienone_1_beta, connect_spirodienone_beta_1


@dataclass(frozen=True)
class LinkageOperation:
    """Describe one directional operation and its ordered chemical providers.

    incoming_roles counts actual new units, including both units of a composite
    addition. relaxes_placement identifies connectors accepting a UFF iteration
    limit for geometric trials; theoretical application always skips those trials.
    chain_sites names the participating sites on the existing unit, not an
    independent eligibility rule. Query the actual chemistry before using them.
    """

    motif: str
    chain_role: str
    incoming_roles: Tuple[str, ...]
    connector: Callable
    relaxes_placement: bool = False
    chain_sites: Tuple[str, ...] = ()


# Keep roles and dispatch together. Eligibility will use these actual providers
# and the linker's chemical checks, rather than preceding recipe positions.
LINKAGE_OPERATIONS = MappingProxyType({
    'beta-O-4': LinkageOperation(
        'beta-O-4', 'phenol', ('beta',), connect_beta_O_4, chain_sites=('O_4',),
    ),
    '4-O-beta': LinkageOperation(
        'beta-O-4', 'beta', ('phenol',), connect_4_O_beta, chain_sites=('C_b',),
    ),
    'phenylcoumaran-beta-5': LinkageOperation(
        'phenylcoumaran-beta-5', 'phenol', ('beta',), connect_phenylcoumaran_beta_5,
        chain_sites=('C_5', 'O_4'),
    ),
    'phenylcoumaran-5-beta': LinkageOperation(
        'phenylcoumaran-beta-5', 'beta', ('phenol',), connect_phenylcoumaran_5_beta,
        chain_sites=('C_a', 'C_b'),
    ),
    'resinol-beta-beta': LinkageOperation(
        'resinol-beta-beta', 'beta_gamma', ('beta_gamma',), connect_resinol_beta_beta, True,
        chain_sites=('C_a', 'C_b', 'O_g'),
    ),
    'biphenyl-ether-5-O-4': LinkageOperation(
        'biphenyl-ether-5-O-4', 'phenol', ('aryl',), connect_biphenyl_ether_5_O_4,
        chain_sites=('O_4',),
    ),
    'biphenyl-ether-4-O-5': LinkageOperation(
        'biphenyl-ether-5-O-4', 'aryl', ('phenol',), connect_biphenyl_ether_4_O_5,
        chain_sites=('C_5',),
    ),
    '1,2-diarylpropane-1,3-diol-beta-1': LinkageOperation(
        '1,2-diarylpropane-1,3-diol-beta-1', 'ring', ('beta',), connect_diarylpropane_diol_beta_1,
        chain_sites=('C_1',),
    ),
    '1,2-diarylpropane-1,3-diol-1-beta': LinkageOperation(
        '1,2-diarylpropane-1,3-diol-beta-1', 'beta', ('ring',), connect_diarylpropane_diol_1_beta,
        chain_sites=('C_b',),
    ),
    'spirodienone-beta-1': LinkageOperation(
        'spirodienone-beta-1', 'precursor', ('beta',), connect_spirodienone_beta_1, True,
        chain_sites=('C_1', 'O_a'),
    ),
    'spirodienone-1-beta': LinkageOperation(
        'spirodienone-beta-1', 'beta', ('precursor', 'phenol_partner'), connect_spirodienone_1_beta, True,
        chain_sites=('C_a', 'C_b'),
    ),
    'dibenzodioxocin-5-5/4-O-beta': LinkageOperation(
        'dibenzodioxocin-5-5/4-O-beta', 'phenol', ('phenol_partner', 'beta_bridge'),
        connect_dibenzodioxocin_5_5_4_O_beta, True,
        chain_sites=('C_5', 'O_4'),
    ),
    'dibenzodioxocin-4-O-beta/5-5': LinkageOperation(
        'dibenzodioxocin-5-5/4-O-beta', 'beta_bridge', ('phenol_partner', 'phenol_head'),
        connect_dibenzodioxocin_4_O_beta_5_5, True,
        chain_sites=('C_a', 'C_b'),
    ),
})


def apply_linkage(chain, linker, incoming, *, chain_monomer_id,
                     place=True, max_iterations=1500):
    """Return a complete product on private copies for one directional linker.

    chain is the current strand; chain_monomer_id selects the existing unit.
    incoming is one template graph, or an ordered pair for composite additions
    as described by LINKAGE_OPERATIONS. Atom and monomer IDs must be disjoint.

    With place=False, discard coordinates and obsolete UFF diagnostics on private
    copies, apply all chemical edits and interunit bonds, and validate the final
    closed-shell molecule without placement or optimization. Nested metadata is
    copied too so separate growth proposals cannot modify each other.
    """
    if not isinstance(linker, str) or linker not in LINKAGE_OPERATIONS:
        raise ValueError(f"Unsupported linker: {linker!r}.")
    if not isinstance(place, bool):
        raise ValueError("place must be a boolean.")
    operation = LINKAGE_OPERATIONS[linker]
    graphs = (incoming,) if isinstance(incoming, nx.Graph) else incoming
    if (not isinstance(graphs, (tuple, list))
            or len(graphs) != len(operation.incoming_roles)
            or any(not isinstance(graph, nx.Graph) for graph in graphs)):
        raise ValueError(f"{linker!r} requires {len(operation.incoming_roles)} incoming monomer graph(s).")

    # Validate identities for every linker, including the oldest connectors
    # that previously checked atom IDs but not repeated monomer identities.
    atom_ids = set(chain)
    monomer_ids = {data['monomer_id'] for _, data in chain.nodes(data=True)}
    for graph in graphs:
        identities = {data['monomer_id'] for _, data in graph.nodes(data=True)}
        if len(identities) != 1:
            raise ValueError("Each incoming graph must contain exactly one monomer.")
        if atom_ids.intersection(graph):
            raise ValueError("Chain and incoming graphs must have disjoint node IDs.")
        if monomer_ids.intersection(identities):
            raise ValueError("Incoming monomers must have distinct, new monomer IDs.")
        atom_ids.update(graph)
        monomer_ids.update(identities)

    participants = [deepcopy(graph) for graph in (chain, *graphs)]
    if not place:
        # A theoretical graph must not retain old, misleading coordinates or
        # imply that a previous UFF result describes the newly edited molecule.
        for graph in participants:
            graph.graph.pop('uff_optimization', None)
            for _, data in graph.nodes(data=True):
                for key in ('x', 'y', 'z'):
                    data.pop(key, None)
    options = {'place': place}
    if operation.relaxes_placement:
        options['max_iterations'] = max_iterations
    result = operation.connector(*participants, chain_monomer_id, **options)
    # Sanitization is shared with the optimizer, but requires no coordinates
    # or UFF parameters. Preserve the graph's explicit reference bond orders.
    molecule_from_graph(result)
    return result
