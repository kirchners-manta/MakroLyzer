"""
Lignin connectors, with topology and placement kept in each linker module.

The builder imports connectors here; linker-specific hooks live beside
their connector. Shared atom and geometry utilities remain in lignin.helpers.

Atom IDs use origin_name, such as chain_C5, monomer_Ca or monomerA_Cb.
Coordinate vectors add a _position suffix and are measured in angstroms.
Helpers used on either participant use role origins (beta, phenol or unit).
Template labels such as 'C_a' retain their existing spelling in the graphs.
"""

from .beta_O_4 import (
    connect_4_O_beta,
    connect_beta_O_4,
)
from .phenylcoumaran_beta_5 import (
    connect_phenylcoumaran_5_beta,
    connect_phenylcoumaran_beta_5,
)
from .resinol_beta_beta import (
    connect_resinol_beta_beta,
)
from .spirodienone_beta_1 import (
    connect_spirodienone_1_beta,
    connect_spirodienone_beta_1,
)
from .diarylpropane_diol_beta_1 import (
    connect_diarylpropane_diol_1_beta,
    connect_diarylpropane_diol_beta_1,
)
from .biphenyl_ether_5_O_4 import (
    connect_biphenyl_ether_4_O_5,
    connect_biphenyl_ether_5_O_4,
)
from .dibenzodioxocin_5_5_4_O_beta import (
    connect_dibenzodioxocin_4_O_beta_5_5,
    connect_dibenzodioxocin_5_5_4_O_beta,
)
from .operations import LINKAGE_OPERATIONS, apply_linkage

__all__ = [
    'LINKAGE_OPERATIONS',
    'apply_linkage',
    'connect_4_O_beta',
    'connect_beta_O_4',
    'connect_phenylcoumaran_5_beta',
    'connect_phenylcoumaran_beta_5',
    'connect_resinol_beta_beta',
    'connect_spirodienone_beta_1',
    'connect_spirodienone_1_beta',
    'connect_diarylpropane_diol_beta_1',
    'connect_diarylpropane_diol_1_beta',
    'connect_biphenyl_ether_5_O_4',
    'connect_biphenyl_ether_4_O_5',
    'connect_dibenzodioxocin_5_5_4_O_beta',
    'connect_dibenzodioxocin_4_O_beta_5_5',
]
