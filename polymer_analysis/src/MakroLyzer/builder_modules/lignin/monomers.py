"""Load labeled H/G/S monolignol templates for lignin growth and replay."""

from pathlib import Path

from MakroLyzer.builder_modules.template_io import load_template_graph


LIGNIN_MONOMERS = ('H', 'G', 'S')


def load_lignin_monomer(monomer, monomer_id=0, start_index=0, *, coordinates=True):
    """Return a fresh H/G/S template for either coordinate or theoretical growth.

    monomer_id identifies the unit; start_index allocates its atom IDs. The
    stored template is validated normally. With coordinates=False, discard its
    reference positions so subsequent chemistry cannot accidentally use them.
    """
    if not isinstance(monomer, str) or monomer not in LIGNIN_MONOMERS:
        raise ValueError(f"Unsupported monomer: {monomer!r}.")
    directory = Path(__file__).resolve().parent / 'templates'
    graph = load_template_graph(
        directory / f'{monomer}-topo.xyz', directory / 'bonding-info.txt',
        monomer_type=monomer, monomer_id=monomer_id, start_index=start_index,
        allowed_elements={'C', 'H', 'O'}, skip_missing_bonds=True,
    )
    if not coordinates:
        for _, data in graph.nodes(data=True):
            for key in ('x', 'y', 'z'):
                data.pop(key)
    return graph


