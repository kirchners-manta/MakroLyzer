from MakroLyzer.builder_modules.BuilderBase import Builder
from MakroLyzer.builder_modules import globalHelpers, ligninConnectionLogic
from MakroLyzer.builder_modules.template_io import load_template_graph
from pathlib import Path

class LigninBuilder(Builder):
    """
    Builds a lignin strand corresponding to the users given sequence of monomers and likages.
    Inherits from Builder.
    """
    
    def __init__(self, recipe_file, output_handler=None, max_iterations=1500):
        super().__init__(output_handler)
        if isinstance(max_iterations, bool) or not isinstance(max_iterations, int) or max_iterations <= 0:
            raise ValueError("max_iterations must be a positive integer.")
        self.max_iterations = max_iterations
        self.recipe = globalHelpers.read_recipe(recipe_file) # globally for all builders
        
    SUPPORTED_MONOMERS = frozenset({'H', 'G', 'S'})
    SUPPORTED_LINKERS = frozenset({
        'beta-O-4', 'phenylcoumaran-beta-5', 'resinol-beta-beta', '4-O-beta',
        'phenylcoumaran-5-beta',
        'biphenyl-ether-4-O-5',
        '1,2-diarylpropane-1,3-diol-1-beta',
        'spirodienone-1-beta',
        'dibenzodioxocin-5-5/4-O-beta',
        'dibenzodioxocin-4-O-beta/5-5',
        'biphenyl-ether-5-O-4', 'spirodienone-beta-1', '1,2-diarylpropane-1,3-diol-beta-1',
    })

    def load_monomer(self, monomer, monomer_id=0, start_index=0):
        """Load an H, G, or S template with explicit bonds and fresh node data."""
        if not isinstance(monomer, str) or monomer not in self.SUPPORTED_MONOMERS:
            raise ValueError(f"Unsupported monomer: {monomer!r}.")
        directory = Path(__file__).resolve().parent / 'buildingBlocks' / 'lignin'
        return load_template_graph(
            directory / f'{monomer}-topo.xyz', directory / 'bonding-info.txt',
            monomer_type=monomer, monomer_id=monomer_id, start_index=start_index,
            allowed_elements={'C', 'H', 'O'}, skip_missing_bonds=True,
        )

    def _connect_monomers(self, chain, linker, monomer, *, chain_monomer_id):
        """Dispatch a linkage, returning a new graph without editing inputs.

        ``chain_monomer_id`` identifies the preceding recipe monomer, rather
        than selecting an arbitrary matching atom anywhere in the chain.
        For dibenzodioxocin, ``monomer`` is the (C5 partner, bridge) pair.
        Its reverse direction instead takes the (O4 partner A, new head B) pair.
        For reverse spirodienone, it is the (C1 unit, following O4 partner) pair.
        """
        if linker == 'dibenzodioxocin-5-5/4-O-beta':
            return ligninConnectionLogic.connect_dibenzodioxocin_5_5_4_O_beta(
                chain, monomer[0], monomer[1], chain_monomer_id,
                max_iterations=self.max_iterations,
            )
        elif linker == 'dibenzodioxocin-4-O-beta/5-5':
            return ligninConnectionLogic.connect_dibenzodioxocin_4_O_beta_5_5(
                chain, monomer[0], monomer[1], chain_monomer_id,
                max_iterations=self.max_iterations,
            )
        elif linker == '4-O-beta':
            return ligninConnectionLogic.connect_4_O_beta(chain, monomer, chain_monomer_id)
        elif linker == 'biphenyl-ether-5-O-4':
            return ligninConnectionLogic.connect_biphenyl_ether_5_O_4(chain, monomer, chain_monomer_id)
        elif linker == 'biphenyl-ether-4-O-5':
            return ligninConnectionLogic.connect_biphenyl_ether_4_O_5(chain, monomer, chain_monomer_id)
        elif linker == 'beta-O-4':
            return ligninConnectionLogic.connect_beta_O_4(chain, monomer, chain_monomer_id)
        elif linker == 'phenylcoumaran-beta-5':
            return ligninConnectionLogic.connect_phenylcoumaran_beta_5(chain, monomer, chain_monomer_id)
        elif linker == 'phenylcoumaran-5-beta':
            return ligninConnectionLogic.connect_phenylcoumaran_5_beta(chain, monomer, chain_monomer_id)
        elif linker == 'resinol-beta-beta':
            return ligninConnectionLogic.connect_resinol_beta_beta(
                chain, monomer, chain_monomer_id, max_iterations=self.max_iterations,
            )
        elif linker == '1,2-diarylpropane-1,3-diol-beta-1':
            return ligninConnectionLogic.connect_diarylpropane_diol_beta_1(
                chain, monomer, chain_monomer_id,
            )
        elif linker == '1,2-diarylpropane-1,3-diol-1-beta':
            return ligninConnectionLogic.connect_diarylpropane_diol_1_beta(
                chain, monomer, chain_monomer_id,
            )
        elif linker == 'spirodienone-beta-1':
            return ligninConnectionLogic.connect_spirodienone_beta_1(
                chain, monomer, chain_monomer_id, max_iterations=self.max_iterations,
            )
        elif linker == 'spirodienone-1-beta':
            return ligninConnectionLogic.connect_spirodienone_1_beta(
                chain, monomer[0], monomer[1], chain_monomer_id,
                max_iterations=self.max_iterations,
            )
        else:
            raise NotImplementedError(f"Linkage {linker!r} is not implemented yet.")

    @staticmethod
    def _forbidden_linker_pairs():
        """Return forbidden ordered pairs of consecutive linkers.

        The first linker uses a site on the incoming middle monomer; the
        next linker must not reuse that site when extending the chain.
        These rules apply to all monomer types and are not a complete
        chemical compatibility check.
        """
        return {
            # Reverse dibenzodioxocin uses the existing beta side; its new
            # head retains beta but consumes both C5 and phenolic O4.
            ('beta-O-4', 'dibenzodioxocin-4-O-beta/5-5'): 'beta position of the shared monomer is already occupied',
            ('phenylcoumaran-beta-5', 'dibenzodioxocin-4-O-beta/5-5'): 'beta position of the shared monomer is already occupied',
            ('resinol-beta-beta', 'dibenzodioxocin-4-O-beta/5-5'): 'beta position of the shared monomer is already occupied',
            ('spirodienone-beta-1', 'dibenzodioxocin-4-O-beta/5-5'): 'beta position of the shared monomer is already occupied',
            ('1,2-diarylpropane-1,3-diol-beta-1', 'dibenzodioxocin-4-O-beta/5-5'): 'beta position of the shared monomer is already occupied',
            ('dibenzodioxocin-5-5/4-O-beta', 'dibenzodioxocin-4-O-beta/5-5'): 'beta position of the shared monomer is already occupied',
            ('1,2-diarylpropane-1,3-diol-1-beta', 'dibenzodioxocin-4-O-beta/5-5'): 'side chain of the shared monomer has been removed',
            ('dibenzodioxocin-4-O-beta/5-5', 'beta-O-4'): 'O-4 position of the shared monomer is already occupied',
            ('dibenzodioxocin-4-O-beta/5-5', 'phenylcoumaran-beta-5'): '5 and O-4 positions of the shared monomer are already occupied',
            ('dibenzodioxocin-4-O-beta/5-5', 'biphenyl-ether-5-O-4'): 'O-4 position of the shared monomer is already occupied',
            ('dibenzodioxocin-4-O-beta/5-5', 'biphenyl-ether-4-O-5'): '5 position of the shared monomer is already occupied',
            ('dibenzodioxocin-4-O-beta/5-5', 'dibenzodioxocin-5-5/4-O-beta'): '5 and O-4 positions of the shared monomer are already occupied',
            # Reverse spirodienone needs the active unit's free beta side.
            ('beta-O-4', 'spirodienone-1-beta'): 'beta position of the shared monomer is already occupied',
            ('phenylcoumaran-beta-5', 'spirodienone-1-beta'): 'beta position of the shared monomer is already occupied',
            ('resinol-beta-beta', 'spirodienone-1-beta'): 'beta position of the shared monomer is already occupied',
            ('spirodienone-beta-1', 'spirodienone-1-beta'): 'beta position of the shared monomer is already occupied',
            ('1,2-diarylpropane-1,3-diol-beta-1', 'spirodienone-1-beta'): 'beta position of the shared monomer is already occupied',
            ('dibenzodioxocin-5-5/4-O-beta', 'spirodienone-1-beta'): 'beta position of the shared monomer is already occupied',
            ('1,2-diarylpropane-1,3-diol-1-beta', 'spirodienone-1-beta'): 'side chain of the shared monomer has been removed',
            # Reverse diol consumes the existing beta site; its incoming
            # ring loses its whole tail, so later tail reactions are invalid.
            ('beta-O-4', '1,2-diarylpropane-1,3-diol-1-beta'): 'beta position of the shared monomer is already occupied',
            ('phenylcoumaran-beta-5', '1,2-diarylpropane-1,3-diol-1-beta'): 'beta position of the shared monomer is already occupied',
            ('resinol-beta-beta', '1,2-diarylpropane-1,3-diol-1-beta'): 'beta position of the shared monomer is already occupied',
            ('spirodienone-beta-1', '1,2-diarylpropane-1,3-diol-1-beta'): 'beta position of the shared monomer is already occupied',
            ('1,2-diarylpropane-1,3-diol-beta-1', '1,2-diarylpropane-1,3-diol-1-beta'): 'beta position of the shared monomer is already occupied',
            ('dibenzodioxocin-5-5/4-O-beta', '1,2-diarylpropane-1,3-diol-1-beta'): 'beta position of the shared monomer is already occupied',
            ('1,2-diarylpropane-1,3-diol-1-beta', '1,2-diarylpropane-1,3-diol-1-beta'): 'side chain of the shared monomer has been removed',
            ('1,2-diarylpropane-1,3-diol-1-beta', '4-O-beta'): 'side chain of the shared monomer has been removed',
            ('1,2-diarylpropane-1,3-diol-1-beta', 'resinol-beta-beta'): 'side chain of the shared monomer has been removed',
            ('1,2-diarylpropane-1,3-diol-1-beta', 'phenylcoumaran-5-beta'): 'side chain of the shared monomer has been removed',
            # Reverse diaryl ether consumes chain C5 and incoming O4.
            ('biphenyl-ether-5-O-4', 'biphenyl-ether-4-O-5'): '5 position of the shared monomer is already occupied',
            ('phenylcoumaran-5-beta', 'biphenyl-ether-4-O-5'): '5 position of the shared monomer is already occupied',
            ('biphenyl-ether-4-O-5', 'beta-O-4'): 'O-4 position of the shared monomer is already occupied',
            ('biphenyl-ether-4-O-5', 'phenylcoumaran-beta-5'): 'O-4 position of the shared monomer is already occupied',
            ('biphenyl-ether-4-O-5', 'biphenyl-ether-5-O-4'): 'O-4 position of the shared monomer is already occupied',
            ('biphenyl-ether-4-O-5', 'dibenzodioxocin-5-5/4-O-beta'): 'O-4 position of the shared monomer is already occupied',
            ('4-O-beta', 'dibenzodioxocin-5-5/4-O-beta'): 'O-4 position of the shared monomer is already occupied',
            ('biphenyl-ether-5-O-4', 'dibenzodioxocin-5-5/4-O-beta'): '5 position of the shared monomer is already occupied',
            ('dibenzodioxocin-5-5/4-O-beta', '4-O-beta'): 'beta position of the shared monomer is already occupied',
            ('dibenzodioxocin-5-5/4-O-beta', 'resinol-beta-beta'): 'beta position of the shared monomer is already occupied',
            ('beta-O-4', '4-O-beta'): 'beta position of the shared monomer is already occupied',
            ('4-O-beta', 'biphenyl-ether-5-O-4'): 'O-4 position of the shared monomer is already occupied',
            ('biphenyl-ether-5-O-4', 'phenylcoumaran-beta-5'): '5 position of the shared monomer is already occupied',
            ('4-O-beta', 'beta-O-4'): 'O-4 position of the shared monomer is already occupied',
            ('4-O-beta', 'phenylcoumaran-beta-5'): 'O-4 position of the shared monomer is already occupied',
            ('phenylcoumaran-beta-5', '4-O-beta'): 'beta position of the shared monomer is already occupied',
            ('phenylcoumaran-beta-5', 'resinol-beta-beta'): 'beta position of the shared monomer is already occupied',
            ('beta-O-4', 'resinol-beta-beta'): 'beta position of the shared monomer is already occupied',
            ('resinol-beta-beta', '4-O-beta'): 'beta position of the shared monomer is already occupied',
            ('spirodienone-beta-1', 'resinol-beta-beta'): 'beta position of the shared monomer is already occupied',
            ('spirodienone-beta-1', '4-O-beta'): 'beta position of the shared monomer is already occupied',
            ('1,2-diarylpropane-1,3-diol-beta-1', 'resinol-beta-beta'): 'beta position of the shared monomer is already occupied',
            ('1,2-diarylpropane-1,3-diol-beta-1', '4-O-beta'): 'beta position of the shared monomer is already occupied',
            # Reverse phenylcoumaran uses the existing unit's beta side; its
            # incoming unit consumes C5 and O4 while retaining its beta side.
            ('beta-O-4', 'phenylcoumaran-5-beta'): 'beta position of the shared monomer is already occupied',
            ('phenylcoumaran-beta-5', 'phenylcoumaran-5-beta'): 'beta position of the shared monomer is already occupied',
            ('resinol-beta-beta', 'phenylcoumaran-5-beta'): 'beta position of the shared monomer is already occupied',
            ('spirodienone-beta-1', 'phenylcoumaran-5-beta'): 'beta position of the shared monomer is already occupied',
            ('1,2-diarylpropane-1,3-diol-beta-1', 'phenylcoumaran-5-beta'): 'beta position of the shared monomer is already occupied',
            ('dibenzodioxocin-5-5/4-O-beta', 'phenylcoumaran-5-beta'): 'beta position of the shared monomer is already occupied',
            ('phenylcoumaran-5-beta', 'beta-O-4'): 'O-4 position of the shared monomer is already occupied',
            ('phenylcoumaran-5-beta', 'phenylcoumaran-beta-5'): '5 and O-4 positions of the shared monomer are already occupied',
            ('phenylcoumaran-5-beta', 'biphenyl-ether-5-O-4'): 'O-4 position of the shared monomer is already occupied',
            ('phenylcoumaran-5-beta', 'dibenzodioxocin-5-5/4-O-beta'): '5 and O-4 positions of the shared monomer are already occupied',
        }

    @staticmethod
    def _forbidden_monomer_linkages():
        """Map ordered (existing monomer, linker) triples to reasons.

        Rules are directional: add the reverse triple separately if needed.
        Each monomer value is an explicit H, G, or S; no wildcards are used.
        """
        return {
            ('S', 'phenylcoumaran-beta-5'): 'S does not have a free 5 position',
            ('S', 'biphenyl-ether-4-O-5'): 'S does not have a free 5 position',
        }
        
    def validate_recipe(self):
        """Validate a linear recipe, raising ValueError for invalid input."""
        if not isinstance(self.recipe, dict):
            raise ValueError("Recipe must be a dictionary.")

        for key in ('monomer', 'linker'):
            if key not in self.recipe:
                raise ValueError(f"Recipe is missing required field '{key}'.")
            if not isinstance(self.recipe[key], list):
                raise ValueError(f"Recipe field '{key}' must be a list.")

        monomers = self.recipe['monomer']
        linkers = self.recipe['linker']
        if not monomers:
            raise ValueError("Recipe must contain at least one monomer.")
        if len(monomers) != len(linkers) + 1:
            raise ValueError(
                "A linear recipe requires exactly one fewer linker than monomers "
                f"(got {len(monomers)} monomers and {len(linkers)} linkers)."
            )

        for i, linker in enumerate(linkers):
            if not isinstance(linker, str) or linker not in self.SUPPORTED_LINKERS:
                raise ValueError(f"Unsupported linker at index {i}: {linker!r}.")

        # Both dibenzodioxocin directions add two units in one recipe step.
        # Their incoming roles differ; the second choice becomes the new head.
        dibenzodioxocin = 'dibenzodioxocin-5-5/4-O-beta'
        reverse_dibenzodioxocin = 'dibenzodioxocin-4-O-beta/5-5'
        active_types = []
        for i, value in enumerate(monomers):
            composite = i > 0 and linkers[i - 1] in {dibenzodioxocin, reverse_dibenzodioxocin}
            if composite:
                if not isinstance(value, list) or len(value) != 2:
                    roles = ('[O4 partner A, new head B]' if linkers[i - 1] == reverse_dibenzodioxocin
                             else '[C5 partner, alpha/beta bridge]')
                    raise ValueError(
                        "Dibenzodioxocin requires two incoming monomers "
                        f"{roles}."
                    )
                choices = value
            else:
                choices = [value]
            for choice in choices:
                if not isinstance(choice, str) or choice not in self.SUPPORTED_MONOMERS:
                    raise ValueError(f"Unsupported monomer at index {i}: {choice!r}.")
            if composite and linkers[i - 1] == dibenzodioxocin and (active_types[-1] == 'S' or value[0] == 'S'):
                raise ValueError("Dibenzodioxocin requires H/G at both C5 sites; S has no free C5-H.")
            if composite and linkers[i - 1] == reverse_dibenzodioxocin and 'S' in value:
                raise ValueError("Reverse dibenzodioxocin requires incoming H/G at both C5 sites; S has no free C5-H.")
            active_types.append(choices[-1])

        forbidden = self._forbidden_monomer_linkages()
        for i, linker in enumerate(linkers):
            # The user's reverse core followed by 4-O-beta describes one
            # complete trimer. Require both entries before construction.
            if linker == 'spirodienone-1-beta' and (
                    i + 1 >= len(linkers) or linkers[i + 1] != '4-O-beta'):
                raise ValueError(
                    f"Reverse spirodienone at linker index {i} requires an immediately "
                    "following '4-O-beta' linkage to complete its beta-ether partner."
                )
            # The preceding beta ether creates the middle unit's alpha OH.
            # Completing spirodienone adds one unit to this existing dimer;
            # the two linker entries together describe the three-unit motif.
            if linker == 'spirodienone-beta-1' and (i == 0 or linkers[i - 1] != 'beta-O-4'):
                raise ValueError(
                    f"Spirodienone at linker index {i} requires a preceding "
                    "'beta-O-4' linkage and its free alpha OH."
                )
            diol = '1,2-diarylpropane-1,3-diol-beta-1'
            # These directions attach through the selected ring, leaving its
            # tail isolated. Other predecessors attach through the tail (or
            # a cycle), so discarding it would remove existing lignin units.
            if linker == diol and i > 0 and linkers[i - 1] not in {
                '4-O-beta', 'biphenyl-ether-5-O-4', 'phenylcoumaran-5-beta',
                'biphenyl-ether-4-O-5',
                'dibenzodioxocin-4-O-beta/5-5',
            }:
                if linkers[i - 1] == '1,2-diarylpropane-1,3-diol-1-beta':
                    raise ValueError(
                        f"Diarylpropane diol at linker index {i}: tail removal "
                        "requires a side chain, but the preceding reverse diol removed it."
                    )
                raise ValueError(
                    f"Diarylpropane diol at linker index {i}: tail removal "
                    "would delete other lignin units or break a cyclic motif."
                )
            # Both directions require a free C5-H on the incoming ring.
            if linker in {'biphenyl-ether-5-O-4', 'phenylcoumaran-5-beta'} and active_types[i + 1] == 'S':
                raise ValueError(
                    f"{linker} at linker index {i} requires incoming H or G; "
                    "S has no free 5 position."
                )
            combination = (active_types[i], linker)
            if combination in forbidden:
                raise ValueError(
                    f"Forbidden monomer linkage at linker index {i}: "
                    f"{combination!r}. {forbidden[combination]}"
                )

        forbidden = self._forbidden_linker_pairs()
        for i, combination in enumerate(zip(linkers, linkers[1:])):
            if combination in forbidden:
                raise ValueError(
                    f"Forbidden combination at linker indices {i} and {i + 1} "
                    f"(shared monomer index {i + 1}): "
                    f"{combination!r}. {forbidden[combination]}"
                )
        
    def build_structure(self):
        """
        1) Load first monomer and call it chain
        2) For each linker and incoming-monomer entry:
            - load one monomer, or the dibenzodioxocin pair
            - reverse spirodienone consumes its following 4-O-beta step too
            - connect to the active monomer via the linker
            - energy optimization        
        """
        
        chain = self.load_monomer(self.recipe["monomer"][0])
        active_id, next_id = 0, 1
        i = 0
        while i < len(self.recipe["linker"]):
            linker = self.recipe['linker'][i]
            consumed_steps = 1
            choice = self.recipe["monomer"][i + 1]
            if linker == 'spirodienone-1-beta':
                # Prepare and close both entries together, so no incomplete
                # core reaches UFF and the alpha oxygen is created only once.
                first = self.load_monomer(choice, monomer_id=next_id, start_index=max(chain) + 1)
                second = self.load_monomer(self.recipe['monomer'][i + 2],
                                          monomer_id=next_id + 1, start_index=max(first) + 1)
                incoming, added_count, consumed_steps = (first, second), 2, 2
            elif linker in {'dibenzodioxocin-5-5/4-O-beta', 'dibenzodioxocin-4-O-beta/5-5'}:
                first = self.load_monomer(choice[0], monomer_id=next_id, start_index=max(chain) + 1)
                second = self.load_monomer(choice[1], monomer_id=next_id + 1, start_index=max(first) + 1)
                incoming, added_count = (first, second), 2
            else:
                incoming = self.load_monomer(choice, monomer_id=next_id, start_index=max(chain) + 1)
                added_count = 1
            chain = self._connect_monomers(chain, linker, incoming, chain_monomer_id=active_id)
            # Growth continues on the last added unit. Identity counts actual
            # units, independently of recipe-step index or paired steps.
            active_id = next_id + added_count - 1
            next_id += added_count
            chain = globalHelpers.optimize_structure(chain, max_iterations=self.max_iterations)
            i += consumed_steps

        # If only one monomer is given, optimize it
        if not self.recipe["linker"]:
            return globalHelpers.optimize_structure(chain, max_iterations=self.max_iterations)

        # Retry relaxation of the completed structure, retaining the previous
        # geometry if the new run (which adds small coordinate noise) is worse.
        previous_energy = chain.graph['uff_optimization']['final_energy']
        relaxed = globalHelpers.optimize_structure(chain, max_iterations=self.max_iterations)
        if relaxed.graph['uff_optimization']['final_energy'] < previous_energy:
            return relaxed
        
        return chain
    
    def render_output(self, data):
        """Write the built lignin graph as XYZ and return the output path."""
        if self.output_handler is None:
            return None
        header = f"{data.number_of_nodes()}\nLignin structure"
        return self.output_handler.write_output(header, data)
    
