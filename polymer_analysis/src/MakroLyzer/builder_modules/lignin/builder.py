from MakroLyzer.builder_modules.BuilderBase import Builder
from MakroLyzer.builder_modules import globalHelpers
from MakroLyzer.builder_modules.lignin import connections
from MakroLyzer.builder_modules.lignin.monomers import LIGNIN_MONOMERS, load_lignin_monomer
from MakroLyzer.builder_modules.lignin.growth import LigninStrand
from MakroLyzer.builder_modules.lignin.plan import matching_atoms
from copy import deepcopy
from dataclasses import asdict

class LigninBuilder(Builder):
    """
    Build explicit strands or search and realize an automatic ensemble.

    Set progress=True to show live stderr status during run(). CLI factories
    enable this automatically; Python callers are quiet by default.

    relaxation='local' enables experimental constrained intermediate UFF for
    explicit plans/recipes; automatic/archive inputs use their geometry settings.
    placement='staged' opts explicit plans into screened trial selection and
    verified relaxed-product reuse. Automatic/archive modes use geometry settings.
    Defaults remain unrestricted global relaxation and full trial evaluation.

    Legacy/native requests return one graph. Automatic and archive inputs return a
    LigninEnsembleResult with independent target-fit and geometry statuses.
    """
    
    # Automatic requests can override this on their replay worker. Explicit
    # plans and legacy callers retain strict convergence by default.
    require_convergence = True

    def __init__(self, recipe_file, output_handler=None, max_iterations=1500,
                 *, report_file=None, topology_only=False, output_dir=None, progress=False, relaxation='global', placement='full'):
        super().__init__(output_handler)
        if isinstance(max_iterations, bool) or not isinstance(max_iterations, int) or max_iterations <= 0:
            raise ValueError("max_iterations must be a positive integer.")
        if relaxation not in ('global', 'local'):
            raise ValueError("relaxation must be 'global' or 'local'.")
        if placement not in ('full', 'staged'):
            raise ValueError("placement must be 'full' or 'staged'.")
        self.placement = placement
        self.relaxation = relaxation
        self.progress = progress
        self.max_iterations = max_iterations
        from MakroLyzer.builder_modules.lignin.input import read_lignin_input
        self.recipe = (deepcopy(recipe_file) if isinstance(recipe_file, dict)
                       else read_lignin_input(recipe_file))
        self.report_file = report_file
        self.topology_only = topology_only
        self.output_dir = output_dir
        
    SUPPORTED_MONOMERS = frozenset(LIGNIN_MONOMERS)
    SUPPORTED_LINKERS = frozenset(connections.LINKAGE_OPERATIONS)

    def load_monomer(self, monomer, monomer_id=0, start_index=0):
        """Load an H, G, or S template with explicit bonds and fresh node data."""
        return load_lignin_monomer(monomer, monomer_id=monomer_id, start_index=start_index)

    def _connect_monomers(self, chain, linker, monomer, *, chain_monomer_id):
        """Dispatch a linkage, returning a new graph without editing inputs.

        ``chain_monomer_id`` identifies the preceding recipe monomer, rather
        than selecting an arbitrary matching atom anywhere in the chain.
        For dibenzodioxocin, ``monomer`` is the (C5 partner, bridge) pair.
        Its reverse direction instead takes the (O4 partner A, new head B) pair.
        For reverse spirodienone, it is the (C1 unit, following O4 partner) pair.
        """
        return connections.apply_linkage(
            chain, linker, monomer, chain_monomer_id=chain_monomer_id,
            max_iterations=self.max_iterations,
        )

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
        """Validate automatic inputs, ensemble archives or explicit plans before geometry."""
        if not isinstance(self.recipe, dict):
            raise ValueError("Recipe must be a dictionary.")

        if self.recipe.get('mode') == 'lignin-ensemble':
            from MakroLyzer.builder_modules.lignin.ensemble import LigninEnsembleResult
            self._saved_ensemble = LigninEnsembleResult.from_dict(self.recipe)
            if not self._saved_ensemble.data['candidates']:
                raise ValueError('The ensemble archive has no complete candidate to build.')
            if type(self.topology_only) is not bool:
                raise ValueError('topology_only must be boolean.')
            return
        if self.recipe.get('mode') in ('lignin-targets', 'lignin-automatic'):
            from MakroLyzer.builder_modules.lignin.ensemble import normalize_request
            self._automatic = normalize_request(self.recipe, self.max_iterations,
                                                 topology_only=self.topology_only)
            return
        if getattr(self, 'topology_only', False):
            raise ValueError('topology_only requires an automatic lignin request.')
        if getattr(self, 'report_file', None) is not None:
            raise ValueError('report_file requires an automatic lignin request.')
        if getattr(self, 'output_dir', None) is not None:
            raise ValueError('output_dir requires an automatic lignin request.')
        if 'mode' in self.recipe or 'schema_version' in self.recipe:
            # Native plans validate actual graph prerequisites and explicit targets,
            # rather than the legacy recipe's adjacent-linker exclusions.
            LigninStrand.from_dict(self.recipe)
            return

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
        """Search automatic inputs or replay saved ensemble/strand plans into 3D.

        Incoming roles and target unit IDs are explicit for every replay step.
        Native plans are checked against the theoretical graph before and after
        relaxation, and retain saved atom IDs, paths and motif metadata.
        """
        if self.recipe.get('mode') == 'lignin-ensemble':
            from MakroLyzer.builder_modules.lignin.ensemble import replay_ensemble
            if not hasattr(self, '_saved_ensemble'):
                self.validate_recipe()
            return replay_ensemble(self, self._saved_ensemble, topology_only=self.topology_only)
        if self.recipe.get('mode') in ('lignin-targets', 'lignin-automatic'):
            from MakroLyzer.builder_modules.lignin.ensemble import build_ensemble
            if not hasattr(self, '_automatic'):
                self.validate_recipe()
            return build_ensemble(self, self._automatic)
        native = 'mode' in self.recipe or 'schema_version' in self.recipe
        if native:
            return self.replay_plan(LigninStrand.from_dict(self.recipe))
        return self._replay_steps((0, self.recipe['monomer'][0]), self._linear_steps())

    def replay_plan(self, strand, *, placement_seed=None, recover_geometry=False):
        """Replay a validated strand, preserving its original atom IDs and plan.

        placement_seed optionally varies interunit bridge torsions for automatic
        geometry retries. The default retains existing explicit-plan placement.
        recover_geometry checks each automatic growth result and retries a
        failed addition from the preceding geometry.
        Returns a graph after chemical-identity checks and the convergence
        policy. Automatic workers may permit iteration-limit results; ensemble
        orchestration still checks their geometry before accepting coordinates.
        """
        steps = [asdict(step) for step in strand.history]
        chain = self._replay_steps(strand.seed, steps, verify=True,
                                   placement_seed=placement_seed, recover_geometry=recover_geometry)
        theoretical = strand.graph
        mapping = matching_atoms(theoretical, chain)
        if self.require_convergence and not chain.graph['uff_optimization']['converged']:
            raise RuntimeError(
                'Lignin plan replay did not converge; the saved theoretical plan is unchanged.'
            )
        for node, actual in mapping.items():
            theoretical.nodes[node].update(
                (key, chain.nodes[actual][key]) for key in ('x', 'y', 'z')
            )
        theoretical.graph['uff_optimization'] = deepcopy(chain.graph['uff_optimization'])
        theoretical.graph['lignin_plan'] = strand.to_dict()
        theoretical.graph['lignin_replay'] = {'topology_verified': True}
        return theoretical

    def _linear_steps(self):
        """Adapt legacy entries into explicit targets and ordered incoming IDs.

        Composite entry counts differ from actual monomer counts. Reverse
        spirodienone consumes its following ether entry as part of one complete
        operation, so a partially closed core never reaches relaxation.
        """
        active_id, next_id, index = 0, 1, 0
        while index < len(self.recipe['linker']):
            linker = self.recipe['linker'][index]
            choice = self.recipe['monomer'][index + 1]
            consumed = 1
            if linker == 'spirodienone-1-beta':
                kinds = (choice, self.recipe['monomer'][index + 2])
                consumed = 2
            elif linker in {'dibenzodioxocin-5-5/4-O-beta', 'dibenzodioxocin-4-O-beta/5-5'}:
                kinds = tuple(choice)
            else:
                kinds = (choice,)
            incoming = tuple(zip(range(next_id, next_id + len(kinds)), kinds))
            yield {'linker': linker, 'target_id': active_id, 'incoming': incoming}
            active_id = next_id + len(kinds) - 1
            next_id += len(kinds)
            index += consumed

    def _replay_steps(self, seed, steps, *, verify=False, placement_seed=None, recover_geometry=False):
        """Build normalized operations using existing placement and UFF logic.

        Native replay additionally checks each complete product before UFF and
        checks chemistry again after relaxation. Legacy calls retain their
        existing single-graph return and energy-selection behavior.
        """
        import numpy as np
        from MakroLyzer.builder_modules.lignin.geometry import validate_geometry
        from MakroLyzer.builder_modules.lignin.progress import current_progress, report
        progress = current_progress()
        # Legacy recipes yield steps lazily; retain them before counting units.
        steps = list(steps)
        total_units = 1 + sum(len(step['incoming']) for step in steps)
        if progress is not None:
            progress.begin_growth(total_units)
        placed_units = 1
        rng = np.random.default_rng(placement_seed) if placement_seed is not None else None
        globalHelpers.optimization_stage('seed')
        chain = self.load_monomer(seed[1], monomer_id=seed[0])
        check = LigninStrand(seed[1], monomer_id=seed[0]) if verify else None
        for count, step in enumerate(steps):
            if progress is not None:
                progress.growth_step(count + 1, len(steps), placed_units, len(step['incoming']))
            if check is not None:
                # The operation is the same on retry. Only its coordinates
                # change, so advance the theoretical plan exactly once.
                check.add(step['linker'], tuple(kind for _, kind in step['incoming']),
                          target_id=step['target_id'], start_branch=step['start_branch'])
            if recover_geometry:
                chain = self._checked_addition(chain, step, count, check, rng)
            else:
                chain = self._replay_addition(chain, step, count, check, rng)
            placed_units += len(step['incoming'])
            if progress is not None:
                progress.end_step(placed_units)

        if not steps:
            chain = globalHelpers.optimize_structure(chain, max_iterations=self.max_iterations)
            if verify:
                matching_atoms(check.graph, chain)
            return chain

        # Keep the existing final relaxation retry. Native plans prefer a
        # converged geometry, then lower energy; legacy selection is unchanged.
        report('Final UFF relaxation')
        if progress is not None:
            progress.activity = 'Final relaxation'
        globalHelpers.optimization_stage('final')
        if recover_geometry:
            try:
                relaxed = globalHelpers.optimize_structure(chain, max_iterations=self.max_iterations)
                quality = validate_geometry(relaxed, require_final=False)
                if not quality['valid']:
                    raise ValueError('; '.join(quality['reasons']))
            except (RuntimeError, ValueError) as error:
                # The complete pre-final graph passed the final growth check.
                # A new UFF call uses the next noise seed in the attempt trace.
                report(f'Final geometry rejected ({error}). Retrying from the checked full strand')
                relaxed = globalHelpers.optimize_structure(chain, max_iterations=self.max_iterations)
                matching_atoms(check.graph, relaxed)
                return relaxed
        else:
            relaxed = globalHelpers.optimize_structure(chain, max_iterations=self.max_iterations)
        if verify:
            matching_atoms(check.graph, relaxed)
        previous = chain.graph['uff_optimization']
        latest = relaxed.graph['uff_optimization']
        if not self.require_convergence:
            # Use the actual unrestricted final pass, rather than a guarded
            # intermediate proposal whose status is deliberately nonconverged.
            return relaxed
        # A constrained intermediate minimum cannot replace an unrestricted
        # final pass, even if its reported energy is lower or it converged first.
        if previous.get('scope') == 'local':
            return relaxed
        if verify and latest['converged'] != previous['converged']:
            return relaxed if latest['converged'] else chain
        return relaxed if latest['final_energy'] < previous['final_energy'] else chain

    def _checked_addition(self, chain, step, count, check, rng):
        """Return a checked growth result or stop after one retry from chain."""
        import numpy as np
        from MakroLyzer.builder_modules.lignin.geometry import validate_geometry
        from MakroLyzer.builder_modules.lignin.progress import report

        # Connectors and UFF return new graphs. Keep the last accepted prefix
        # until an entire product passes; neither failed trial can replace it.
        for attempt in range(2):
            try:
                grown = self._replay_addition(chain, step, count, check, rng)
                quality = validate_geometry(grown, require_final=False)
                if quality['valid']:
                    return grown
                raise ValueError('; '.join(quality['reasons']))
            except (RuntimeError, ValueError) as error:
                reason = f'Growth step {count + 1} ({step["linker"]}, target unit {step["target_id"]}): {error}'
                if attempt:
                    raise RuntimeError(f'{reason} Retry from checked prefix failed.') from error
                report(f'{reason} Retrying from the checked prefix')
                # Try the other torsion policy. Cyclic placements keep their
                # bonds intact and still get new UFF noise on each rerun.
                rng = np.random.default_rng(count) if rng is None else None

    def _replay_addition(self, chain, step, count, check, rng):
        """Place one operation on a prefix and return its UFF-relaxed product."""
        from contextlib import nullcontext
        from MakroLyzer.builder_modules.lignin.geometry import vary_incoming_torsions
        from MakroLyzer.builder_modules.lignin.placement import placement_evaluation, use_relaxed_placement
        from MakroLyzer.builder_modules.lignin.relaxation import LocalRegion

        incoming, next_atom = [], max(chain) + 1
        for identity, kind in step['incoming']:
            graph = self.load_monomer(kind, monomer_id=identity, start_index=next_atom)
            incoming.append(graph)
            next_atom = max(graph) + 1
        incoming_ids = [identity for identity, _ in step['incoming']]
        monomer = incoming[0] if len(incoming) == 1 else tuple(incoming)
        # Placement trials and growth each select their actual local region.
        scope = (globalHelpers.optimization_region(LocalRegion(chain, step['target_id'], incoming_ids))
                 if getattr(self, 'relaxation', 'global') == 'local' else nullcontext())
        with scope, placement_evaluation(getattr(self, 'placement', 'full')):
            globalHelpers.optimization_stage('placement', count)
            grown = self._connect_monomers(chain, step['linker'], monomer,
                                           chain_monomer_id=step['target_id'])
            grown = use_relaxed_placement(grown)
            if check is not None:
                matching_atoms(check.graph, grown)
            if rng is not None:
                vary_incoming_torsions(grown, incoming_ids, rng)
            globalHelpers.optimization_stage('relaxation', count)
            grown = globalHelpers.optimize_structure(grown, max_iterations=self.max_iterations)
            if check is not None:
                matching_atoms(check.graph, grown)
        return grown

    def render_output(self, data):
        """Write the built lignin graph as XYZ and return the output path."""
        from MakroLyzer.builder_modules.lignin.progress import report
        report('Writing structures and reports')
        from MakroLyzer.builder_modules.lignin.ensemble import LigninEnsembleResult
        if isinstance(data, LigninEnsembleResult):
            if self.output_dir is not None:
                from pathlib import Path
                return data.write_run(
                    self.output_dir,
                    xyz_name=Path(self.output_handler.file_path).name if self.output_handler else 'lignin.xyz',
                    archive_name=Path(self.report_file).name if self.report_file else 'ensemble.json')
            return data.render(self.output_handler, report_file=self.report_file)
        if self.output_handler is None:
            return None
        header = f"{data.number_of_nodes()}\nLignin structure"
        return self.output_handler.write_output(header, data)
    

    def run(self):
        """Return a graph for explicit recipes, or a structured automatic result.

        Automatic reports can also be requested without coordinate output by
        passing report_file. Ordinary Builder.run() output behavior is preserved.
        """
        from contextlib import nullcontext
        from MakroLyzer.builder_modules.lignin.progress import BuildProgress, report
        # Scope the observer and heartbeat around output as well as construction.
        scope = BuildProgress().active() if self.progress else nullcontext()
        with scope:
            report('Validating input')
            try:
                result = super().run()
                if self.output_handler is None and (self.report_file is not None or self.output_dir is not None):
                    from MakroLyzer.builder_modules.lignin.ensemble import LigninEnsembleResult
                    if isinstance(result, LigninEnsembleResult):
                        self.render_output(result)
            except Exception as error:
                report(f'Build failed: {error}')
                raise
            report(f'Finished: {getattr(result, "status", "structure built")}')
            return result
