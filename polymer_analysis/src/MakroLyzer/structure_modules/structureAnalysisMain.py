from MakroLyzer.input_handling import readXYZ
from MakroLyzer.input_handling import readLMP
from MakroLyzer.input_handling import readGROMACS
from MakroLyzer.input_handling import estimateFrames
from MakroLyzer.input_handling import subgraphSelection
from MakroLyzer import graphs

from MakroLyzer.structure_modules.analyzer_registry import ANALYZERS_REGISTRATION
from MakroLyzer.structure_modules.backbone_cache import BackboneCache

from tqdm import tqdm


def main(args):
    """
    Perfoms the main analysis of the polymer structure.
    """
    
    # Get the trajectory file path
    #################################################################################################
    if args.get('xyzFile'):
        trajectoryFilePath = args['xyzFile']
        n_frames = estimateFrames.EstimateFrames.estimateFramesXYZ(trajectoryFilePath)
        read = readXYZ.readXYZ
    elif args.get('lmpFile'):
        trajectoryFilePath = args['lmpFile']
        n_frames = estimateFrames.EstimateFrames.estimateFramesLMP(trajectoryFilePath)
        read = readLMP.readLMP
    else:
        trajectoryFilePath, read = readGROMACS.input_reader(args)
        n_frames = estimateFrames.EstimateFrames.estimateFramesGROMACS(trajectoryFilePath)
        
        
    # Get the modulo for reading frames 
    #################################################################################################
    nthStep = args.get('nthStep', 1)
    startStep = args.get('startStep', 0)
    endStep = args.get('endStep')
    
    
    # Get the box size 
    #################################################################################################
    boxSize = args.get('BoxSize', None)
    vib_factor = args.get('vibFactor', None)
        # check if the order parameter is provided
    if args['orderParameter']:
        BoxSize, NoCellsPerDim, MolecularVectorLength = args['orderParameter']
        op_vector_source = args.get('op_vector_source', 'atom')
        if op_vector_source == 'ring':
            op_vector_source = 'ring-center'
        op_ring_cycle_size = args.get('op_ring_size')
        if op_vector_source == 'ring-normal':
            MolecularVectorLength = None
    if not boxSize and args['orderParameter']:
        boxSize = BoxSize[0]
        
            
    # Get selections about static-topology and subgraph selection 
    #################################################################################################
    rebuild_interval = args.get('rebuildTopologyEvery')
    # Preserve explicit Python callers of the old per-frame policy. CLI callers
    # now default to one graph and opt into rebuilding with an interval.
    if rebuild_interval is None and not args.get('staticTopology', True):
        rebuild_interval = 1
    static_topology = rebuild_interval is None
    selection_raw = args.get('subgraphSelection')
    selection_sorted = subgraphSelection.parse_selection_list(selection_raw)
    
    base_graph = None
    selected_nodes = None
    processed_frames = 0
    
    
    # Build analyzers from registry
    #################################################################################################
    analyzers = {}
    analyzer_graph_routes = []
    # prepare context for factories
    # Lifetime analyzer caches are valid only when connectivity stays fixed.
    # With periodic rebuilding, analyzers recompute their topology-dependent
    # selections/backbones so no cache survives a change in connectivity.
    context = {'boxSize': boxSize, 'static_topology': static_topology}
    if args.get('orderParameter'):
        context.update(
            {
                'BoxSize': BoxSize,
                'NoCellsPerDim': NoCellsPerDim,
                'MolecularVectorLength': MolecularVectorLength,
                'op_vector_source': op_vector_source,
                'op_ring_size': op_ring_cycle_size,
            }
        )
    if static_topology and (
        args.get('orderParameter') or args.get('dihedral') or args.get('endToEndDistance')
    ):
        # We only need to cache the backbone if the user wants a static-topology analysis and at least one of the analyzers 
        # that uses the backbone is selected
        context['backbone_cache'] = BackboneCache()

    for key, factory in ANALYZERS_REGISTRATION.items():
        try:
            instance = factory(args, **context)
        except Exception as exc:
            print(f"Analyzer '{key}' failed to initialize: {exc}")
            raise
        if instance is not None:
            analyzers[key] = instance
            analyzer_graph_routes.append((instance, getattr(instance, 'requires_full_graph', False)))
            if hasattr(instance, 'initialize_output'):
                instance.initialize_output()


    # Main Loop
    ##########################################################################################################################################
    for i, xyz_frame in enumerate(tqdm(read(trajectoryFilePath), total=n_frames, desc="Creating something magical", unit="frame", ncols=100)):
        if endStep is not None and i > endStep:
            break
        if i < startStep or (i - startStep) % nthStep != 0:
            continue
         
        # Count only analyzed frames: build at processed indices 0, N, 2N, ... .
        # Between rebuilds, keep connectivity and update every atom's position.
        rebuild = base_graph is None or (
            rebuild_interval is not None and processed_frames % rebuild_interval == 0
        )
        if rebuild:
            boxGraph = graphs.GraphManager(xyz_frame, boxSize=boxSize, vib_factor=vib_factor)
            base_graph = boxGraph
            # Molecule membership can change when bonds are reconstructed.
            selected_nodes = None
        else:
            boxGraph = base_graph
            boxGraph.update_coordinates(xyz_frame, boxSize=boxSize)
        processed_frames += 1

        graph_for_analysis = boxGraph
        if selection_sorted:
            if selected_nodes is None:
                selected_nodes = boxGraph.select_subgraph_nodes(selection_sorted)
            graph_for_analysis = graphs.GraphManager(
                boxGraph.subgraph(selected_nodes), boxSize=boxSize, vib_factor=vib_factor)

        # Run all registered analyzers for this frame. Full-graph analyses must
        # not change the graph passed to analyzers that respect global -sel.
        for analyzer, requires_full_graph in analyzer_graph_routes:
            if requires_full_graph:
                analyzer_graph = boxGraph
            else:
                analyzer_graph = graph_for_analysis
            analyzer.run(analyzer_graph, i)
    ##########################################################################################################################################
    
    
    # Finalize output ('selcetion'-mode) 
    #################################################################################################
    for analyzer_name, analyzer in analyzers.items():
        analyzer.finalize_output()
