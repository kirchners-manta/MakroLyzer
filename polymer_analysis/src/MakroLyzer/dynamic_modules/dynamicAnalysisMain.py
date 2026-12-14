from MakroLyzer.input_handling import readXYZ
from MakroLyzer.input_handling import readLMP
from MakroLyzer.input_handling import readGROMACS
from MakroLyzer.input_handling import estimateFrames
from MakroLyzer.input_handling import subgraphSelection
from MakroLyzer import graphs

from MakroLyzer.dynamic_modules.analyzer_registry import ANALYZERS_REGISTRATION
from MakroLyzer.structure_modules.backbone_cache import BackboneCache

from tqdm import tqdm


def main(args):
    """
    Perfoms the main analysis of the polymer structure.
    """
    
    # Get the box size 
    #################################################################################################
    boxSize = args.get('BoxSize', None)
    vib_factor = args.get('vibFactor', None)
        
    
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
        
    reader_kwargs = {'unwrap': True}
    if args.get('xyzFile') or args.get('lmpFile'):
        reader_kwargs['box_size'] = boxSize        
        
    # Time specific information 
    #################################################################################################
    nthStep = args.get('nthStep', 1)
    startStep = args.get('startStep', 0)
    endStep = args.get('endStep')

    timestep = args.get('timestep')
    if timestep is None:
        timestep = 1
    timestep = timestep * nthStep
    time = 0
            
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
    context = {'boxSize': boxSize, 'static_topology': static_topology, 'timestep': timestep}
    if static_topology and (
        args.get('MSD') or args.get('RMSD')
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
    for i, xyz_frame in enumerate(tqdm(read(trajectoryFilePath, **reader_kwargs), total=n_frames, desc="Creating something magical", unit="frame", ncols=100)):
        if endStep is not None and i > endStep:
            break
        if i < startStep or (i - startStep) % nthStep != 0:
            continue
        
        # update time
        time += timestep
         
        # Count only analyzed frames: build at processed indices 0, N, 2N, ... .
        # Between rebuilds, keep connectivity and update every atom's position.
        rebuild = base_graph is None or (
            rebuild_interval is not None and processed_frames % rebuild_interval == 0
        )
        if rebuild:
            boxGraph = graphs.GraphManager(xyz_frame, boxSize=boxSize, vib_factor=vib_factor, preserve_coords=True)
            base_graph = boxGraph
            # Molecule membership can change when bonds are reconstructed.
            selected_nodes = None
        else:
            boxGraph = base_graph
            boxGraph.update_coordinates_preserved(xyz_frame)
        processed_frames += 1

        graph_for_analysis = boxGraph
        if selection_sorted:
            if selected_nodes is None:
                selected_nodes = boxGraph.select_subgraph_nodes(selection_sorted)
            graph_for_analysis = graphs.GraphManager(
                boxGraph.subgraph(selected_nodes), boxSize=boxSize, vib_factor=vib_factor, preserve_coords=True)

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
        analyzer.finalize()
        analyzer.finalize_output()
