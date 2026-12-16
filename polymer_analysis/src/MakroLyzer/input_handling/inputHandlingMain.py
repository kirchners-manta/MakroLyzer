import sys

from MakroLyzer.input_handling import readInput
from MakroLyzer.input_handling import checkInput

def main(args):
    """
    Input reading and checking.
    """    
    
    args = readInput.readCommandLine()
    if args.get('lignin_example') is not None or args.get('lignin_diagrams') is not None:
        return False, False, False, False, args
    analyzer = True
    dynamic_analyzer = True
    modifier = True
    
    try:
        checkInput.checkInput(args)
    except checkInput.FileNotFoundError as e:
        print(e)
        sys.exit(1)
    except checkInput.InvalidFileFormatError as e:
        print(e)
        sys.exit(1)
    except Exception as e:
        print(f"An unexpected error occurred: {e}")
        sys.exit(1)
        
    # Check if args from analyzer_group are called
    analyzer_args = [
        'hydrogenBonds', 'hbondPositions', 'hbBetween', 'anisotropyFactor', 'asphericityParameter',
        'radiusOfGyration', 'spreadRadius', 'NoSubgraphs', 'endToEndDistance', 
        'orderParameter', 'formula', 'Ramachandran', 'dihedral', 'surfaceAtoms',
        'convexHullVolume', 'convexHullSolvent', 'distanceFromCOM', 'dnaAxis'
    ]
    if not any(arg in args and args[arg] is not None for arg in analyzer_args):
        analyzer = False
        
    # Check if args from dynamic_analyzer_group are called
    dynamic_analyzer_args = [
        'MSD', 'RMSD'
    ]
    if not any(arg in args and args[arg] is not None for arg in dynamic_analyzer_args):
        dynamic_analyzer = False
        
    # Check if args from modifier_group are called
    modifier_args = [
        'functionalizePE', 'functionalizePEsurface', 'patternFile', 'saturation', 'subgraph_coords',
        'wrapGraphPrint'
    ]
    if not any(arg in args and args[arg] is not None for arg in modifier_args):
        modifier = False

    # Check if args from builder_group are called
    builder = args.get('lignin') is not None

    if (analyzer or dynamic_analyzer or modifier) and not any(
        args.get(key) is not None
        for key in ('xyzFile', 'lmpFile', 'groFile', 'pdbFile', 'trrFile', 'xtcFile')
    ):
        print('A structure/trajectory input file is required for analysis or modification.')
        sys.exit(1)

    return analyzer, dynamic_analyzer, modifier, builder, args
