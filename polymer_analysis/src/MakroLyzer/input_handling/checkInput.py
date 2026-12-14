import os

class FileNotFoundError(Exception):
    """Exception raised when a file is not found."""
    pass

class InvalidFileFormatError(Exception):
    """Exception raised when a file format is invalid."""
    pass

class EmptyFileError(Exception):
    """Exception raised when a file is empty."""
    pass

def checkInput(args):
    """
    Check the input arguments and validate the file paths.
    
    Args:
        args (dict): Dictionary containing the input arguments.
        
    Raises:
        FileNotFoundError: If the specified file is not found.
        InvalidFileFormatError: If the file format is invalid.
    """
    
    # Frame indices refer to saved frames, with an inclusive end boundary.
    start_step = args.get('startStep', 0)
    end_step = args.get('endStep')
    nth_step = args.get('nthStep', 1)
    if start_step < 0:
        raise ValueError('--startStep must be >= 0 (frames are zero-based).')
    if end_step is not None:
        if end_step < 0:
            raise ValueError('--endStep must be >= 0, or omitted for the last frame.')
        if end_step < start_step:
            raise ValueError('--endStep must be >= --startStep.')
    if nth_step < 1:
        raise ValueError('--nthStep must be >= 1.')

    # A rebuild interval counts analyzed frames, so zero cannot advance it.
    rebuild_interval = args.get('rebuildTopologyEvery')
    if rebuild_interval is not None and (
        isinstance(rebuild_interval, bool) or not isinstance(rebuild_interval, int)
        or rebuild_interval < 1
    ):
        raise ValueError('--rebuild-topology-every must be a positive integer.')

    # XYZ/LAMMPS readers do not provide the residue identities needed for pairing.
    if args.get('dna_strands') is not None and args.get('dnaAxis') is None:
        raise ValueError('--dna-strands requires --dnaAxis.')
    if args.get('dnaAxis') is not None and not any(
        args.get(key) for key in ('groFile', 'pdbFile', 'trrFile', 'xtcFile')
    ):
        raise ValueError('--dnaAxis requires GRO/PDB input or TRR/XTC with a topology.')

    #---XYZ---#
    # Check if the XYZ file exists
    if args['xyzFile'] is not None:
        xyzFilePath = args['xyzFile']
        if not os.path.isfile(xyzFilePath):
            raise FileNotFoundError(f"XYZ file '{xyzFilePath}' not found.")

        # Check if the file format is valid
        if not xyzFilePath.endswith('.xyz'):
            raise InvalidFileFormatError(f"Invalid file format for '{xyzFilePath}'. Expected .xyz file.")

        # Check if the file is empty
        if os.path.getsize(xyzFilePath) == 0:
            raise EmptyFileError(f"File '{xyzFilePath}' is empty.")
        
    #---LAMMPS---#
    if args['lmpFile'] is not None:
        lmpFilePath = args['lmpFile']
        if not os.path.isfile(lmpFilePath):
            raise FileNotFoundError(f"LAMMPS file '{lmpFilePath}' not found.")

        # Check if the file format is valid
        if not lmpFilePath.endswith('.lmp') and not lmpFilePath.endswith('.lammpstrj'):
            raise InvalidFileFormatError(f"Invalid file format for '{lmpFilePath}'. Expected .lmp or .lammpstrj file.")

        # Check if the file is empty
        if os.path.getsize(lmpFilePath) == 0:
            raise EmptyFileError(f"File '{lmpFilePath}' is empty.")
        
    
    # GROMACS trajectories need atom identities from a separate topology.
    binary_trajectory = args.get('trrFile') or args.get('xtcFile')
    if binary_trajectory and not args.get('topologyFile'):
        raise ValueError('TRR/XTC input requires -tpr/--topology (TPR, GRO, or PDB).')
    if args.get('topologyFile') and not binary_trajectory:
        raise ValueError('-tpr/--topology requires a TRR or XTC trajectory.')
    for key, extensions in (
        ('groFile', ('.gro',)), ('pdbFile', ('.pdb',)),
        ('trrFile', ('.trr',)), ('xtcFile', ('.xtc',)),
        ('topologyFile', ('.tpr', '.gro', '.pdb')),
    ):
        path = args.get(key)
        if path is None:
            continue
        if not os.path.isfile(path):
            raise FileNotFoundError(f"Input file '{path}' not found.")
        if not str(path).lower().endswith(extensions):
            raise InvalidFileFormatError(
                f"Invalid file format for '{path}'. Expected {' or '.join(extensions)} file."
            )
        if os.path.getsize(path) == 0:
            raise EmptyFileError(f"File '{path}' is empty.")

    #---Repeating Units---#
    if args['patternFile'] is not None:
        # Check if the pattern file exists
        patternPath = args['patternFile']
        if not os.path.isfile(patternPath):
            raise FileNotFoundError(f"Pattern file '{patternPath}' not found.")

        # Check if the file format is valid
        if not patternPath.endswith('.txt'):
            raise InvalidFileFormatError(f"Invalid file format for '{patternPath}'. Expected .txt file.")

        # Check if the file is empty
        if os.path.getsize(patternPath) == 0:
            raise EmptyFileError(f"File '{patternPath}' is empty.")

    #---Wrap Graph Print---#
    if args.get('wrapGraphPrint') is not None and args.get('BoxSize') is None:
        raise ValueError("'-wrap/--wrapGraphPrint' requires '-bs/--BoxSize'.")
        
    
