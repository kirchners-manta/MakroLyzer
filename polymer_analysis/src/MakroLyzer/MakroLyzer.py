import sys
from pathlib import Path

from MakroLyzer.input_handling import inputHandlingMain
from MakroLyzer.builder_modules import BuilderMain
from MakroLyzer.structure_modules import structureAnalysisMain
from MakroLyzer.dynamic_modules import dynamicAnalysisMain
from MakroLyzer.modify_modules import structureModificationMain

def main():
    """
    Main function to run the MakroLyzer program.
    """
    # Get command line arguments and xyz data
    analyzer, dynamic_analyzer, modifier, builder, args = inputHandlingMain.main(sys.argv)
        
    try:
        if args.get('output_dir') is not None and (analyzer or dynamic_analyzer or modifier):
            output_dir = Path(args['output_dir']).expanduser()
            output_dir.mkdir(parents=True, exist_ok=True)
            args['output_dir'] = output_dir

        if args.get('lignin_example') is not None:
            from MakroLyzer.builder_modules.lignin.input import write_example
            path = write_example(args['lignin_example'])
            print(f'Created {path}. Edit it, then run MakroLyzer -buildLignin {path}.')
            return
        if args.get('lignin_diagrams') is not None:
            from MakroLyzer.builder_modules.lignin.schematics import write_saved_schematics
            paths = write_saved_schematics(args['lignin_diagrams'], args.get('lignin_output_dir'))
            print(f'Created {len(paths)} strand diagrams (SVG) in {paths[0].parent}')
            return
        if builder:
            results = BuilderMain.main(args)
            for result in results.values():
                if getattr(result, 'status', None) is not None and result.data['outputs']['report']:
                    # Automatic CLI archives live one level below the readable report.
                    print(f"Lignin output: {Path(result.data['outputs']['report']).parent.parent}")
            # Automatic failures have already saved their plans/diagnostics.
            # Signal failure to shell workflows without losing those reports.
            if any(getattr(result, 'status', None) in ('search_exhausted', 'geometry_failed')
                   for result in results.values()):
                print('Automatic lignin construction failed; see report.md in the run folder.')
                sys.exit(1)

        # Call the structure analysis of the polymer structure
        if analyzer:
            structureAnalysisMain.main(args)
            
        # Call the dynamic analysis
        if dynamic_analyzer:
            dynamicAnalysisMain.main(args)

        # Call the modify modules 
        if modifier:
            structureModificationMain.main(args)
            
    except Exception as exc:
        print(f"{exc.__class__.__name__}: {exc}")
        sys.exit(1)
    
if __name__ == "__main__":
    main()
