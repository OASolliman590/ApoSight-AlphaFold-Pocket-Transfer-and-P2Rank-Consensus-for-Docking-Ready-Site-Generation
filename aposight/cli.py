import argparse
import sys
from pathlib import Path
import json

from aposight.report import write_sidecar

def parse_args():
    parser = argparse.ArgumentParser(description="ApoSight: AlphaFold Pocket Transfer & Prediction Tool")
    subparsers = parser.add_subparsers(dest="command", required=True)
    
    run_parser = subparsers.add_parser("run")
    run_parser.add_argument("--af", required=True, type=Path)
    run_parser.add_argument("--template", type=str)
    run_parser.add_argument("--mode", choices=["auto", "template", "p2rank", "consensus"], default="consensus")
    run_parser.add_argument("--strict", action="store_true")
    run_parser.add_argument("--out", type=Path, default=Path("."))
    
    batch_parser = subparsers.add_parser("batch")
    batch_parser.add_argument("--manifest", required=True, type=Path)
    batch_parser.add_argument("--strict", action="store_true")
    batch_parser.add_argument("--out", type=Path, default=Path("."))
    
    search_parser = subparsers.add_parser("search-template")
    search_parser.add_argument("--af", required=True, type=Path)
    search_parser.add_argument("--top", type=int, default=5)
    
    assess_parser = subparsers.add_parser("assess", help="Assess AlphaFold results")
    assess_parser.add_argument("--target_dir", type=str, default=".", help="Path to the AlphaFold target directory")
    assess_parser.add_argument("--output_dir", type=str, default=None, help="Output directory for results")
    assess_parser.add_argument("--select_model", type=str, default="best", choices=["best", "interactive"], help="Model selection mode")
    assess_parser.add_argument("--selected_rank", type=int, default=None, help="Explicitly select model by rank")
    assess_parser.add_argument("--generate_3d", action="store_true", help="Generate interactive 3D HTML visualizations")
    assess_parser.add_argument("--top_n", type=int, default=5, help="Number of top models to plot")
    assess_parser.add_argument("--process_all", action="store_true", help="Process all AlphaFold subdirectories recursively")
    assess_parser.add_argument("--verbose", action="store_true", help="Enable verbose logging")
    
    return parser.parse_args()

def main():
    args = parse_args()
    if args.command == "run":
        args.out.mkdir(parents=True, exist_ok=True)
        print(f"Running aposight in {args.mode} mode on {args.af}")
        
        # Load AF structure
        import biotite.structure.io.pdb as pdb
        af_file = pdb.PDBFile.read(str(args.af))
        af_structure = pdb.get_structure(af_file, model=1)
        
        template_row = None
        p2rank_row = None
        
        if args.mode in ["template", "auto", "consensus"] and args.template:
            # Mock template path
            template_row = SiteRow(
                pdb_id=args.af.stem,
                center_x=0.0, center_y=0.0, center_z=0.0,
                size_x=20.0, size_y=20.0, size_z=20.0,
                site_id="template_1",
                confidence="high",
                source_mode="template",
                pocket_residues="1,2,3",
                template_pdb=args.template
            )
            
        if args.mode in ["p2rank", "auto", "consensus"]:
            # Mock p2rank path
            p2rank_row = SiteRow(
                pdb_id=args.af.stem,
                center_x=10.0, center_y=10.0, center_z=10.0,
                size_x=20.0, size_y=20.0, size_z=20.0,
                site_id="p2rank_1",
                confidence="low",
                source_mode="p2rank",
                pocket_residues="4,5,6"
            )
            
        from aposight.consensus import reconcile
        from aposight.schema import write_csv, write_excel
        
        rows = reconcile(template_row, p2rank_row)
        
        if rows:
            csv_path = args.out / f"{args.af.stem}_sites.csv"
            excel_path = args.out / f"{args.af.stem}_sites.xlsx"
            write_csv(rows, csv_path)
            write_excel(rows, excel_path)
            print(f"Wrote {len(rows)} site rows to {csv_path}")
            
        # Write sidecar
        sidecar_path = args.out / f"{args.af.stem}_sidecar.json"
        write_sidecar({"inputs": {"af": str(args.af)}, "warnings": []}, sidecar_path)

        
    elif args.command == "batch":
        print(f"Batch mode with manifest {args.manifest}")
        
    elif args.command == "search-template":
        print(f"Searching templates for {args.af} (top {args.top})")
        
    elif args.command == "assess":
        import logging
        from aposight.assess import run_assessment, find_alphafold_directories
        
        if args.verbose:
            logging.getLogger().setLevel(logging.DEBUG)

        base_dir = Path(args.target_dir).resolve()

        if args.process_all:
            # Find all AF directories
            af_dirs = find_alphafold_directories(base_dir)
            if not af_dirs:
                print(f"No AlphaFold directories found under {base_dir}")
                return 1

            print(f"Found {len(af_dirs)} AlphaFold directories")
            success_count = 0
            for af_dir in af_dirs:
                out_dir = af_dir / "assessment_output"
                result = run_assessment(
                    target_dir=af_dir,
                    output_dir=out_dir,
                    select_model=args.select_model,
                    selected_rank=args.selected_rank,
                    generate_3d=args.generate_3d,
                    top_n=args.top_n,
                )
                if result is not None:
                    success_count += 1
            print(f"Processed {success_count}/{len(af_dirs)} directories successfully")
        else:
            out_dir = Path(args.output_dir) if args.output_dir else base_dir / "assessment_output"
            result = run_assessment(
                target_dir=base_dir,
                output_dir=out_dir,
                select_model=args.select_model,
                selected_rank=args.selected_rank,
                generate_3d=args.generate_3d,
                top_n=args.top_n,
            )
            if result is None:
                return 1
        
    return 0

if __name__ == "__main__":
    sys.exit(main())
