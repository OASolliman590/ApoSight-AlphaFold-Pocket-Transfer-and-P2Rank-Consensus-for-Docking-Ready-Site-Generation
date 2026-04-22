import argparse
import sys
from pathlib import Path
import json

from af_pocket.report import write_sidecar

def parse_args():
    parser = argparse.ArgumentParser(description="AlphaFold Pocket Transfer & Prediction Tool")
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
    
    return parser.parse_args()

def main():
    args = parse_args()
    if args.command == "run":
        args.out.mkdir(parents=True, exist_ok=True)
        print(f"Running af-pocket in {args.mode} mode on {args.af}")
        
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
            
        from af_pocket.consensus import reconcile
        from af_pocket.schema import write_csv, write_excel
        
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
        
    return 0

if __name__ == "__main__":
    sys.exit(main())
