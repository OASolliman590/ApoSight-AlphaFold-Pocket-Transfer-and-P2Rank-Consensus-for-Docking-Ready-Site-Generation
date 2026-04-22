import csv
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import List, Optional

import pandas as pd


@dataclass
class SiteRow:
    pdb_id: str
    center_x: float
    center_y: float
    center_z: float
    size_x: float
    size_y: float
    size_z: float
    site_id: str
    confidence: str
    source_mode: str
    pocket_residues: str
    mean_plddt: Optional[float] = None
    selected_ligand: str = ""
    protein_display_name: str = ""
    template_pdb: str = ""

    def to_dict(self) -> dict:
        d = asdict(self)
        for k in ["center_x", "center_y", "center_z", "size_x", "size_y", "size_z", "mean_plddt"]:
            if d[k] is not None:
                d[k] = round(d[k], 3)
        return d

def write_csv(rows: List[SiteRow], out_path: Path):
    if not rows:
        return
    fieldnames = list(rows[0].to_dict().keys())
    with open(out_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row.to_dict())

def write_excel(rows: List[SiteRow], out_path: Path):
    """
    Write rows to an Excel file compatible with the wizard's 
    load_site_catalog_from_summary function.
    The wizard expects a 'Summary' sheet with PDB_ID, Property, Value columns.
    """
    summary_data = []
    
    # Map our dataclass fields to wizard properties
    prop_map = {
        "center_x": "active_site_center_x",
        "center_y": "active_site_center_y",
        "center_z": "active_site_center_z",
        "selected_ligand": "selected_ligand",
        "protein_display_name": "protein_display_name",
        # Extra fields that the wizard might ignore but we include for completeness
        "size_x": "size_x",
        "size_y": "size_y",
        "size_z": "size_z",
        "site_id": "site_id",
        "confidence": "confidence",
        "source_mode": "source_mode",
        "template_pdb": "template_pdb",
        "pocket_residues": "pocket_residues",
        "mean_plddt": "mean_plddt",
    }
    
    for row in rows:
        d = row.to_dict()
        pdb_id = d["pdb_id"]
        for field, prop_name in prop_map.items():
            val = d.get(field)
            if val is not None and val != "":
                summary_data.append({
                    "PDB_ID": pdb_id,
                    "Property": prop_name,
                    "Value": val
                })
                
    df = pd.DataFrame(summary_data)
    with pd.ExcelWriter(out_path, engine="openpyxl") as writer:
        df.to_excel(writer, sheet_name="Summary", index=False)
