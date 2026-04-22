import os
import sys
from pathlib import Path

import pytest

from af_pocket.schema import SiteRow, write_excel

# Add the wizard to PYTHONPATH so we can test compatibility
WIZARD_PATH = Path(__file__).parent.parent.parent / "8-PDB-Prepare-Wizard"
if str(WIZARD_PATH.resolve()) not in sys.path:
    sys.path.append(str(WIZARD_PATH.resolve()))

def test_schema_compat(tmp_path):
    # Import the wizard's loader
    try:
        from docking.preparation.excel_sites import load_site_catalog_from_summary
    except ImportError:
        pytest.skip("8-PDB-Prepare-Wizard not found or not importable")

    # Create a dummy row
    row = SiteRow(
        pdb_id="1ABC",
        center_x=10.123,
        center_y=11.456,
        center_z=12.789,
        size_x=20.0,
        size_y=20.0,
        size_z=20.0,
        site_id="test_site",
        confidence="high",
        source_mode="template",
        pocket_residues="A1,A2,A3",
        mean_plddt=85.5,
        selected_ligand="LIG",
        protein_display_name="Test Protein"
    )

    excel_path = tmp_path / "sites.xlsx"
    write_excel([row], excel_path)

    # Load using wizard
    df = load_site_catalog_from_summary(excel_path)
    
    assert len(df) == 1
    loaded_row = df.iloc[0]
    
    assert loaded_row["pdb_id"] == "1ABC"
    assert loaded_row["center_x"] == 10.123
    assert loaded_row["center_y"] == 11.456
    assert loaded_row["center_z"] == 12.789
    assert loaded_row["selected_ligand"] == "LIG"
    assert loaded_row["protein_display_name"] == "Test Protein"
