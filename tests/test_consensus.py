import pytest
from af_pocket.schema import SiteRow
from af_pocket.consensus import reconcile

def create_row(site_id: str, cx: float, residues: str) -> SiteRow:
    return SiteRow(
        pdb_id="1ABC",
        center_x=cx,
        center_y=0.0,
        center_z=0.0,
        size_x=20.0,
        size_y=20.0,
        size_z=20.0,
        site_id=site_id,
        confidence="high",
        source_mode="template" if "template" in site_id else "p2rank",
        pocket_residues=residues,
        mean_plddt=90.0,
    )

def test_consensus_agreement_distance():
    t_row = create_row("template_1", 0.0, "1,2,3")
    p_row = create_row("p2rank_1", 4.0, "4,5,6") # Dist is 4.0 (<= 5.0)
    
    rows = reconcile(t_row, p_row)
    assert len(rows) == 1
    assert rows[0].site_id == "consensus"
    assert rows[0].source_mode == "consensus(template+p2rank)"

def test_consensus_agreement_jaccard():
    t_row = create_row("template_1", 0.0, "1,2,3,4")
    p_row = create_row("p2rank_1", 10.0, "2,3,4,5") # Dist is 10.0 (> 5.0), Jaccard is 3/5 = 0.6 (>= 0.5)
    
    rows = reconcile(t_row, p_row)
    assert len(rows) == 1
    assert rows[0].site_id == "consensus"

def test_consensus_disagreement():
    t_row = create_row("template_1", 0.0, "1,2")
    p_row = create_row("p2rank_1", 10.0, "8,9") # Dist is 10.0, Jaccard is 0
    
    rows = reconcile(t_row, p_row)
    assert len(rows) == 2
    assert rows[0].site_id == "template_1"
    assert rows[1].site_id == "p2rank_1"

def test_consensus_single():
    t_row = create_row("template_1", 0.0, "1,2")
    rows = reconcile(t_row, None)
    assert len(rows) == 1
    assert rows[0].site_id == "template_1"
    
    p_row = create_row("p2rank_1", 0.0, "1,2")
    rows = reconcile(None, p_row)
    assert len(rows) == 1
    assert rows[0].site_id == "p2rank_1"

def test_consensus_none():
    assert len(reconcile(None, None)) == 0
