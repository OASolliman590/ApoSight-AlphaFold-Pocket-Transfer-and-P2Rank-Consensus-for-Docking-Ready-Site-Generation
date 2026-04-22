from af_pocket.template.search import TemplateCandidate
from af_pocket.template.selector import decide

def test_selector_auto_pick():
    shortlist = [
        TemplateCandidate("1ABC", 0.80, 0.0, 2.0, "LIG", True),
        TemplateCandidate("2DEF", 0.60, 0.0, 2.0, "LIG", True)
    ]
    res = decide(shortlist, identity_floor=0.50, separation_gap=0.05)
    assert res.decision == "auto_picked"
    assert res.selected_pdb_id == "1ABC"

def test_selector_ambiguous():
    shortlist = [
        TemplateCandidate("1ABC", 0.70, 0.0, 2.0, "LIG", True),
        TemplateCandidate("2DEF", 0.68, 0.0, 2.0, "LIG", True)
    ]
    res = decide(shortlist, identity_floor=0.50, separation_gap=0.05)
    assert res.decision == "refused_ambiguous"
    assert res.selected_pdb_id is None

def test_selector_below_floor():
    shortlist = [
        TemplateCandidate("1ABC", 0.35, 0.0, 2.0, "LIG", True),
        TemplateCandidate("2DEF", 0.15, 0.0, 2.0, "LIG", True)
    ]
    res = decide(shortlist, identity_floor=0.50, separation_gap=0.05)
    assert res.decision == "refused_below_floor"
    assert res.selected_pdb_id is None

def test_selector_strict():
    shortlist = [
        TemplateCandidate("1ABC", 0.80, 0.0, 2.0, "LIG", True)
    ]
    # strict interactive
    res = decide(shortlist, strict=True, is_batch=False)
    assert res.decision == "user_selected"
    
    # strict batch
    res = decide(shortlist, strict=True, is_batch=True)
    assert res.decision == "refused_ambiguous"
