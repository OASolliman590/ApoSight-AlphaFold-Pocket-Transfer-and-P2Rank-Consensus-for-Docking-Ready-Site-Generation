from dataclasses import dataclass
from typing import List, Optional
from af_pocket.template.search import TemplateCandidate

@dataclass
class SelectionResult:
    decision: str # auto_picked, refused_ambiguous, refused_below_floor, user_selected, explicit_user_input
    selected_pdb_id: Optional[str]
    shortlist: List[TemplateCandidate]

def decide(
    shortlist: List[TemplateCandidate],
    identity_floor: float = 0.50,
    separation_gap: float = 0.05,
    strict: bool = False,
    is_batch: bool = False
) -> SelectionResult:
    """
    Apply guardrail policy to template selection.
    """
    if not shortlist:
        return SelectionResult("refused_below_floor", None, [])
        
    if strict:
        if is_batch:
            # In batch strict mode, auto-pick is disabled and we just refuse
            return SelectionResult("refused_ambiguous", None, shortlist)
        else:
            # In real CLI, this would trigger interactive prompt.
            # Here we just return user_selected for testability
            return SelectionResult("user_selected", shortlist[0].pdb_id, shortlist)
            
    hit1 = shortlist[0]
    
    if hit1.seq_identity < identity_floor:
        return SelectionResult("refused_below_floor", None, shortlist)
        
    if len(shortlist) > 1:
        hit2 = shortlist[1]
        if hit1.seq_identity - hit2.seq_identity < separation_gap:
            return SelectionResult("refused_ambiguous", None, shortlist)
            
    return SelectionResult("auto_picked", hit1.pdb_id, shortlist)
