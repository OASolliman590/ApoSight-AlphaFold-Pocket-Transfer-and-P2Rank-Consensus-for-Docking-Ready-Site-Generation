from typing import List, Optional, Tuple
import numpy as np

from af_pocket.schema import SiteRow

def parse_pocket_residues(residues_str: str) -> set:
    if not residues_str:
        return set()
    # Assume comma separated
    return set(residues_str.split(","))

def reconcile(
    template_row: Optional[SiteRow],
    p2rank_row: Optional[SiteRow],
    distance_threshold: float = 5.0,
    jaccard_threshold: float = 0.5
) -> List[SiteRow]:
    """
    Reconcile the results from template transfer and P2Rank de novo prediction.
    
    If both are present and agree:
      Returns [template_row] but with site_id='consensus', source_mode='consensus(template+p2rank)'
    
    If both are present and disagree:
      Returns [template_row, p2rank_row] with distinct site_ids
      
    If only one is present:
      Returns [that_row]
      
    If neither:
      Returns []
    """
    if template_row is None and p2rank_row is None:
        return []
        
    if template_row is not None and p2rank_row is None:
        return [template_row]
        
    if template_row is None and p2rank_row is not None:
        return [p2rank_row]
        
    # Both are present, check agreement
    center_t = np.array([template_row.center_x, template_row.center_y, template_row.center_z])
    center_p = np.array([p2rank_row.center_x, p2rank_row.center_y, p2rank_row.center_z])
    
    dist = np.linalg.norm(center_t - center_p)
    
    set_t = parse_pocket_residues(template_row.pocket_residues)
    set_p = parse_pocket_residues(p2rank_row.pocket_residues)
    
    if len(set_t) > 0 and len(set_p) > 0:
        intersection = len(set_t.intersection(set_p))
        union = len(set_t.union(set_p))
        jaccard = intersection / union if union > 0 else 0.0
    else:
        jaccard = 0.0
        
    agrees = (dist <= distance_threshold) or (jaccard >= jaccard_threshold)
    
    if agrees:
        # Create a new consensus row based on template (preferred)
        consensus_row = SiteRow(
            pdb_id=template_row.pdb_id,
            center_x=template_row.center_x,
            center_y=template_row.center_y,
            center_z=template_row.center_z,
            size_x=template_row.size_x,
            size_y=template_row.size_y,
            size_z=template_row.size_z,
            site_id="consensus",
            confidence=template_row.confidence,
            source_mode="consensus(template+p2rank)",
            pocket_residues=template_row.pocket_residues,
            mean_plddt=template_row.mean_plddt,
            selected_ligand=template_row.selected_ligand,
            protein_display_name=template_row.protein_display_name,
            template_pdb=template_row.template_pdb
        )
        return [consensus_row]
    else:
        # Disagree, return both
        # Ensure site_ids are distinct
        if not template_row.site_id.startswith("template"):
            template_row.site_id = "template_" + template_row.site_id
        if not p2rank_row.site_id.startswith("p2rank"):
            p2rank_row.site_id = "p2rank_" + p2rank_row.site_id
            
        return [template_row, p2rank_row]
