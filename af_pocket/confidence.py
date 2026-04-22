from typing import List, Tuple, Dict
import numpy as np
import biotite.structure as struc

def mean_plddt_over_residues(af_structure: struc.AtomArray, residue_ids: List[int]) -> Tuple[float, float]:
    """
    Calculate the mean and minimum pLDDT over the specified residue IDs.
    Returns (mean_plddt, min_plddt)
    """
    if len(residue_ids) == 0:
        return 0.0, 0.0
        
    # Create mask for the requested residues
    # We use CA atoms to get one pLDDT value per residue
    res_set = set(residue_ids)
    mask = np.array([(res in res_set) for res in af_structure.res_id]) & (af_structure.atom_name == "CA")
    
    if not np.any(mask):
        return 0.0, 0.0
        
    plddt_values = af_structure.b_factor[mask]
    
    return float(np.mean(plddt_values)), float(np.min(plddt_values))

def assign_confidence(mean_plddt: float, high_thresh: float = 80.0, medium_thresh: float = 70.0) -> str:
    """
    Assign a confidence label based on the mean pLDDT.
    """
    if mean_plddt >= high_thresh:
        return "high"
    elif mean_plddt >= medium_thresh:
        return "medium"
    else:
        return "low"
