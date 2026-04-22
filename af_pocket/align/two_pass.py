from typing import List, Tuple
import numpy as np
import biotite.structure as struc

from .tmalign import align, get_ca_atoms, Superposition
from .transform import apply_transform_to_atoms
from ..errors import RefusalError

def align_two_pass(
    mobile: struc.AtomArray,
    target: struc.AtomArray,
    pocket_residue_ids: List[int],
    min_aligned_residues: int = 20,
    min_tm_score: float = 0.5
) -> Tuple[Superposition, float, float]:
    """
    Perform a two-pass alignment of mobile (AF model) to target (holo PDB).
    
    Pass 1: Global TM-align
    Pass 2: Local TM-align restricted to aligned backbone atoms of pocket residues
    
    Returns:
      pass2_superposition: The local superposition to apply to the ligand
      pass1_rmsd: The RMSD of the pocket residues under the global alignment
      pass2_rmsd: The RMSD of the pocket residues under the local alignment
    """
    # Pass 1: Global alignment
    pass1_sup = align(mobile, target)
    
    if pass1_sup.tm_score < min_tm_score:
        raise RefusalError(
            f"TM-score {pass1_sup.tm_score:.2f} is below minimum {min_tm_score}",
            reason="low_tm_score"
        )
        
    mobile_ca = get_ca_atoms(mobile)
    target_ca = get_ca_atoms(target)
    
    # Identify which target CA atoms are in the pocket
    pocket_set = set(pocket_residue_ids)
    target_ca_is_pocket = np.array([res_id in pocket_set for res_id in target_ca.res_id])
    
    # Find aligned pairs where target is in pocket
    pocket_pairs = []
    for m_idx, t_idx in pass1_sup.aligned_residue_pairs:
        if target_ca_is_pocket[t_idx]:
            pocket_pairs.append((m_idx, t_idx))
            
    if len(pocket_pairs) < min_aligned_residues:
        raise RefusalError(
            f"Only {len(pocket_pairs)} aligned pocket residues (minimum {min_aligned_residues})",
            reason="insufficient_pocket_overlap"
        )
        
    # Extract the subset of CA atoms corresponding to the pocket pairs
    mobile_pocket_indices = [m for m, t in pocket_pairs]
    target_pocket_indices = [t for m, t in pocket_pairs]
    
    mobile_pocket_ca = mobile_ca[mobile_pocket_indices]
    target_pocket_ca = target_ca[target_pocket_indices]
    
    # Calculate Pass-1 RMSD on pocket residues
    mobile_pocket_ca_pass1 = apply_transform_to_atoms(mobile_pocket_ca, pass1_sup.rotation, pass1_sup.translation)
    pass1_rmsd = np.sqrt(np.mean(np.sum((mobile_pocket_ca_pass1.coord - target_pocket_ca.coord) ** 2, axis=-1)))
    
    # Pass 2: Local alignment
    # Since we know the exact pairing, we can just compute the optimal Kabsch rotation/translation
    # But Biotite provides a convenient struc.superimpose
    pass2_fit = struc.superimpose(target_pocket_ca, mobile_pocket_ca)
    
    # Biotite superimpose returns (fitted_mobile, transform) where transform has (rotation, translation)
    # Wait, Biotite's struc.superimpose returns (fitted_mobile, transform) but wait, tmtools is required?
    # The spec says "Pass 2 local re-superposition on backbone atoms of holo residues within configurable radius".
    # I can use struc.superimpose(fixed, mobile).
    # fitted, transform = struc.superimpose(target_pocket_ca, mobile_pocket_ca)
    # Actually, biotite `superimpose` works great for Kabsch alignment on exact pairs.
    fitted, transform = struc.superimpose(target_pocket_ca, mobile_pocket_ca)
    
    # transform has attributes: transform.rotation, transform.center_translation, transform.target_translation
    # If the AtomArray is a single model, these are arrays of shape (1, 3, 3), (1, 3) etc.
    # We want a single (3,3) rotation and (3,) translation.
    
    # Net translation: c @ R + t
    # Note: center_translation is (1, 3) or (3,)
    c = np.squeeze(transform.center_translation)
    r = np.squeeze(transform.rotation)
    t = np.squeeze(transform.target_translation)
    
    rotation = r
    translation = c @ r + t
    
    # Calculate Pass-2 RMSD on pocket residues
    pass2_rmsd = np.sqrt(np.mean(np.sum((fitted.coord - target_pocket_ca.coord) ** 2, axis=-1)))
    
    pass2_sup = Superposition(
        rotation=rotation,
        translation=translation,
        tm_score=pass1_sup.tm_score,  # Keep global TM-score
        rmsd=pass2_rmsd,
        n_aligned=len(pocket_pairs),
        aligned_residue_pairs=pocket_pairs
    )
    
    return pass2_sup, pass1_rmsd, pass2_rmsd
