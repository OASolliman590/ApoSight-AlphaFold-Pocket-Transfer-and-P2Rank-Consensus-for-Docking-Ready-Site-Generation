from dataclasses import dataclass
from typing import Tuple, List
import numpy as np
import tmtools
import biotite.structure as struc
from biotite.sequence import ProteinSequence

@dataclass
class Superposition:
    rotation: np.ndarray  # (3, 3)
    translation: np.ndarray  # (3,)
    tm_score: float
    rmsd: float
    n_aligned: int
    aligned_residue_pairs: List[Tuple[int, int]]  # Indices of aligned CA atoms in the filtered arrays

def _to_one_letter(res_name: str) -> str:
    try:
        return ProteinSequence.convert_letter_3to1(res_name)
    except KeyError:
        return "X"

def get_ca_atoms(atoms: struc.AtomArray) -> struc.AtomArray:
    is_ca = (atoms.atom_name == "CA") & struc.filter_amino_acids(atoms)
    return atoms[is_ca]

def align(
    mobile: struc.AtomArray,
    target: struc.AtomArray,
) -> Superposition:
    """
    Align mobile to target using TM-align.
    Returns a Superposition object with the transform to apply to mobile.
    """
    mobile_ca = get_ca_atoms(mobile)
    target_ca = get_ca_atoms(target)
    
    if len(mobile_ca) == 0 or len(target_ca) == 0:
        raise ValueError("Cannot align structures with no CA atoms")
        
    mobile_seq = "".join([_to_one_letter(res) for res in mobile_ca.res_name])
    target_seq = "".join([_to_one_letter(res) for res in target_ca.res_name])
    
    res = tmtools.tm_align(mobile_ca.coord, target_ca.coord, mobile_seq, target_seq)
    
    # Parse alignment strings to get mapped indices
    aligned_pairs = []
    m_idx = 0
    t_idx = 0
    n_aligned = 0
    
    # seqxA is target sequence aligned, seqyA is mobile sequence aligned?
    # Wait, tmtools.tm_align returns seqxA and seqyA, let's verify what they represent.
    # The C source of TM-align says seqxA is seq1 (mobile) with gaps, seqyA is seq2 (target) with gaps.
    for m_char, match_char, t_char in zip(res.seqxA, res.seqM, res.seqyA):
        orig_m_idx = None
        orig_t_idx = None
        
        if m_char != '-':
            orig_m_idx = m_idx
            m_idx += 1
            
        if t_char != '-':
            orig_t_idx = t_idx
            t_idx += 1
            
        if match_char in [':', '.'] and orig_m_idx is not None and orig_t_idx is not None:
            aligned_pairs.append((orig_m_idx, orig_t_idx))
            n_aligned += 1
            
    # The transform returned by tmtools is to apply on x (mobile) to match y (target)
    # y_pred = x @ u.T + t
    return Superposition(
        rotation=res.u.T,
        translation=res.t,
        tm_score=res.tm_norm_chain2, # Normalize by target length
        rmsd=res.rmsd,
        n_aligned=n_aligned,
        aligned_residue_pairs=aligned_pairs
    )
