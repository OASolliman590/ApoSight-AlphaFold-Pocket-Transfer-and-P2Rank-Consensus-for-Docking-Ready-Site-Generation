import numpy as np
import biotite.structure as struc
import pytest
from af_pocket.align.tmalign import align
from af_pocket.align.two_pass import align_two_pass
from af_pocket.errors import RefusalError

def create_dummy_structure(length: int = 50, start_coord: np.ndarray = None) -> struc.AtomArray:
    if start_coord is None:
        start_coord = np.zeros(3)
        
    atoms = struc.AtomArray(length * 4) # N, CA, C, O
    for i in range(length):
        base_idx = i * 4
        # Add CA
        atoms.atom_name[base_idx:base_idx+4] = ["N", "CA", "C", "O"]
        atoms.res_name[base_idx:base_idx+4] = ["ALA"] * 4
        atoms.res_id[base_idx:base_idx+4] = [i + 1] * 4
        atoms.element[base_idx:base_idx+4] = ["N", "C", "C", "O"]
        
        # Coordinates: just make a line
        atoms.coord[base_idx] = start_coord + np.array([i * 3.0, 0, 0]) # N
        atoms.coord[base_idx+1] = start_coord + np.array([i * 3.0 + 1.0, 0, 0]) # CA
        atoms.coord[base_idx+2] = start_coord + np.array([i * 3.0 + 2.0, 0, 0]) # C
        atoms.coord[base_idx+3] = start_coord + np.array([i * 3.0 + 2.0, 1.0, 0]) # O
        
    return atoms

def test_align():
    target = create_dummy_structure(50)
    # Create mobile by translating and rotating target slightly
    mobile = target.copy()
    rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]]) # 90 deg Z
    translation = np.array([10.0, 20.0, 30.0])
    mobile.coord = mobile.coord @ rotation + translation
    
    # We want to find the transform that takes mobile -> target
    sup = align(mobile, target)
    
    assert sup.tm_score > 0.9 # Should be perfect match
    assert sup.n_aligned == 50
    assert len(sup.aligned_residue_pairs) == 50

def test_align_two_pass():
    target = create_dummy_structure(50)
    # Create mobile by applying a non-rigid distortion so global and local differ
    mobile = target.copy()
    
    # Global rotation/translation
    rotation = np.array([[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    translation = np.array([5.0, 5.0, 5.0])
    mobile.coord = mobile.coord @ rotation + translation
    
    # Perturb the first 25 residues to force a difference between pass 1 and pass 2
    for i in range(25 * 4):
        mobile.coord[i] += np.array([0, 5.0, 0])
        
    # Pocket is the second half (residues 26-50), which match target exactly except for the global translation
    pocket_residues = list(range(26, 51))
    
    sup, p1_rmsd, p2_rmsd = align_two_pass(
        mobile, target, pocket_residues, min_aligned_residues=10, min_tm_score=0.4
    )
    
    # Pass 2 should be better than Pass 1 because Pass 1 optimizes globally (including the perturbed half)
    # while Pass 2 optimizes only locally on the pocket.
    assert p2_rmsd < p1_rmsd
    assert p2_rmsd < 1.0 # Should be very close to 0

def test_refusal_low_tm_score():
    target = create_dummy_structure(50)
    # Very different mobile
    mobile = create_dummy_structure(50, start_coord=np.array([1000.0, 1000.0, 1000.0]))
    # Since it's a straight line and we shift it heavily, tm-align might still find a line alignment, 
    # but let's just test the exception is raised if we pass a ridiculously high min_tm_score.
    with pytest.raises(RefusalError) as exc:
        align_two_pass(mobile, target, list(range(1, 51)), min_tm_score=1.5)
    assert exc.value.reason == "low_tm_score"

def test_refusal_insufficient_pocket():
    target = create_dummy_structure(50)
    mobile = create_dummy_structure(50)
    
    # Require 60 pocket residues when there are only 50 aligned
    with pytest.raises(RefusalError) as exc:
        align_two_pass(mobile, target, list(range(1, 51)), min_aligned_residues=60, min_tm_score=0.1)
    assert exc.value.reason == "insufficient_pocket_overlap"
