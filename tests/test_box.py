import numpy as np
import pytest
import biotite.structure as struc

from af_pocket.box import compute_from_coords
from af_pocket.confidence import mean_plddt_over_residues, assign_confidence

def test_compute_box_from_coords():
    coords = np.array([
        [-1.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, -2.0, 0.0],
        [0.0, 2.0, 0.0],
        [0.0, 0.0, -3.0],
        [0.0, 0.0, 3.0],
    ])
    
    center, size = compute_from_coords(coords, buffer=8.0, min_size=16.0)
    
    # Center should be exactly 0,0,0
    assert np.allclose(center, np.zeros(3))
    
    # PTP: x=2, y=4, z=6
    # With buffer=8 (total 16):
    # x = 2 + 16 = 18
    # y = 4 + 16 = 20
    # z = 6 + 16 = 22
    assert np.allclose(size, np.array([18.0, 20.0, 22.0]))
    
def test_compute_box_min_size():
    coords = np.zeros((1, 3))
    
    # PTP is 0. With buffer=2 (total 4) -> 4, but min_size=16, so it should be clamped to 16
    center, size = compute_from_coords(coords, buffer=2.0, min_size=16.0)
    
    assert np.allclose(center, np.zeros(3))
    assert np.allclose(size, np.array([16.0, 16.0, 16.0]))

def test_confidence():
    atoms = struc.AtomArray(3)
    atoms.atom_name = np.array(["CA", "CA", "CA"])
    atoms.res_id = np.array([1, 2, 3])
    atoms.b_factor = np.array([50.0, 90.0, 100.0]) # Mean is 80.0
    
    mean_val, min_val = mean_plddt_over_residues(atoms, [1, 2, 3])
    assert mean_val == 80.0
    assert min_val == 50.0
    assert assign_confidence(mean_val) == "high"
    
    mean_val, min_val = mean_plddt_over_residues(atoms, [1, 2])
    assert mean_val == 70.0
    assert assign_confidence(mean_val) == "medium"
    
    mean_val, min_val = mean_plddt_over_residues(atoms, [1])
    assert mean_val == 50.0
    assert assign_confidence(mean_val) == "low"
