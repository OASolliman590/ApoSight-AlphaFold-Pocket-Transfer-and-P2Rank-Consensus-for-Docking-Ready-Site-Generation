import numpy as np
import pytest
import biotite.structure as struc

from aposight.box import compute_from_coords
from aposight.confidence import (
    assign_confidence,
    mean_pae_over_residues,
    mean_plddt_over_residues,
    passes_pae_filter,
)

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

def test_confidence_with_pae_penalty():
    assert assign_confidence(85.0, mean_pae=4.0) == "high"
    assert assign_confidence(85.0, mean_pae=6.0) == "medium"
    assert assign_confidence(85.0, mean_pae=11.0) == "low"

def test_pae_over_residues_and_filter():
    pae = np.array(
        [
            [1.0, 2.0, 10.0],
            [2.0, 1.0, 8.0],
            [10.0, 8.0, 1.0],
        ]
    )
    mean_pae, max_pae = mean_pae_over_residues(pae, [1, 2, 3])
    # Upper triangle values: 1, 2, 10, 1, 8, 1 -> mean 3.833...
    assert np.isclose(mean_pae, 23.0 / 6.0)
    assert max_pae == 10.0
    assert passes_pae_filter(mean_pae, threshold=5.0)
    assert not passes_pae_filter(mean_pae, threshold=3.0)


def test_pae_over_residues_with_explicit_index_map():
    # Simulate discontinuous residue numbering in PDB (e.g., 101, 103, 110),
    # mapped onto contiguous PAE indices (0,1,2).
    pae = np.array(
        [
            [1.0, 3.0, 5.0],
            [3.0, 1.0, 7.0],
            [5.0, 7.0, 1.0],
        ]
    )
    residue_index_map = {101: 0, 103: 1, 110: 2}
    mean_pae, max_pae = mean_pae_over_residues(
        pae,
        [101, 103, 110],
        residue_index_map=residue_index_map,
    )
    assert np.isclose(mean_pae, 18.0 / 6.0)
    assert max_pae == 7.0
