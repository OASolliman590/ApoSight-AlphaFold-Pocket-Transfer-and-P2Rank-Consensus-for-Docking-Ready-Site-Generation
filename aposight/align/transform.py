import numpy as np
import biotite.structure as struc

def apply_transform(coords: np.ndarray, rotation: np.ndarray, translation: np.ndarray) -> np.ndarray:
    """
    Apply a 3D transformation to a set of coordinates.
    coords: (N, 3) array
    rotation: (3, 3) matrix
    translation: (3,) vector
    """
    return coords @ rotation + translation

def apply_transform_to_atoms(atoms: struc.AtomArray, rotation: np.ndarray, translation: np.ndarray) -> struc.AtomArray:
    """
    Apply a 3D transformation to a Biotite AtomArray.
    Returns a copy with transformed coordinates.
    """
    transformed = atoms.copy()
    transformed.coord = apply_transform(atoms.coord, rotation, translation)
    return transformed
