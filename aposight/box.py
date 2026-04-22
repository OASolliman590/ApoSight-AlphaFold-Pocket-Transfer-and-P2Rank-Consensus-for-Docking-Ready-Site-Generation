from typing import Tuple
import numpy as np

def compute_from_coords(
    coords: np.ndarray, 
    buffer: float = 8.0, 
    min_size: float = 16.0
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Given a set of coordinates (e.g. for a ligand or pocket surface),
    compute the bounding box center and size.
    
    Center = geometric centroid (mean of coords)
    Size = axis-aligned bounding box size + 2 * buffer (buffer added to EACH side)
    
    The size is clamped to a minimum of min_size along each axis.
    Returns: (center_xyz, size_xyz)
    """
    if len(coords) == 0:
        raise ValueError("Cannot compute box from empty coordinates")
        
    center = np.mean(coords, axis=0)
    
    # Calculate bounding box dimensions based on min and max
    min_coords = np.min(coords, axis=0)
    max_coords = np.max(coords, axis=0)
    
    size = (max_coords - min_coords) + (2.0 * buffer)
    
    # Ensure minimum size
    size = np.clip(size, min_size, None)
    
    return center, size
