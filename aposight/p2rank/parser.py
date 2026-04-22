import csv
from dataclasses import dataclass
from pathlib import Path
from typing import List
import numpy as np

@dataclass
class P2RankPocket:
    rank: int
    score: float
    center: np.ndarray # (3,)
    residue_ids: List[int]
    
def parse_p2rank_predictions(csv_path: Path) -> List[P2RankPocket]:
    """
    Parse P2Rank predictions.csv file.
    Returns a list of P2RankPocket objects, sorted by score descending (rank 1 first).
    """
    if not csv_path.exists():
        raise FileNotFoundError(f"P2Rank predictions file not found: {csv_path}")
        
    pockets = []
    with open(csv_path, "r", encoding="utf-8") as f:
        # P2Rank output has leading spaces in column names sometimes
        reader = csv.DictReader(f, skipinitialspace=True)
        # Check if the file is empty or just header
        try:
            for i, row in enumerate(reader):
                # Columns: name, rank, score, probability, sas_points, surf_atoms, center_x, center_y, center_z, residue_ids, surf_atom_ids
                # name is usually pocket1, pocket2
                score = float(row["score"])
                cx = float(row["center_x"])
                cy = float(row["center_y"])
                cz = float(row["center_z"])
                
                # residue_ids is space separated: "A_10 A_11 B_20" or just "10 11 20" depending on chain
                # Often in format CHAIN_RESNUM (e.g. A_123). We just extract the RESNUM.
                res_str = row["residue_ids"].strip()
                res_list = []
                if res_str:
                    for r in res_str.split():
                        parts = r.split("_")
                        if len(parts) >= 2:
                            # It's like A_123
                            # We could strip insertion codes, but let's assume it's an integer
                            try:
                                res_list.append(int(parts[1]))
                            except ValueError:
                                pass
                        else:
                            try:
                                res_list.append(int(parts[0]))
                            except ValueError:
                                pass
                                
                pockets.append(P2RankPocket(
                    rank=i+1,
                    score=score,
                    center=np.array([cx, cy, cz]),
                    residue_ids=res_list
                ))
        except StopIteration:
            pass
            
    # Sort by score descending just to be safe
    pockets.sort(key=lambda p: p.score, reverse=True)
    # Re-assign ranks
    for i, p in enumerate(pockets):
        p.rank = i + 1
        
    return pockets
