import os
from pathlib import Path
from typing import Optional

import requests

CACHE_DIR = Path.home() / ".cache" / "af_pocket" / "pdb"

def fetch_pdb(pdb_id: str, cache_dir: Optional[Path] = None) -> Path:
    """
    Fetch a PDB file from RCSB and cache it locally.
    Returns the path to the downloaded (or cached) PDB file.
    """
    pdb_id = pdb_id.strip().lower()
    if not pdb_id or len(pdb_id) != 4:
        raise ValueError(f"Invalid PDB ID: {pdb_id}")

    actual_cache_dir = cache_dir or CACHE_DIR
    actual_cache_dir.mkdir(parents=True, exist_ok=True)
    
    out_path = actual_cache_dir / f"{pdb_id}.pdb"
    if out_path.exists() and out_path.stat().st_size > 0:
        return out_path
        
    url = f"https://files.rcsb.org/download/{pdb_id}.pdb"
    response = requests.get(url, timeout=30)
    response.raise_for_status()
    
    with open(out_path, "w", encoding="utf-8") as f:
        f.write(response.text)
        
    return out_path
