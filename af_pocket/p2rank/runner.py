import subprocess
import tempfile
import shutil
from pathlib import Path
from typing import List, Optional

from af_pocket.errors import RefusalError
from af_pocket.p2rank.parser import P2RankPocket, parse_p2rank_predictions

class P2RankRunner:
    def __init__(self, binary_path: str = "prank"):
        self.binary_path = binary_path
        
    def predict(self, pdb_path: Path, work_dir: Optional[Path] = None, top_n: int = 1) -> List[P2RankPocket]:
        """
        Run P2Rank on the given PDB file and return the top_n pockets.
        """
        if not shutil.which(self.binary_path):
            raise RuntimeError(f"P2Rank binary not found: {self.binary_path}")
            
        with tempfile.TemporaryDirectory(dir=work_dir) as tmpdir:
            tmpdir_path = Path(tmpdir)
            
            cmd = [
                self.binary_path,
                "predict",
                "-f", str(pdb_path),
                "-o", str(tmpdir_path)
            ]
            
            result = subprocess.run(
                cmd,
                capture_output=True,
                text=True
            )
            
            if result.returncode != 0:
                raise RuntimeError(f"P2Rank failed with exit code {result.returncode}:\n{result.stderr}")
                
            # predictions file is usually <pdb_stem>.pdb_predictions.csv
            pred_file = tmpdir_path / f"{pdb_path.name}_predictions.csv"
            
            # P2Rank might output as <stem>_predictions.csv or something similar
            if not pred_file.exists():
                # Let's search for the predictions file
                candidates = list(tmpdir_path.glob("*_predictions.csv"))
                if not candidates:
                    raise RefusalError("P2Rank produced no predictions file", reason="p2rank_failed")
                pred_file = candidates[0]
                
            pockets = parse_p2rank_predictions(pred_file)
            
            if not pockets:
                raise RefusalError("P2Rank found 0 pockets", reason="p2rank_zero_pockets")
                
            return pockets[:top_n]
