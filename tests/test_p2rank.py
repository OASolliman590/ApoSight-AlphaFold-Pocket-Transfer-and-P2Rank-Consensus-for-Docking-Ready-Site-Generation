import pytest
from pathlib import Path
import numpy as np
from types import SimpleNamespace

from aposight.p2rank.parser import parse_p2rank_predictions
from aposight.p2rank.runner import P2RankRunner

def test_parse_p2rank_predictions():
    mock_file = Path("tests/p2rank_mock/1ABC_predictions.csv")
    pockets = parse_p2rank_predictions(mock_file)
    
    assert len(pockets) == 2
    
    p1 = pockets[0]
    assert p1.rank == 1
    assert p1.score == 15.2
    assert p1.probability == 0.9
    assert np.allclose(p1.center, np.array([10.0, 11.0, 12.0]))
    assert p1.residue_ids == [1, 2, 3]
    
    p2 = pockets[1]
    assert p2.rank == 2
    assert p2.score == 5.1
    assert p2.probability == 0.4
    assert np.allclose(p2.center, np.array([0.0, 0.0, 0.0]))
    assert p2.residue_ids == [10, 11]

def test_p2rank_runner_not_found():
    runner = P2RankRunner(binary_path="nonexistent_prank_binary")
    with pytest.raises(RuntimeError, match="P2Rank binary not found"):
        runner.predict(Path("dummy.pdb"))


def test_p2rank_runner_uses_config_profile(monkeypatch, tmp_path):
    captured = {}

    def _mock_which(binary):
        return "/usr/local/bin/prank"

    def _mock_run(cmd, capture_output, text):
        captured["cmd"] = cmd
        # Emit expected predictions file so parsing succeeds.
        pred_file = Path(cmd[-1]) / "target.pdb_predictions.csv"
        pred_file.write_text(
            "name,rank,score,probability,center_x,center_y,center_z,residue_ids\n"
            "pocket1,1,10.0,0.8,1.0,2.0,3.0,\"1 2 3\"\n",
            encoding="utf-8",
        )
        return SimpleNamespace(returncode=0, stderr="")

    monkeypatch.setattr("aposight.p2rank.runner.shutil.which", _mock_which)
    monkeypatch.setattr("aposight.p2rank.runner.subprocess.run", _mock_run)

    runner = P2RankRunner(binary_path="prank", profile="alphafold")
    pockets = runner.predict(tmp_path / "target.pdb", work_dir=tmp_path, top_n=1)

    assert len(pockets) == 1
    assert "-c" in captured["cmd"]
    c_idx = captured["cmd"].index("-c")
    assert captured["cmd"][c_idx + 1] == "alphafold"
