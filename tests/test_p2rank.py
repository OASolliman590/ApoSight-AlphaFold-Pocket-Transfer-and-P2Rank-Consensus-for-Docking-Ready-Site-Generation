import pytest
from pathlib import Path
import numpy as np

from af_pocket.p2rank.parser import parse_p2rank_predictions
from af_pocket.p2rank.runner import P2RankRunner

def test_parse_p2rank_predictions():
    mock_file = Path("tests/p2rank_mock/1ABC_predictions.csv")
    pockets = parse_p2rank_predictions(mock_file)
    
    assert len(pockets) == 2
    
    p1 = pockets[0]
    assert p1.rank == 1
    assert p1.score == 15.2
    assert np.allclose(p1.center, np.array([10.0, 11.0, 12.0]))
    assert p1.residue_ids == [1, 2, 3]
    
    p2 = pockets[1]
    assert p2.rank == 2
    assert p2.score == 5.1
    assert np.allclose(p2.center, np.array([0.0, 0.0, 0.0]))
    assert p2.residue_ids == [10, 11]

def test_p2rank_runner_not_found():
    runner = P2RankRunner(binary_path="nonexistent_prank_binary")
    with pytest.raises(RuntimeError, match="P2Rank binary not found"):
        runner.predict(Path("dummy.pdb"))
