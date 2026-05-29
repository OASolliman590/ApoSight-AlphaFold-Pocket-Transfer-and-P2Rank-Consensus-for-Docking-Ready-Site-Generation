from pathlib import Path

from aposight.cli import _run_benchmark_table


def test_run_benchmark_table(tmp_path: Path):
    csv_path = tmp_path / "bench.csv"
    csv_path.write_text(
        "target_id,pred_x,pred_y,pred_z,true_x,true_y,true_z\n"
        "A,0,0,0,0,0,0\n"
        "B,0,0,0,0,3,4\n",
        encoding="utf-8",
    )

    report = _run_benchmark_table(csv_path, "toy")
    assert report["name"] == "toy"
    assert report["n_targets"] == 2
    # Distances are 0 and 5.
    assert report["mean_center_distance"] == 2.5
    assert report["recovery_le_2A"] == 0.5
    assert report["recovery_le_3A"] == 0.5
    assert report["recovery_le_5A"] == 1.0
