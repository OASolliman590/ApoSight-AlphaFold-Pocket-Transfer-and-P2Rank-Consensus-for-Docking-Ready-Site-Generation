from pathlib import Path
import subprocess

def test_cli_help():
    result = subprocess.run(["af-pocket", "--help"], capture_output=True, text=True)
    assert result.returncode == 0
    assert "AlphaFold Pocket Transfer & Prediction Tool" in result.stdout
    assert "run" in result.stdout
    assert "batch" in result.stdout
    assert "search-template" in result.stdout
