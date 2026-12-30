"""Fast unit test verifying that all 12 replayable Lean 4 mutants target unique statements."""

from pathlib import Path
import subprocess
import sys


REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPT = REPO_ROOT / "experiments" / "EPR_born_chsh" / "tools" / "run_lean_mutants.py"
LEAN_DIR = REPO_ROOT / "experiments" / "EPR_born_chsh" / "lean"


def test_lean_mutants_dry_run_matches_uniquely() -> None:
    proc = subprocess.run(
        [sys.executable, str(SCRIPT), "--lean-dir", str(LEAN_DIR), "--dry-run"],
        capture_output=True,
        text=True,
        check=False,
    )
    assert proc.returncode == 0, proc.stdout + proc.stderr
    assert "LEAN_MUTANTS_DRY_RUN_OK (12/12)" in proc.stdout
