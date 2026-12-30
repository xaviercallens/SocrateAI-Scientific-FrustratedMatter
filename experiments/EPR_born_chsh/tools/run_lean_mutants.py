#!/usr/bin/env python3
"""Replayable fail-closed Lean 4 mutation test suite for experiments/EPR_born_chsh.

Each mutant takes a compiled Lean 4 module, substitutes a single mathematically
false statement or weakened hypothesis (verified to match uniquely once), writes
a temporary sibling file, and invokes `lake env lean` against the already-built
`.olean` cache. A mutant is KILLED iff the Lean kernel rejects it (non-zero exit).
If ANY mutant compiles (SURVIVED) or fails target matching, the script exits 1.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
import subprocess
import sys
import time


@dataclass(frozen=True)
class LeanMutant:
    mutant_id: str
    filename: str
    description: str
    old: str
    new: str


MUTANTS: tuple[LeanMutant, ...] = (
    LeanMutant(
        mutant_id="M01_frustrated_cycle_threshold",
        filename="FrustratedCycle.lean",
        description="False 1/2 threshold (2*p <= q) instead of exact 1/3 (3*p <= q)",
        old="↔ 3 * p ≤ q := by",
        new="↔ 2 * p ≤ q := by",
    ),
    LeanMutant(
        mutant_id="M02_born_chsh_quartic_floor",
        filename="BornCHSH.lean",
        description="False quadratic floor 8/3 - δ² instead of quartic 8/3 - δ⁴/6",
        old=(
            "(hfloor1 : δ ^ 2 ≤ (omega u0 (J v1)) ^ 2) :\n"
            "    bornWeightedOneThird u0 u1 v0 v1 ≤ (8 / 3 : ℝ) - δ ^ 4 / 6 := by"
        ),
        new=(
            "(hfloor1 : δ ^ 2 ≤ (omega u0 (J v1)) ^ 2) :\n"
            "    bornWeightedOneThird u0 u1 v0 v1 ≤ (8 / 3 : ℝ) - δ ^ 2 := by"
        ),
    ),
    LeanMutant(
        mutant_id="M03_born_series_drop_resistance",
        filename="BornCHSH_Series.lean",
        description="Relaxed 4-cycle resistance condition (factor 2) beyond series threshold",
        old="(hres : w * (v * t + u * t + u * v) ≤ u * v * t)",
        new="(hres : w * (v * t + u * t + u * v) ≤ 2 * u * v * t)",
    ),
    LeanMutant(
        mutant_id="M04_born_dft_bshear_floor",
        filename="BornDFTBridge.lean",
        description="Overclaimed B-field sheared floor δ = 4/5 instead of exact 2/3",
        old="let δ : ℝ := 2 / 3",
        new="let δ : ℝ := 4 / 5",
    ),
    LeanMutant(
        mutant_id="M05_born_phi_drop_open_interval",
        filename="BornCHSH_Phi.lean",
        description="Claim strict Phi advantage on closed [0, pi] including singular endpoints",
        old="(hΦ0 : 0 < Φ) (hΦpi : Φ < Real.pi) :",
        new="(hΦ0 : 0 ≤ Φ) (hΦpi : Φ ≤ Real.pi) :",
    ),
    LeanMutant(
        mutant_id="M06_born_six_cycle_quartic_floor",
        filename="BornSixCycle.lean",
        description="False quadratic 6-cycle floor 24/5 - δ² instead of quartic 24/5 - δ⁴/10",
        old=(
            "(hfloor1 : δ ^ 2 ≤ (omega u0 (J v1)) ^ 2) :\n"
            "    bornSixCycleOneFifth u0 u1 u2 v0 v1 v2 ≤ (24 / 5 : ℝ) - δ ^ 4 / 10 := by"
        ),
        new=(
            "(hfloor1 : δ ^ 2 ≤ (omega u0 (J v1)) ^ 2) :\n"
            "    bornSixCycleOneFifth u0 u1 u2 v0 v1 v2 ≤ (24 / 5 : ℝ) - δ ^ 2 := by"
        ),
    ),
    LeanMutant(
        mutant_id="M07_born_general_cycles_resistance",
        filename="BornGeneralCycles.lean",
        description="Relaxed N-cycle series-resistance bound (<= 2 instead of <= 1)",
        old="(hres : w_last * (∑ i : Fin N, (w i)⁻¹) ≤ 1) :",
        new="(hres : w_last * (∑ i : Fin N, (w i)⁻¹) ≤ 2) :",
    ),
    LeanMutant(
        mutant_id="M08_born_tlm_symplectic_tighten",
        filename="BornTLM.lean",
        description="Over-tightened Symplectic TLM boundary (LHS doubled)",
        old="|(eta u0 v0 * eta u0 v1 + omega u0 (J v0) * omega u0 (J v1)) -",
        new="2 * |(eta u0 v0 * eta u0 v1 + omega u0 (J v0) * omega u0 (J v1)) -",
    ),
    LeanMutant(
        mutant_id="M09_born_rigidity_saturation",
        filename="BornRigidity.lean",
        description="Claim Tsirelson rigidity from classical saturation S^2 >= 4 instead of 8",
        old="(hsat : (bornCHSHOf u0 u1 v0 v1) ^ 2 = 8) :",
        new="(hsat : (bornCHSHOf u0 u1 v0 v1) ^ 2 ≥ 4) :",
    ),
    LeanMutant(
        mutant_id="M10_born_universal_lift_circle",
        filename="BornUniversalLift.lean",
        description="False halved complementarity circle radius C^2 / 2 instead of C^2",
        old="(bellEta M u v) ^ 2 + (bellOmega M u v) ^ 2 ≤ C ^ 2 := by",
        new="(bellEta M u v) ^ 2 + (bellOmega M u v) ^ 2 ≤ C ^ 2 / 2 := by",
    ),
    LeanMutant(
        mutant_id="M11_born_quantum_hierarchy",
        filename="BornQuantumPhysics.lean",
        description="False thermal critical threshold x_Bell < 1/12 (actual ~0.0938 > 0.0833)",
        old="0 < (4 * Real.sqrt 2 - 5) / 7 ∧ (4 * Real.sqrt 2 - 5) / 7 < 1 / 3 := by",
        new="0 < (4 * Real.sqrt 2 - 5) / 7 ∧ (4 * Real.sqrt 2 - 5) / 7 < 1 / 12 := by",
    ),
    LeanMutant(
        mutant_id="M12_born_tilted_circle",
        filename="BornTiltedCHSH.lean",
        description="False tilted CHSH radius 8 + alpha^2 instead of exact 8 + 2*alpha^2",
        old=(
            "(bornTiltedCHSH α u0 u1 v0 v1 e0) ^ 2 + (bornTiltedSympCHSH α u0 u1 v0 v1 e0) ^ 2 ≤\n"
            "      8 + 2 * α ^ 2 := by"
        ),
        new=(
            "(bornTiltedCHSH α u0 u1 v0 v1 e0) ^ 2 + (bornTiltedSympCHSH α u0 u1 v0 v1 e0) ^ 2 ≤\n"
            "      8 + α ^ 2 := by"
        ),
    ),
)


def validate_mutant_target(lean_dir: Path, m: LeanMutant) -> str:
    src_path = lean_dir / m.filename
    if not src_path.is_file():
        raise FileNotFoundError(f"[{m.mutant_id}] Missing source file: {src_path}")
    text = src_path.read_text(encoding="utf-8")
    count = text.count(m.old)
    if count != 1:
        raise ValueError(
            f"[{m.mutant_id}] Expected exactly 1 match for target in {m.filename}, found {count}"
        )
    return text.replace(m.old, m.new, 1)


def run_one_mutant(lean_dir: Path, m: LeanMutant, timeout_s: int) -> tuple[str, bool, float, str]:
    mutated = validate_mutant_target(lean_dir, m)
    tmp_path = lean_dir / f"_Mutant_{m.mutant_id}.lean"
    t0 = time.monotonic()
    try:
        tmp_path.write_text(mutated, encoding="utf-8")
        proc = subprocess.run(
            ["lake", "env", "lean", tmp_path.name],
            cwd=str(lean_dir),
            capture_output=True,
            text=True,
            timeout=timeout_s,
            check=False,
        )
        dt = time.monotonic() - t0
        killed = proc.returncode != 0
        first_err = ""
        for line in (proc.stdout + "\n" + proc.stderr).splitlines():
            if "error:" in line:
                first_err = line.strip()
                break
        return (m.mutant_id, killed, dt, first_err or f"exit={proc.returncode}")
    finally:
        if tmp_path.exists():
            tmp_path.unlink()


def main(argv: list[str] | None = None) -> int:
    default_lean = Path(__file__).resolve().parent.parent / "lean"
    parser = argparse.ArgumentParser(description="Run fail-closed Lean 4 mutation suite.")
    parser.add_argument("--lean-dir", type=Path, default=default_lean, help="Lake workspace directory")
    parser.add_argument("--jobs", type=int, default=2, help="Parallel Lean kernel workers (default: 2)")
    parser.add_argument("--timeout", type=int, default=180, help="Per-mutant timeout in seconds")
    parser.add_argument("--dry-run", action="store_true", help="Verify all mutant targets match uniquely without running Lean")
    args = parser.parse_args(argv)

    lean_dir = args.lean_dir.resolve()
    if args.dry_run:
        for m in MUTANTS:
            validate_mutant_target(lean_dir, m)
            print(f"  [DRY-OK] {m.mutant_id}: {m.filename} ({m.description})")
        print(f"LEAN_MUTANTS_DRY_RUN_OK ({len(MUTANTS)}/{len(MUTANTS)})")
        return 0

    print(f"Running {len(MUTANTS)} fail-closed Lean 4 mutants in {lean_dir} (jobs={args.jobs})...")
    t_start = time.monotonic()
    results: dict[str, tuple[bool, float, str]] = {}
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
        futs = {pool.submit(run_one_mutant, lean_dir, m, args.timeout): m for m in MUTANTS}
        for fut in as_completed(futs):
            mid, killed, dt, detail = fut.result()
            results[mid] = (killed, dt, detail)

    killed_count = 0
    for m in MUTANTS:
        killed, dt, detail = results[m.mutant_id]
        status = "KILLED" if killed else "SURVIVED"
        if killed:
            killed_count += 1
        print(f"  [{status}] {m.mutant_id} ({dt:.1f}s) — {m.description}")
        if not killed:
            print(f"    ERROR: Mutant compiled cleanly! {detail}", file=sys.stderr)

    elapsed = time.monotonic() - t_start
    if killed_count != len(MUTANTS):
        print(
            f"LEAN_MUTANTS_FAILED ({killed_count}/{len(MUTANTS)} killed, {elapsed:.1f}s)",
            file=sys.stderr,
        )
        return 1

    print(f"ALL_LEAN_MUTANTS_KILLED ({killed_count}/{len(MUTANTS)}, {elapsed:.1f}s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
