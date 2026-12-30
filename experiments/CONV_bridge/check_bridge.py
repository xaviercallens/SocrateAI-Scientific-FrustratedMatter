#!/usr/bin/env python3
"""Checks of the bridge between the dual certificate and the Born-space vectors.

    python3 check_bridge.py --source   # provenance only: no Lean needed
    python3 check_bridge.py            # provenance, build, axioms, mutants (Lean and Mathlib cache needed)

A mutant counts as refused only if the unmodified file compiles under the same command, and if Lean's
messages are errors in the mutant itself, not a missing import. A refusal shows that the proof does not
carry over to the false statement; it is not a proof that the statement is false.
"""
from __future__ import annotations

import argparse
import hashlib
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LEAN = HERE / "lean"
SOURCE_SHA256 = "1b67a44bebac6511a1fbe50feb955c540ca9e9c1a6944d626bace313ed4d082a"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
THEOREMS = {
    "ConvergenceBridge.no_born_advantage_iff_certificate",
    "ConvergenceBridge.equal_weights_born_advantage",
}
MUTANTS = {
    "strict inequality (false: all vectors equal give equality)": (
        "bornValue N w a u ≤ signValue N w a) ↔",
        "bornValue N w a u < signValue N w a) ↔",
    ),
    "violated weight doubled on the dual side only (false for N = 2, w = 1, a = 1/2)": (
        "∀ φ : ℕ → ℝ, 0 ≤ Convergence.cycleForm N w a φ := by",
        "∀ φ : ℕ → ℝ, 0 ≤ Convergence.cycleForm N w (2 * a) φ := by",
    ),
    "corollary from one satisfied bond (false: a digon at equal weights is exact)": (
        "(N : ℕ) (hN : 2 ≤ N) (c : ℝ)",
        "(N : ℕ) (hN : 1 ≤ N) (c : ℝ)",
    ),
}


def sha_ok(data: bytes) -> bool:
    return hashlib.sha256(data).hexdigest() == SOURCE_SHA256


def lean(path: Path) -> tuple[int, str]:
    r = subprocess.run(["lake", "env", "lean", path.name], cwd=LEAN, capture_output=True, text=True)
    return r.returncode, r.stdout + r.stderr


def axioms_ok(output: str) -> bool:
    found = {
        name: {a.strip() for a in ax.split(",")}
        for name, ax in re.findall(r"'([^']+)' depends on axioms: \[([^\]]*)\]", output)
    }
    return set(found) == THEOREMS and all(ax <= ALLOWED for ax in found.values())


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", action="store_true", help="provenance check only")
    args = ap.parse_args()

    data = (LEAN / "SeriesCriterion.lean").read_bytes()
    if not sha_ok(data) or sha_ok(data + b"\n"):
        print("FAIL: SeriesCriterion.lean is not the pinned FrustratedOptimality file")
        return 1
    print("ok: SeriesCriterion.lean is the pinned FrustratedOptimality file, byte for byte")
    if args.source:
        return 0

    subprocess.run(["lake", "build"], cwd=LEAN, check=True)
    bridge = LEAN / "BornSeriesBridge.lean"
    text = bridge.read_text()
    if re.search(r"\b(sorry|admit|native_decide)\b|^\s*axiom\b", text, re.M):
        print("FAIL: forbidden token in the bridge")
        return 1
    rc, out = lean(bridge)
    print(out.strip())
    if rc != 0 or not axioms_ok(out):
        print("FAIL: the bridge does not compile, or its axioms are not the standard ones")
        return 1

    failed = False
    for i, (name, (old, new)) in enumerate(MUTANTS.items(), 1):
        if text.count(old) != 1:
            print(f"FAIL: target of mutant {i} found {text.count(old)} times")
            return 1
        tmp = LEAN / f"Mutant{i}.lean"
        try:
            tmp.write_text(text.replace(old, new))
            rc, out = lean(tmp)
        finally:
            tmp.unlink(missing_ok=True)
        refused = rc != 0 and f"{tmp.name}:" in out and "unknown module" not in out
        print(f"mutant {i}, {name}: {'refused' if refused else 'NOT REFUSED'}")
        failed |= not refused
    print("FAIL" if failed else "BRIDGE_CHECKS_PASSED")
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
