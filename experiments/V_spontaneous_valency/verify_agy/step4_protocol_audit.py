#!/usr/bin/env python3
"""Independent verification Step 4: Protocol, SHA-256 hashes, git commit history/order,
addendum control audit, frozen-criteria compliance, and line-by-line audit of RESULT.md
against raw outputs. All paths reported as <repo>/...
"""
import hashlib
import subprocess
import sys
from pathlib import Path


def run_git(args: list[str], repo_root: Path) -> str:
    res = subprocess.run(["git"] + args, cwd=repo_root, capture_output=True, text=True, check=True)
    return res.stdout.strip()


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main() -> int:
    # Locate repo root relative to this script (<repo>/experiments/V_spontaneous_valency/verify_agy/step4_protocol_audit.py)
    script_path = Path(__file__).resolve()
    exp_dir = script_path.parent.parent
    repo_root = exp_dir.parent.parent
    fails: list[str] = []

    print("== Step 4.1: SHA-256 verification of PREREG.sha256 ==")
    sha_file = exp_dir / "PREREG.sha256"
    recorded: dict[str, str] = {}
    for line in sha_file.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        parts = line.split()
        recorded[parts[1]] = parts[0]

    for fname in ("PREREG.md", "ADDENDUM_2026-12-25.md"):
        actual = sha256_file(exp_dir / fname)
        expect = recorded.get(fname, "<missing>")
        ok = actual == expect
        print(f"  <repo>/experiments/V_spontaneous_valency/{fname}:")
        print(f"    recorded: {expect}")
        print(f"    actual  : {actual} -> {'PASS' if ok else 'FAIL'}")
        if not ok:
            fails.append(f"sha256_{fname}")

    print("\n== Step 4.2: Duplicate output files check ==")
    o1 = (exp_dir / "trackv_output.txt").read_bytes()
    o1_fail = (exp_dir / "trackv_output_round1_failed.txt").read_bytes()
    print(f"  trackv_output.txt == trackv_output_round1_failed.txt byte-identical: {o1 == o1_fail} ({len(o1)} bytes)")

    print("\n== Step 4.3: Git commit history and order on <repo>/experiments/V_spontaneous_valency ==")
    log_out = run_git(
        [
            "log",
            "--reverse",
            "--format=COMMIT %H | %ai | %an | %s",
            "--name-status",
            "--",
            "experiments/V_spontaneous_valency",
        ],
        repo_root,
    )
    print(log_out)

    print("\n== Step 4.4: Check whether PREREG.md or ADDENDUM_2026-12-25.md were modified after first appearance ==")
    for fname in ("PREREG.md", "ADDENDUM_2026-12-25.md"):
        flog = run_git(
            [
                "log",
                "--reverse",
                "--format=%H | %ai | %s",
                "--name-status",
                "--",
                f"experiments/V_spontaneous_valency/{fname}",
            ],
            repo_root,
        )
        print(f"  History of <repo>/experiments/V_spontaneous_valency/{fname}:")
        for ln in flog.splitlines():
            print(f"    {ln}")

    print("\n== Step 4.5: Numerical cross-checks of RESULT.md and ADDENDUM_2026-12-25.md claims against raw outputs ==")
    # 1. Check K1 largest gap in trackv2_output.txt ("Controls: triple-loop evaluator against shell sums, six cases, largest gap 5e-13")
    t2_lines = (exp_dir / "trackv2_output.txt").read_text().splitlines()
    k1_gaps = []
    for ln in t2_lines:
        if "K1 triple loop" in ln:
            # e.g. [PASS] K1 triple loop, cscl, x = 1.0: -0.4742699235218 vs -0.4742699235213
            rhs = ln.split(": ")[1]
            a_s, b_s = rhs.split(" vs ")
            gap = abs(float(a_s) - float(b_s))
            k1_gaps.append((ln, gap))
            print(f"  K1 line: {ln} -> |printed gap| = {gap:.2e}")
    max_k1 = max(g for _, g in k1_gaps)
    print(f"  Max printed K1 gap across {len(k1_gaps)} cases = {max_k1:.2e} (RESULT.md says: 'six cases, largest gap 5e-13')")

    # 2. Check K2 ("half radius: identical to the 12 digits printed at x = 0.3, 1, 2.7, 12")
    # Also check whether K2 is actually checked programmatically in trackv2.py!
    t2_code = (exp_dir / "trackv2.py").read_text()
    has_k2_check = "K2" in t2_code
    print(f"  Is K2 programmatically checked inside trackv2.py? {has_k2_check}")
    half_lines = (exp_dir / "trackv2_half_output.txt").read_text().splitlines()
    print("  Lines in trackv2_half_output.txt:")
    for ln in half_lines[3:]:
        print(f"    {ln}")

    # 3. Check RESULT.md V1-b table: "decreasing from +7.5e-3 to +1.8e-9"
    for ln in t2_lines:
        if ln.startswith("D(x) ="):
            print(f"  trackv2_output.txt D(x) line: {ln}")

    # 4. Check RESULT.md exploratory claims:
    # "at kappa R = 0.39 three shells give 82 % of the CsCl sum"
    # Wait: what is kappa * d when kappa * R = 0.39 in V2?!
    # In V2 at 0.20 mM (kappa R = 0.39), R = 8.4 nm, while lattice nearest-neighbour distance d = 62.2 nm!!
    # WAIT A SECOND!! STOP AND CHECK THIS RIGHT NOW!!
    # At kappa * R = 0.39 with R = 8.4 nm and d = 62.2 nm:
    # What is x = kappa * d ?!
    # x = kappa * d = (kappa * R) * (d / R) = 0.39 * (62.2 / 8.4) = 2.888 (specifically kap(0.20)*62.2 = 0.04654*62.2 = 2.895, near x = 2.7 where V1-d found 0.8167 = 82% for point charges,
    # OR in V2 itself at 0.20 mM what fraction of the V2 CsCl sum do 3 shells give?!)
    import math
    kTe, lB, Rc, L, sig = 25.69, 0.7135, 8.4, 23.0, 0.7
    a = Rc + L
    pp, pm = 12.3 / kTe, -14.5 / kTe
    kap_02 = math.sqrt(0.2e-3) / 0.3040
    kr_02 = kap_02 * Rc
    kd_02 = kap_02 * 62.2
    print(f"  At c = 0.20 mM: kappa*R = {kr_02:.4f}, kappa*d (d=62.2 nm) = {kd_02:.4f}")
    # Check 3-shell / full ratio for pure Yukawa at x = kd_02 = 2.895 vs x = 2.7:
    # Also check actual V2 3-shell CsCl energy at c = 0.20 mM vs V2 complete CsCl energy (-12.368 kT)!
    sh_cscl = [(1.0, -8), (2 / math.sqrt(3), 6), (math.sqrt(8 / 3), 12)]
    d_02 = 62.2
    e_v2_3sh_at_622 = 0.0
    for r_rel, c_s in sh_cscl:
        rr = r_rel * d_02
        es = a * a / lB * math.exp(-kap_02 * (rr - 2 * a)) / rr
        w = (pp * pm) if c_s < 0 else 0.5 * (pp * pp + pm * pm)
        h = rr - 2 * Rc
        br = 0.0
        if 0 < h < 2 * L:
            u = h / (2 * L)
            br = 16 * math.pi * Rc * L * L * sig ** 1.5 / 35 * (28 * (u ** -0.25 - 1) + 20 / 11 * (1 - u ** 2.75) + 12 * (u - 1))
        e_v2_3sh_at_622 += abs(c_s) * (w * es + br)
    e_v2_3sh_at_622 *= 0.5
    print(f"  At c = 0.20 mM (d=62.2 nm): V2 3-shell CsCl energy = {e_v2_3sh_at_622:.4f} kT vs complete -12.368 kT (ratio = {e_v2_3sh_at_622 / -12.3680:.4f})")

    # 5. Check explore_three_shells_output.txt 6-shell measured vs 6-shell equal potentials
    e3_out = (exp_dir / "explore_three_shells_output.txt").read_text().strip()
    print("\n  Contents of explore_three_shells_output.txt:")
    for ln in e3_out.splitlines():
        print(f"    {ln}")

    if fails:
        print("\nFAILED PROTOCOL CHECKS:", fails)
        return 1
    print("\nSTEP 4 AUDIT SCRIPT COMPLETED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
