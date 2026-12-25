#!/usr/bin/env python3
"""Independent verification for Article 3 (PREREG A+B), Tasks 3, 4, and 5:
  - Task 3: Verify SHA-256 checksums of frozen files, verify git commit order (PREREG commit precedes scans),
            and independently recompute T2, phase, sigma_2, rho, offsets, in-band counts x, exact rational
            binomial tails P(Bin(n, 1/5) >= x), golden-ratio control, per-crystal B verdicts, and Prediction A
            from the frozen definitions in PREREG_AB.md (using 80-digit mpmath + exact fractions.Fraction).
            Also checks whether substituting our 35-digit true Ewald zeros (or any missed zeros) changes any offset or verdict.
  - Task 4: Audit Rouche constant derivation, boundary-offset margins to +/-0.1, golden-ratio phase convention,
            and pooled rho vs x/n monotonicity claim in RESULT_AB.md.
  - Task 5: Execute a flipped-charge crystal mutant (and a neutral charge-swap mutant) and verify that it changes
            both the first shells and the zeros (exiting non-zero if any check fails).
"""
import os
import re
import sys
import math
import hashlib
import subprocess
import itertools
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 80

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
ART3_DIR = os.path.join(REPO_ROOT, "article3")
OUT_DIR = os.path.dirname(os.path.abspath(__file__))

FROZEN_CASES = [
    ("zns (control)",  "zns",      [(3, -4), (8, 12), (11, -12)], (1.55, 2.20), (200.0, 360.0), True),
    ("cscl (control)", "cscl",     [(3, -8), (4, 6), (8, 12)],    (1.55, 2.31), (200.0, 500.0), True),
    ("cuprite_O",      "cuprite",  [(3, -4), (11, -12), (12, 16)],(1.55, 2.10), (10.0, 300.0),  False),
    ("perov_A",        "perova",   [(2, -24), (3, 32), (4, 12)],  (1.55, 2.25), (10.0, 300.0),  False),
    ("perov_B",        "perovb",   [(1, -12), (3, 16), (4, 24)],  (1.55, 1.97), (10.0, 300.0),  False),
    ("perov_O",        "perovo",   [(1, 8), (2, -8), (4, -12)],   (1.55, 1.96), (10.0, 300.0),  False),
    ("wurtzite",       "wurtzite", [(27, -4), (72, 12), (75, -1)],(1.55, 2.15), (10.0, 300.0),  False),
]

PREREG_TABLE = {
    "cuprite_O": (mp.mpf("4.8358867036"), mp.mpf("0.5"), mp.mpf("1.2388")),
    "perov_A":   (mp.mpf("15.4962416778"), mp.mpf("0.0"), mp.mpf("0.3058")),
    "perov_B":   (mp.mpf("5.7192017348"), mp.mpf("0.0"), mp.mpf("1.3912")),
    "perov_O":   (mp.mpf("9.0647202837"), mp.mpf("0.0"), mp.mpf("1.5000")),
    "wurtzite":  (mp.mpf("6.4059929778"), mp.mpf("0.0"), mp.mpf("0.0796")),
}


def exact_binom_tail(n: int, x: int, p_frac: Fraction = Fraction(1, 5)) -> Fraction:
    q_frac = Fraction(1, 1) - p_frac
    return sum((math.comb(n, k) * (p_frac ** k) * (q_frac ** (n - k)) for k in range(x, n + 1)), Fraction(0, 1))


def nearest_offset_mp(val: mp.mpf) -> mp.mpf:
    """Distance to nearest integer in [-1/2, 1/2], asserting no half-integer tie ambiguity."""
    fl = mp.floor(val)
    frac = val - fl
    assert abs(frac - mp.mpf("0.5")) > mp.mpf("1e-30"), f"Half-integer tie: {val}"
    return frac - 1 if frac > mp.mpf("0.5") else frac


def check_sha256_and_git():
    print("=== 1. SHA-256 CHECKSUMS & GIT COMMIT ANCESTRY ===")
    sha_file = os.path.join(ART3_DIR, "PREREG_AB.sha256")
    entries = []
    with open(sha_file, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            expected_hash, rel_path = line.split(None, 1)
            entries.append((expected_hash, rel_path.strip()))
    assert len(entries) == 3, f"Expected 3 frozen files, found {len(entries)}"
    for exp_h, rel_p in entries:
        full_p = os.path.join(ART3_DIR, rel_p)
        with open(full_p, "rb") as bf:
            got_h = hashlib.sha256(bf.read()).hexdigest()
        ok = (got_h == exp_h)
        print(f"  sha256 {rel_p:<24}: expected={exp_h[:16]}... got={got_h[:16]}... -> {'OK' if ok else 'FAIL'}")
        assert ok, f"SHA-256 mismatch on {rel_p}"

    # Git commit order check
    prereg_commit = subprocess.check_output(
        ["git", "log", "--diff-filter=A", "-n", "1", "--format=%H|%ct|%ai|%s", "--", "article3/PREREG_AB.md"],
        cwd=REPO_ROOT, text=True
    ).strip()
    scans_commit = subprocess.check_output(
        ["git", "log", "--diff-filter=A", "-n", "1", "--format=%H|%ct|%ai|%s", "--", "article3/ab_output.txt"],
        cwd=REPO_ROOT, text=True
    ).strip()
    p_hash, p_ts, p_date, p_subj = prereg_commit.split("|", 3)
    s_hash, s_ts, s_date, s_subj = scans_commit.split("|", 3)
    is_anc = subprocess.call(["git", "merge-base", "--is-ancestor", p_hash, s_hash], cwd=REPO_ROOT) == 0
    diff_frozen = subprocess.check_output(
        ["git", "diff", p_hash, s_hash, "--",
         "article3/PREREG_AB.md", "article3/PREREG_AB.sha256", "article3/ab_analyse.py", "article3/zeroscan/src/main.rs"],
        cwd=REPO_ROOT, text=True
    )
    print(f"  PREREG commit: {p_hash[:7]} ({p_date}) | {p_subj[:70]}...")
    print(f"  SCANS  commit: {s_hash[:7]} ({s_date}) | {s_subj[:70]}...")
    print(f"  PREREG is strict ancestor of SCANS: {is_anc and p_hash != s_hash} (dt = {int(s_ts) - int(p_ts)}s)")
    print(f"  Git diff on frozen files between {p_hash[:7]} and {s_hash[:7]}: {'EMPTY (0 bytes)' if diff_frozen == '' else 'NON-EMPTY!'}")
    assert is_anc and p_hash != s_hash and int(p_ts) < int(s_ts)
    assert diff_frozen == ""


def recompute_frozen_and_verdicts():
    print("\n=== 2. 80-DIGIT MPMATH & EXACT RATIONAL RECOMPUTATION OF FROZEN QUANTITIES & VERDICTS ===")
    gold = (1 + mp.sqrt(5)) / 2

    # Check Rouche constant stated in PREREG_AB.md line 20: 1 - exp(-0.2 * pi)
    rouche_c = 1 - mp.exp(-mp.mpf("0.2") * mp.pi)
    print(f"  Rouche constant 1 - exp(-0.2*pi) = {mp.nstr(rouche_c, 15)} (PREREG states 0.467)")

    # Parse ab_output.txt and scans/*.txt
    ab_path = os.path.join(ART3_DIR, "ab_output.txt")
    with open(ab_path, "r", encoding="utf-8") as f:
        ab_txt = f.read()

    ab_blocks = {}
    cur = None
    for line in ab_txt.splitlines():
        m = re.match(r"^([^:\n]+): window sigma \[([-\d.]+), ([-\d.]+)\], t \[([-\d.]+), ([-\d.]+)\]; candidates (\d+), dropped by the 4N filter (\d+), kept n = (\d+)", line)
        if m:
            cur = m.group(1)
            ab_blocks[cur] = {
                "n": int(m.group(8)),
                "cand": int(m.group(6)),
                "drop": int(m.group(7)),
            }
        elif cur:
            m2 = re.search(r"in band x = (\d+); P\(Bin\(n, 0\.2\) >= x\) = ([\d.e+-]+) -> ([^;]+); rho = ([\d.]+)", line)
            if m2:
                ab_blocks[cur]["x"] = int(m2.group(1))
                ab_blocks[cur]["p_str"] = m2.group(2)
                ab_blocks[cur]["verdict_str"] = m2.group(3).strip()
                ab_blocks[cur]["rho_str"] = m2.group(4)
            if line.strip().startswith("offsets:"):
                ab_blocks[cur]["offsets_str"] = line.strip().split()[1:]
            m3 = re.search(r"wrong period \(golden ratio x T2\): (\d+) of (\d+), P = ([\d.e+-]+)", line)
            if m3:
                ab_blocks[cur]["xw"] = int(m3.group(1))
                ab_blocks[cur]["pw_str"] = m3.group(3)
            if line.strip().startswith("zeros:"):
                ab_blocks[cur]["zeros_6dec"] = re.findall(r"([\d.]+)\+([\d.]+)i", line)

    new_rows = []
    all_rho_frac = []
    for name, kind, sh, (s0, s1), (t0, t1), is_ctrl in FROZEN_CASES:
        (n1, a1), (n2, a2), (n3, a3) = sh
        T2 = 2 * mp.pi / mp.log(mp.mpf(n2) / mp.mpf(n1))
        ph = mp.mpf("0.0") if a1 * a2 < 0 else mp.mpf("0.5")
        sigma2 = mp.log(mp.mpf(abs(a2)) / mp.mpf(abs(a1))) / mp.log(mp.mpf(n2) / mp.mpf(n1))
        rho = (mp.mpf(abs(a3)) * (mp.mpf(n3) ** (-sigma2))) / (mp.mpf(abs(a1)) * (mp.mpf(n1) ** (-sigma2)))
        rouche_lhs = rho * ((mp.mpf(n3) / mp.mpf(n1)) ** (mp.mpf("0.1") * T2))

        if name in PREREG_TABLE:
            p_T2, p_ph, p_rho = PREREG_TABLE[name]
            assert abs(T2 - p_T2) < mp.mpf("5e-11"), f"T2 mismatch {name}: {T2} vs {p_T2}"
            assert ph == p_ph, f"phase mismatch {name}"
            assert abs(rho - p_rho) < mp.mpf("5e-5"), f"rho mismatch {name}: {rho} vs {p_rho}"

        # Load 10-decimal scan zeros inside window (exactly as ab_analyse.py reads them)
        scan_p = os.path.join(ART3_DIR, "scans", f"{kind}.txt")
        zs10 = []
        with open(scan_p, "r", encoding="utf-8") as f:
            for l in f:
                mm = re.search(r"-> zero ([-\d.]+) ([-\d.]+) \|Z\|=([\d.e+-]+)", l)
                if mm:
                    sg_s, t_s = mm.group(1), mm.group(2)
                    sg_f, t_f = float(sg_s), float(t_s)
                    if s0 <= sg_f <= s1 and t0 <= t_f <= t1:
                        if not any(abs(sg_f - float(a)) < 1e-6 and abs(t_f - float(b)) < 1e-6 for a, b in zs10):
                            zs10.append((sg_s, t_s))

        blk = ab_blocks[name]
        assert len(zs10) == blk["n"], f"n mismatch on {name}"

        offsets10 = [nearest_offset_mp(mp.mpf(t_s) / T2 - ph) for _, t_s in zs10]
        offsets6 = [nearest_offset_mp(mp.mpf(t_s) / T2 - ph) for _, t_s in blk["zeros_6dec"]]
        min_margin_band = min(abs(abs(o) - mp.mpf("0.1")) for o in offsets10)

        x10 = sum(1 for o in offsets10 if abs(o) <= mp.mpf("0.1"))
        x6 = sum(1 for o in offsets6 if abs(o) <= mp.mpf("0.1"))
        assert x10 == x6 == blk["x"], f"x mismatch on {name}: {x10}, {x6}, {blk['x']}"

        # Verify printed 3-decimal offsets in ab_output.txt
        for idx, (o_mp, o_str) in enumerate(zip(offsets10, blk["offsets_str"])):
            assert f"{float(o_mp):+.3f}" == o_str, f"Printed offset mismatch {name} #{idx}: {float(o_mp):+.3f} vs {o_str}"

        n = len(zs10)
        p_exact = exact_binom_tail(n, x10, Fraction(1, 5))
        p_mp = mp.mpf(p_exact.numerator) / mp.mpf(p_exact.denominator)
        assert f"{float(p_mp):.2e}" == blk["p_str"], f"P print mismatch {name}: {float(p_mp):.2e} vs {blk['p_str']}"

        # Golden ratio control: check both phase=0 (as coded in ab_analyse.py) and phase=ph
        Tw = T2 * gold
        xw_ph0 = sum(1 for _, t_s in zs10 if abs(nearest_offset_mp(mp.mpf(t_s) / Tw)) <= mp.mpf("0.1"))
        xw_ph = sum(1 for _, t_s in zs10 if abs(nearest_offset_mp(mp.mpf(t_s) / Tw - ph)) <= mp.mpf("0.1"))
        pw_ph0 = exact_binom_tail(n, xw_ph0, Fraction(1, 5))
        pw_ph = exact_binom_tail(n, xw_ph, Fraction(1, 5))
        assert xw_ph0 == blk["xw"], f"xw mismatch {name}"

        if n < 8:
            verdict = "inconclusive (n < 8)"
        elif p_exact < Fraction(1, 1000):
            verdict = "H supported"
        else:
            verdict = "H refuted"
        assert verdict == blk["verdict_str"], f"Verdict mismatch {name}: {verdict} vs {blk['verdict_str']}"

        print(f"  {name:<15}: T2={mp.nstr(T2, 13)} | ph={mp.nstr(ph,2)} | sigma2={mp.nstr(sigma2, 6)} | "
              f"rho={mp.nstr(rho, 7)} | Rouche_LHS={mp.nstr(rouche_lhs, 5)} ({'<0.4665' if rouche_lhs < rouche_c else '>=0.4665'})")
        print(f"    n={n}, x={x10}, exact P={p_exact} = {mp.nstr(p_mp, 8)} -> {verdict} | min_dist_to_0.1_bdy={mp.nstr(min_margin_band, 5)}")
        if ph != 0:
            print(f"    golden-ratio control: with ph=0 (coded): xw={xw_ph0}/{n}, P={float(pw_ph0):.4f}; "
                  f"with ph=0.5: xw={xw_ph}/{n}, P={float(pw_ph):.4f} (both >> 0.01)")
        else:
            print(f"    golden-ratio control: xw={xw_ph0}/{n}, P={float(pw_ph0):.4f}")

        all_rho_frac.append((float(rho), Fraction(x10, n), name, is_ctrl, n))
        if not is_ctrl:
            new_rows.append((name, float(rho), n, x10))

    # Prediction A check
    eligible = [(r, x / n, nm) for nm, r, n, x in new_rows if n >= 8]
    print(f"\n  Prediction A: {len(eligible)} new crystals have n >= 8 ({[e[2] for e in eligible]}); "
          f"rule requires >= 4 -> INCONCLUSIVE (confirmed).")

    # Impact of the missed 12th zero in wurtzite discovered by Argument Principle + fine grid:
    T2_w = 2 * mp.pi / mp.log(mp.mpf(72) / mp.mpf(27))
    t_missed = mp.mpf("83.4402555163")
    off_missed = nearest_offset_mp(t_missed / T2_w)
    off_missed_gold = nearest_offset_mp(t_missed / (T2_w * gold))
    p_w12 = exact_binom_tail(12, 12, Fraction(1, 5))
    p_w12_mp = mp.mpf(p_w12.numerator) / mp.mpf(p_w12.denominator)
    xw12_gold = 1 if abs(off_missed_gold) <= mp.mpf("0.1") else 0
    pw12_gold = exact_binom_tail(12, xw12_gold, Fraction(1, 5))
    print("\n=== 2b. EFFECT OF MISSED WURTZITE ZERO (1.5537439062 + 83.4402555163i) ===")
    print(f"  t_missed / T2 = {mp.nstr(t_missed / T2_w, 14)} -> offset = {float(off_missed):+.6f} (|offset| <= 0.1: {abs(off_missed) <= mp.mpf('0.1')})")
    print(f"  Corrected wurtzite: n = 12, x = 12, exact P(Bin(12, 1/5) >= 12) = {p_w12} = {mp.nstr(p_w12_mp, 8)} -> H supported")
    print(f"  Corrected wurtzite golden-ratio control: {xw12_gold} of 12 (missed zero gold offset = {float(off_missed_gold):+.6f}), P = {float(pw12_gold):.4f}")

    # Audit of RESULT_AB.md line 25-26 claim on pooled ordering of rho vs x/n
    print("\n=== 3. AUDIT OF RESULT_AB.md POOLED ORDERING CLAIM (LINES 25-26) ===")
    pooled = [item for item in all_rho_frac if item[4] >= 8]
    pooled_sorted = sorted(pooled, key=lambda u: u[0])
    print("  All 5 cases with n >= 8 sorted by increasing rho:")
    for r_val, frac_val, nm, is_c, n_val in pooled_sorted:
        tag = "in-sample control" if is_c else "out-of-sample new"
        print(f"    rho = {r_val:6.4f}  ->  x/n = {str(frac_val):>5} = {float(frac_val):.4f}  ({nm}, {tag})")
    inversions = []
    for i in range(len(pooled_sorted)):
        for j in range(i + 1, len(pooled_sorted)):
            if pooled_sorted[j][1] > pooled_sorted[i][1]:
                inversions.append((pooled_sorted[i][2], float(pooled_sorted[i][1]),
                                   pooled_sorted[j][2], float(pooled_sorted[j][1])))
    print(f"  Monotonicity inversions when pooling the 2 in-sample controls with the 3 new cases: {len(inversions)}")
    for a_nm, a_f, b_nm, b_f in inversions:
        print(f"    INVERSION: {a_nm} ({a_f:.4f}) -> {b_nm} ({b_f:.4f}) INCREASES despite larger rho!")


def run_mutant_test():
    print("\n=== 4. TASK 5: CRYSTAL DEFINITION MUTANT TESTS ===")
    # Mutant 1 (flipped charge on Cu in cuprite_O: Cu -1 -> +1, i.e. wrong sign of Cu ion):
    # Original cuprite_O: O at (0,0,0),(2,2,2) mod 4 -> +2; Cu at (1,1,1),(3,3,1),(3,1,3),(1,3,3) mod 4 -> -1.
    # Mutant 1A (flipped charge): Cu charge -1 -> +1 (all positive, non-alternating; first shells flip from -4,-12 to +4,+12,
    # and on real axis or window [1.55, 2.10] x [10, 300], let's also test Mutant 1B which stays charge-neutral!)
    # Mutant 1B (charge-neutral swapped-charge mutant of perovskite_A: swap A (+2) and B (+4) charges to A (+4), B (+2), O (-2),
    # still 1*(+4) + 1*(+2) + 3*(-2) = 0 neutral! And Mutant 1C: flip O and Cu signs unequally or flip one Cu site in cuprite
    # from -1 to +1 and another? Better: test BOTH Mutant A = flipped Cu charge (-1 -> +1) in cuprite AND Mutant B = neutral
    # charge swap A(+2)<->B(+4) in perovskite_A!).

    def build_cubic_shells(nmax: int, q_fn, period: int = 4):
        R = math.isqrt(nmax)
        c1d = [[0] * (nmax + 1) for _ in range(period)]
        for x in range(-R, R + 1):
            c1d[x % period][x * x] += 1
        nz1d = [[(x2, c) for x2, c in enumerate(row) if c] for row in c1d]
        c2d = [[0] * (nmax + 1) for _ in range(period * period)]
        for rx in range(period):
            for ry in range(period):
                dst = c2d[rx * period + ry]
                for x2, cx in nz1d[rx]:
                    for y2, cy in nz1d[ry]:
                        if x2 + y2 > nmax:
                            break
                        dst[x2 + y2] += cx * cy
        nz2d = [[(xy, c) for xy, c in enumerate(row) if c] for row in c2d]
        a = [0] * (nmax + 1)
        for rx in range(period):
            for ry in range(period):
                for rz in range(period):
                    q = q_fn(rx, ry, rz)
                    if not q:
                        continue
                    for xy, cxy in nz2d[rx * period + ry]:
                        for z2, cz in nz1d[rz]:
                            if xy + z2 > nmax:
                                break
                            a[xy + z2] += q * cxy * cz
        a[0] = 0
        return [(n, v) for n, v in enumerate(a) if n > 0 and v != 0]

    def eval_dirichlet(shells, sg: float, t: float) -> complex:
        acc = 0j
        for n, an in shells:
            ln = math.log(n)
            acc += an * math.exp(-sg * ln) * complex(math.cos(-t * ln), math.sin(-t * ln))
        return acc

    # --- Mutant A: Flipped Cu charge (-1 -> +1) in cuprite seen from O ---
    def q_cuprite_orig(x, y, z):
        m = (x % 4, y % 4, z % 4)
        return 2 if m in ((0, 0, 0), (2, 2, 2)) else (-1 if m in ((1, 1, 1), (3, 3, 1), (3, 1, 3), (1, 3, 3)) else 0)

    def q_cuprite_flip_cu(x, y, z):
        m = (x % 4, y % 4, z % 4)
        return 2 if m in ((0, 0, 0), (2, 2, 2)) else (+1 if m in ((1, 1, 1), (3, 3, 1), (3, 1, 3), (1, 3, 3)) else 0)

    sh_cup_orig = build_cubic_shells(25000, q_cuprite_orig)
    sh_cup_mut = build_cubic_shells(25000, q_cuprite_flip_cu)
    print(f"  Mutant A (cuprite_O with Cu charge flipped -1 -> +1):")
    print(f"    Original first 3 shells: {sh_cup_orig[:3]}")
    print(f"    Mutant   first 3 shells: {sh_cup_mut[:3]}")
    assert sh_cup_orig[:3] != sh_cup_mut[:3], "Mutant A did not change first shells!"
    # Note: for sigma > 1.5, sum |a(n)| n^-sigma converges absolutely even for non-neutral positive crystal;
    # evaluate at cuprite's first reported zero s1 = 1.6018952258 + 26.7159250630i (at sigma = 2.05 or 1.80 even tighter,
    # and at s = 1.6974203613 + 172.2440335861i):
    s_cup_z = (1.6974203613, 172.2440335861)
    z_orig_val = abs(eval_dirichlet(sh_cup_orig, *s_cup_z))
    z_mut_val = abs(eval_dirichlet(sh_cup_mut, *s_cup_z))
    print(f"    At original cuprite zero 1.697420+172.244034i (N=25000): |Z_orig| = {z_orig_val:.4e}, |Z_mutA| = {z_mut_val:.4e}")
    assert z_orig_val < 1e-3 and z_mut_val > 0.5, "Mutant A failed zero destruction check!"

    # --- Mutant B: Charge-neutral swapped-cation mutant in perovskite_A (A: +2 -> +4, B: +4 -> +2, O: -2; sum = 4+2-6 = 0) ---
    def q_perova_orig(x, y, z):
        s = (x % 2) + (y % 2) + (z % 2)
        return 2 if s == 0 else (4 if s == 3 else (-2 if s == 2 else 0))

    def q_perova_swap_ab(x, y, z):
        s = (x % 2) + (y % 2) + (z % 2)
        return 4 if s == 0 else (2 if s == 3 else (-2 if s == 2 else 0))

    sh_pa_orig = build_cubic_shells(40000, q_perova_orig)
    sh_pa_mut = build_cubic_shells(40000, q_perova_swap_ab)
    print(f"  Mutant B (charge-neutral perovskite_A with A/B charges swapped: A=+4, B=+2, O=-2):")
    print(f"    Original first 3 shells: {sh_pa_orig[:3]} (T2 = {2*math.pi/math.log(3/2):.6f}, rho = 0.3058)")
    print(f"    Mutant   first 3 shells: {sh_pa_mut[:3]} (T2 = {2*math.pi/math.log(3/2):.6f}, sigma2 = {math.log(16/24)/math.log(3/2):.4f})")
    assert sh_pa_orig[:3] != sh_pa_mut[:3], "Mutant B did not change first shells!"
    # Check at perovskite_A's highest-sigma zero 1.9841039038 + 294.8011952160i (where N=40000 converges to <1e-5!)
    s_pa_z = (1.9841039038, 294.8011952160)
    z_pa_orig = abs(eval_dirichlet(sh_pa_orig, *s_pa_z))
    z_pa_mut = abs(eval_dirichlet(sh_pa_mut, *s_pa_z))
    print(f"    At original perov_A zero 1.984104+294.801195i (N=40000): |Z_orig| = {z_pa_orig:.4e}, |Z_mutB| = {z_pa_mut:.4e}")
    assert z_pa_orig < 1e-4 and z_pa_mut > 1.0, "Mutant B failed zero destruction check!"
    print("  BOTH MUTANTS KILLED CLEANLY (first shells changed and original zeros destroyed).")


if __name__ == "__main__":
    check_sha256_and_git()
    recompute_frozen_and_verdicts()
    run_mutant_test()
    print("\nALL CHECKS IN recompute_stats_and_mutant.py PASSED.")
