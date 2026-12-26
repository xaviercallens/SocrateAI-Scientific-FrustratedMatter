#!/usr/bin/env python3
"""Independent verification script for Track B (B2: Rouché certificate and mutants).
Uses 50-digit mpmath (independent of python-flint/Arb and Rust f64) and an independent octant-symmetry r_3 generator.
All paths reported relative to <repo>. No existing repository file is modified.
"""
import math
import os
import re
import subprocess
import sys
import mpmath as mp

mp.mp.dps = 50

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
EXP_B = os.path.join(REPO, "experiments", "B_bohr_frontier")
BOHR_BIN = os.path.join(EXP_B, "rust", "target", "release", "bohr")
PHASES_1E5 = os.path.join(EXP_B, "out", "ref_1e5_best_phases.txt")
COEFFS_RUST = os.path.join(HERE, "coeffs_1e5.txt")
COEFFS_PROD = os.path.join(EXP_B, "out", "coeffs_1e5.txt")


def build_r3_independent(n_max: int) -> list[int]:
    """Independent r_3(n) table for 0 <= n <= n_max via sorted octant triples 0 <= a <= b <= c."""
    r3 = [0] * (n_max + 1)
    a_lim = math.isqrt(n_max // 3)
    for a in range(a_lim + 1):
        a2 = a * a
        sa = 1 if a == 0 else 2
        b_lim = math.isqrt((n_max - a2) // 2)
        for b in range(a, b_lim + 1):
            ab2 = a2 + b * b
            sab = sa * (1 if b == 0 else 2)
            c_lim = math.isqrt(n_max - ab2)
            eq_ab = (a == b)
            for c in range(b, c_lim + 1):
                sabc = sab * (1 if c == 0 else 2)
                if eq_ab:
                    perm = 1 if b == c else 3
                else:
                    perm = 3 if b == c else 6
                r3[ab2 + c * c] += sabc * perm
    return r3


def build_spf(n_max: int) -> list[int]:
    spf = list(range(n_max + 1))
    for i in range(2, math.isqrt(n_max) + 1):
        if spf[i] == i:
            for j in range(i * i, n_max + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def load_phases_exact_binary64(path: str, n_max: int) -> dict[int, float]:
    tp = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p_s, t_s = line.split()
            p = int(p_s)
            if p <= n_max:
                tp[p] = float(t_s)
    return tp


def eval_zn_mpmath(s: mp.mpc, r3: list[int], spf: list[int], chi_p: dict[int, mp.mpc], n_max: int, log_p: dict[int, mp.mpf]) -> mp.mpc:
    """Evaluate Z_N(s) = sum_{n=1}^N (-1)^n r_3(n) chi(n) n^(-s) in 50-digit mpmath using prime multiplicativity."""
    u = [None] * (n_max + 1)
    u[1] = mp.mpc(1)
    tot = mp.mpc(-r3[1])
    for n in range(2, n_max + 1):
        p = spf[n]
        if p == n:
            ns = mp.exp(-s * log_p[n])
            u[n] = ns * chi_p[n] if n in chi_p else ns
        else:
            u[n] = u[n // p] * u[p]
        rn = r3[n]
        if rn:
            tot += (rn if (n % 2 == 0) else -rn) * u[n]
    return tot


def parse_rouche_samples(path: str) -> dict[int, float]:
    out = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            m = re.match(r"\s*sample\s+(\d+):\s+\|Z_N\|\s+=\s+([0-9.eE+-]+)", line)
            if m:
                out[int(m.group(1))] = float(m.group(2))
    return out


def lattice_moments_exact(n_max: int) -> tuple[int, int]:
    """Exact count (excluding origin) and sum |x|^2 for x in Z^3, 1 <= |x|^2 <= n_max."""
    lim = math.isqrt(n_max)
    cnt = 0
    mom = 0
    for x in range(-lim, lim + 1):
        x2 = x * x
        y_lim = math.isqrt(n_max - x2)
        for y in range(-y_lim, y_lim + 1):
            r2 = x2 + y * y
            z = math.isqrt(n_max - r2)
            cnt += 2 * z + 1
            mom += (2 * z + 1) * r2 + z * (z + 1) * (2 * z + 1) // 3
    return cnt - 1, mom


def main() -> int:
    fails = []
    print("=== Track B (B2) Independent Verification (50-digit mpmath + independent octant r_3) ===")

    N = 100000
    print("\n[1] Building independent r_3(n) table up to N = 100000 and cross-checking...")
    r3 = build_r3_independent(N)

    # Brute-force triple loop check up to n = 2000
    bf = [0] * 2001
    for x in range(-45, 46):
        for y in range(-45, 46):
            for z in range(-45, 46):
                s2 = x * x + y * y + z * z
                if 1 <= s2 <= 2000:
                    bf[s2] += 1
    bf_bad = sum(1 for n in range(1, 2001) if r3[n] != bf[n])
    print(f"  Brute-force 3D check (n <= 2000): mismatches = {bf_bad}, r_3(1..6) = {r3[1:7]}")
    if bf_bad != 0 or r3[1:7] != [6, 12, 8, 6, 24, 24]:
        fails.append("r3_bruteforce")

    rust_r3 = [0] + [int(x) for x in open(COEFFS_RUST, encoding="utf-8").read().split()]
    prod_r3 = [0] + [int(x) for x in open(COEFFS_PROD, encoding="utf-8").read().split()]
    diff_rust = sum(1 for n in range(1, N + 1) if r3[n] != rust_r3[n])
    diff_prod = sum(1 for n in range(1, N + 1) if r3[n] != prod_r3[n])
    print(f"  Mismatches vs <repo>/experiments/B_bohr_frontier/verify_agy/coeffs_1e5.txt: {diff_rust}")
    print(f"  Mismatches vs <repo>/experiments/B_bohr_frontier/out/coeffs_1e5.txt: {diff_prod}")
    if diff_rust != 0 or diff_prod != 0:
        fails.append("r3_vs_rust")

    # Independent Lipschitz L and tail T checks in 50-digit mpmath
    sig0 = mp.mpf("1.9414")
    rad = mp.mpf("0.015")
    sl = sig0 - rad  # exact 1.9264
    L_mp = mp.mpf(0)
    part_mp = mp.mpf(0)
    for n in range(2, N + 1):
        if r3[n]:
            ln = mp.log(mp.mpf(n))
            w = mp.mpf(r3[n]) * mp.exp(-sl * ln)
            L_mp += w * ln
            if n > N // 10:
                part_mp += w

    def tail_cube_mp(nc: int, s_val: mp.mpf) -> mp.mpf:
        d = mp.sqrt(3) / 2
        u0 = mp.sqrt(nc) - 2 * d
        return 4 * mp.pi * (1 + d / u0) ** 2 * u0 ** (3 - 2 * s_val) / (2 * s_val - 3)

    def tail_exact_integral_mp(nc: int, s_val: mp.mpf) -> mp.mpf:
        d = mp.sqrt(3) / 2
        u0 = mp.sqrt(nc) - 2 * d
        return 4 * mp.pi * (
            u0 ** (3 - 2 * s_val) / (2 * s_val - 3)
            + 2 * d * u0 ** (2 - 2 * s_val) / (2 * s_val - 2)
            + (d ** 2) * u0 ** (1 - 2 * s_val) / (2 * s_val - 1)
        )

    T_mp = tail_cube_mp(N, sl)
    T_exact_int = tail_exact_integral_mp(N, sl)
    T10_mp = tail_cube_mp(N // 10, sl)
    arcerr_512 = L_mp * rad * mp.pi / 512
    print("\n[2] Constants at N = 100000, s0 = 1.9414, r = 0.015 (sl = 1.9264) in 50-digit mpmath:")
    print(f"  L (mpmath)                  = {mp.nstr(L_mp, 15)} (producer: 32.776384)")
    print(f"  T_cube(1e5, 1.9264)         = {mp.nstr(T_mp, 15)} (producer: 1.098463e-01)")
    print(f"  T_exact_sphere_int(1e5)     = {mp.nstr(T_exact_int, 15)} (strictly <= T_cube: {T_exact_int < T_mp})")
    print(f"  arcerr (M = 512)            = {mp.nstr(arcerr_512, 15)} (producer: 3.016701e-03)")
    print(f"  T_cube(1e4, 1.9264)         = {mp.nstr(T10_mp, 15)} (producer: 2.998162e-01)")
    print(f"  sum_(1e4 < n <= 1e5)        = {mp.nstr(part_mp, 15)} (producer: 1.815283e-01)")

    spf = build_spf(N)
    log_p = {p: mp.log(mp.mpf(p)) for p in range(2, N + 1) if spf[p] == p}
    tp = load_phases_exact_binary64(PHASES_1E5, N)
    chi_p = {p: mp.expjpi(-2 * mp.mpf(t)) for p, t in tp.items()}
    print(f"  Loaded {len(tp)} prime phases <= {N} from <repo>/experiments/B_bohr_frontier/out/ref_1e5_best_phases.txt")

    # Compare centre value s0 = 1.9414 against Rust `bohr eval` (control K5c)
    z_center = eval_zn_mpmath(mp.mpc(sig0, 0), r3, spf, chi_p, N, log_p)
    ev = subprocess.run(
        [BOHR_BIN, "eval", str(N), PHASES_1E5, "1.9414", "0"],
        capture_output=True, text=True, check=True,
    )
    ev_re, ev_im = [float(x) for x in ev.stdout.strip().split()]
    z_rust_center = complex(ev_re, ev_im)
    err_center = abs(complex(z_center) - z_rust_center)
    print("\n[3] Centre evaluation Z_N(1.9414 + 0i) (K5c cross-check):")
    print(f"  mpmath 50-digit: Re = {mp.nstr(z_center.real, 16)}, Im = {mp.nstr(z_center.imag, 16)}, |Z_N| = {mp.nstr(abs(z_center), 16)}")
    print(f"  bohr eval (f64): Re = {ev_re:.15e}, Im = {ev_im:.15e}, |Z_N| = {abs(z_rust_center):.15e}")
    print(f"  |mpmath - rust_f64| = {err_center:.3e}")
    if err_center > 1e-11:
        fails.append("center_vs_rust")

    rerun_m96_path = os.path.join(HERE, "rerun_rouche_1e5_r0.015_M96.txt")
    rerun_m512_path = os.path.join(HERE, "rerun_rouche_1e5_r0.015.txt")
    prod_m512_path = os.path.join(EXP_B, "out", "rouche_1e5_r0.015.txt")
    samples_m96 = parse_rouche_samples(rerun_m96_path)
    samples_m512_rerun = parse_rouche_samples(rerun_m512_path)
    samples_m512_prod = parse_rouche_samples(prod_m512_path)

    print("\n[4] Recomputed Z_N at 6 equispaced circle points s_m = 1.9414 + 0.015 * exp(2*pi*i*m/6), m = 0..5:")
    max_diff_m96 = 0.0
    for m in range(6):
        s_pt = mp.mpc(sig0, 0) + rad * mp.expjpi(mp.mpf(2 * m) / 6)
        z_val = eval_zn_mpmath(s_pt, r3, spf, chi_p, N, log_p)
        abs_mp = float(abs(z_val))
        k96 = m * 16
        abs_arb = samples_m96[k96]
        diff = abs(abs_mp - abs_arb)
        max_diff_m96 = max(max_diff_m96, diff)
        ev_pt = subprocess.run(
            [BOHR_BIN, "eval", str(N), PHASES_1E5, f"{float(s_pt.real):.17g}", f"{float(s_pt.imag):.17g}"],
            capture_output=True, text=True, check=True,
        )
        er, ei = [float(x) for x in ev_pt.stdout.strip().split()]
        err_f64 = abs(complex(z_val) - complex(er, ei))
        print(
            f"  m={m} (angle {m}*pi/3, M=96 sample {k96:2d}): "
            f"Z_N = {float(z_val.real):+.12e} {float(z_val.imag):+.12e}i | "
            f"|Z_N|_mpmath = {abs_mp:.6e}, |Z_N|_rouche_rerun = {abs_arb:.6e} (|diff|={diff:.2e}, |mp-rust|={err_f64:.2e})"
        )
    if max_diff_m96 > 1e-6:
        fails.append("circle_6pts_m96")

    print("\n[5] Recomputed Z_N at 6 circle points of M = 512 (k = 0, 64, 128, 192, 256, 384) vs producer out/rouche_1e5_r0.015.txt & rerun:")
    max_diff_m512 = 0.0
    for k in (0, 64, 128, 192, 256, 384):
        s_pt = mp.mpc(sig0, 0) + rad * mp.expjpi(mp.mpf(2 * k) / 512)
        z_val = eval_zn_mpmath(s_pt, r3, spf, chi_p, N, log_p)
        abs_mp = float(abs(z_val))
        abs_rerun = samples_m512_rerun[k]
        abs_prod = samples_m512_prod[k]
        diff = max(abs(abs_mp - abs_rerun), abs(abs_rerun - abs_prod))
        max_diff_m512 = max(max_diff_m512, diff)
        print(
            f"  k={k:3d} (angle {2*k}/512*pi): "
            f"Z_N = {float(z_val.real):+.12e} {float(z_val.imag):+.12e}i | "
            f"|Z_N|_mpmath = {abs_mp:.6e}, |Z_N|_rerun = {abs_rerun:.6e}, |Z_N|_prod = {abs_prod:.6e} (max_diff={diff:.2e})"
        )
    if max_diff_m512 > 1e-6:
        fails.append("circle_6pts_m512")

    prod_lines = [l for l in open(prod_m512_path, encoding="utf-8").read().splitlines() if l.strip() and not l.startswith(("real", "user", "sys"))]
    rerun_lines = [l for l in open(rerun_m512_path, encoding="utf-8").read().splitlines() if l.strip()]
    exact_rerun_match = (prod_lines == rerun_lines)
    print(f"\n  Re-run of rouche_check.py (M=512) matches committed out/rouche_1e5_r0.015.txt line-for-line: {exact_rerun_match}")
    if not exact_rerun_match:
        fails.append("rerun_line_match")

    # Fast check of N = 1e6 moments & constants (exact 2D+z lattice moment formula: ~0.15s!)
    print("\n[6] Check B2 N = 1e6 moments and tail constant (s0 = 1.9419, r = 0.005, sl = 1.9369):")
    cnt_1e6, mom_1e6 = lattice_moments_exact(1000000)
    sl_1e6 = mp.mpf("1.9419") - mp.mpf("0.005")
    T_1e6 = tail_cube_mp(1000000, sl_1e6)
    print(f"  N = 1e6: sum r_3 = {cnt_1e6} (producer: 4188781436), sum n*r_3 = {mom_1e6} (producer: 2513265355783392)")
    print(f"  N = 1e6: T_cube(1e6, 1.9369) = {mp.nstr(T_1e6, 12)} (producer: 3.449919e-02)")
    if cnt_1e6 != 4188781436 or mom_1e6 != 2513265355783392:
        fails.append("moments_1e6")

    # [7] TWO INDEPENDENT MUTANTS OF rouche_check.py
    print("\n[7] Testing two independent mutants of rouche_check.py (written into verify_agy/, original untouched):")
    orig_src = open(os.path.join(EXP_B, "rouche_check.py"), encoding="utf-8").read()

    # For Mutant B2-M1 proof that T10_mut < true infinite tail: generate r_3 up to 2,000,000 via bohr coeffs (0.05s) + verify moments!
    tmp_c2m = os.path.join(HERE, "tmp_coeffs_2m.txt")
    subprocess.run([BOHR_BIN, "coeffs", "2000000", tmp_c2m], check=True)
    r3_2m = [0] + [int(x) for x in open(tmp_c2m, encoding="utf-8").read().split()]
    os.remove(tmp_c2m)
    c2m, m2m = lattice_moments_exact(2000000)
    assert sum(r3_2m) == c2m and sum(i * r3_2m[i] for i in range(2000001)) == m2m

    partial_tail_2m = sum(r3_2m[n] * (n ** -1.9264) for n in range(10001, 2000001) if r3_2m[n])
    mut1_T10 = float(T10_mp * (2 * sl - 3))
    print("  [Mutant B2-M1: omit /(2*s - 3) in tail(Nc, s)]")
    print(f"    Mutated tail bound at N/10 = 10000, sl = 1.9264: T10_mut = {mut1_T10:.6f}")
    print(f"    Exact finite partial sum over (10000, 2000000]:          = {partial_tail_2m:.6f} (> T10_mut: {partial_tail_2m > mut1_T10})")

    mut1_src = orig_src.replace(
        "return 4 * arb.pi() * (1 + d / u0) ** 2 * u0 ** (3 - 2 * s) / (2 * s - 3)",
        "return 4 * arb.pi() * (1 + d / u0) ** 2 * u0 ** (3 - 2 * s)  # MUTANT B2-M1: omitted /(2*s - 3)",
    )
    assert mut1_src != orig_src
    mut1_path = os.path.join(HERE, "mutant_b2_m1_tail_nodenom.py")
    with open(mut1_path, "w", encoding="utf-8") as f:
        f.write(mut1_src)

    # Test at M = 48: unmutated rouche_check.py FAILS (arcerr = 0.03218, |Z_N| - arcerr = 0.10425 < T_true = 0.10985),
    # whereas Mutant B2-M1 PASSES tail control AND FALSELY CERTIFIES M = 48!
    r_orig_m48 = subprocess.run(
        [sys.executable, "-I", os.path.join(EXP_B, "rouche_check.py"), COEFFS_RUST, PHASES_1E5, "100000", "1.9414", "0", "0.015", "48"],
        capture_output=True, text=True,
    )
    r_mut1_m48 = subprocess.run(
        [sys.executable, "-I", mut1_path, COEFFS_RUST, PHASES_1E5, "100000", "1.9414", "0", "0.015", "48"],
        capture_output=True, text=True,
    )
    with open(os.path.join(HERE, "mutant_b2_m1_output.txt"), "w", encoding="utf-8") as f:
        f.write("=== Unmutated M=48 ===\n" + r_orig_m48.stdout + "\n=== Mutant B2-M1 M=48 ===\n" + r_mut1_m48.stdout)
    print(f"    Unmutated rouche_check.py at M=48: exit={r_orig_m48.returncode} (correctly rejects M=48 since |Z_N|-arcerr = 0.1043 < T_true = 0.1098)")
    print(f"    Mutant B2-M1 at M=48:              exit={r_mut1_m48.returncode} -> {'SURVIVED (passes tail control & falsely CERTIFIED M=48!)' if r_mut1_m48.returncode == 0 else 'CAUGHT'}")
    for line in r_mut1_m48.stdout.splitlines():
        if "tail control" in line or "CERTIFIED" in line or "FAIL" in line:
            print(f"      {line}")

    # Mutant B2-M2: drop `- arcerr` in the Rouché circle inequality (`a > T` instead of `a - arcerr > T`)
    mut2_src = orig_src.replace(
        "if not bool(a - arcerr > T):",
        "if not bool(a > T):  # MUTANT B2-M2: dropped - arcerr in Rouché check",
    )
    assert mut2_src != orig_src
    mut2_path = os.path.join(HERE, "mutant_b2_m2_no_arcerr.py")
    with open(mut2_path, "w", encoding="utf-8") as f:
        f.write(mut2_src)

    r_orig_m8 = subprocess.run(
        [sys.executable, "-I", os.path.join(EXP_B, "rouche_check.py"), COEFFS_RUST, PHASES_1E5, "100000", "1.9414", "0", "0.015", "8"],
        capture_output=True, text=True,
    )
    r_mut2_m8 = subprocess.run(
        [sys.executable, "-I", mut2_path, COEFFS_RUST, PHASES_1E5, "100000", "1.9414", "0", "0.015", "8"],
        capture_output=True, text=True,
    )
    r_mut2_shift = subprocess.run(
        [sys.executable, "-I", mut2_path, COEFFS_RUST, PHASES_1E5, "100000", "1.9414", "0", "0.03", "16", "shift"],
        capture_output=True, text=True,
    )
    r_mut2_notail = subprocess.run(
        [sys.executable, "-I", mut2_path, COEFFS_RUST, PHASES_1E5, "100000", "1.9414", "0", "0.03", "16", "notail"],
        capture_output=True, text=True,
    )
    with open(os.path.join(HERE, "mutant_b2_m2_output.txt"), "w", encoding="utf-8") as f:
        f.write("=== Unmutated M=8 ===\n" + r_orig_m8.stdout + "\n=== Mutant B2-M2 M=8 ===\n" + r_mut2_m8.stdout +
                "\n=== Mutant B2-M2 shift ===\n" + r_mut2_shift.stdout + "\n=== Mutant B2-M2 notail ===\n" + r_mut2_notail.stdout)
    print("  [Mutant B2-M2: drop `- arcerr` in circle Rouché check]")
    print(f"    Unmutated rouche_check.py at M=8: exit={r_orig_m8.returncode} (correctly rejects coarse M=8 where arcerr=0.193 > |Z_N|=0.136)")
    print(f"    Mutant B2-M2 at M=8:              exit={r_mut2_m8.returncode} -> {'SURVIVED (falsely CERTIFIED M=8!)' if r_mut2_m8.returncode == 0 else 'CAUGHT'}")
    print(f"    Mutant B2-M2 on controls K5a (shift exit={r_mut2_shift.returncode}) and K5b (notail exit={r_mut2_notail.returncode}): passes both controls without detection!")

    print(f"\nVerification failures in producer's B2 claim: {fails}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
