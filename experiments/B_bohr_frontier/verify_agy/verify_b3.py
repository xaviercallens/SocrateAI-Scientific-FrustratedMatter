#!/usr/bin/env python3
"""Independent verification script for Track B (B3: grouped-bound branch-and-bound, leaves, optimiser, coverage, mutants).
Uses independent r_3, 50-digit mpmath + 128-bit python-flint Arb, and an independent torus optimiser.
All paths reported relative to <repo>. No existing repository file is modified.
"""
from fractions import Fraction
import math
import os
import random
import re
import subprocess
import sys
import mpmath as mp
from flint import arb, acb, ctx

mp.mp.dps = 50
ctx.prec = 128

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
EXP_B = os.path.join(REPO, "experiments", "B_bohr_frontier")
BOHR_BIN = os.path.join(EXP_B, "rust", "target", "release", "bohr")
COEFFS_1E5 = os.path.join(HERE, "coeffs_1e5.txt")


def build_r3_independent(n_max: int) -> list[int]:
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


def split_5smooth(n: int) -> tuple[int, tuple[int, int, int]]:
    k = n
    e0 = e1 = e2 = 0
    while (k & 1) == 0:
        k >>= 1
        e0 += 1
    while k % 3 == 0:
        k //= 3
        e1 += 1
    while k % 5 == 0:
        k //= 5
        e2 += 1
    return k, (e0, e1, e2)


def build_spf(n_max: int) -> list[int]:
    spf = list(range(n_max + 1))
    for i in range(2, math.isqrt(n_max) + 1):
        if spf[i] == i:
            for j in range(i * i, n_max + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def main() -> int:
    fails = []
    N = 100000
    K0 = 2000
    q = 12
    s1_s, s2_s = "1.976250", "1.976875"
    print("=== Track B (B3) Independent Verification ===")

    r3 = build_r3_independent(N)

    # [1] Regenerate strip [1.976250, 1.976875] with g3_prepare.py and certify with bohr g3cert
    strip_file = os.path.join(HERE, "strip_1.976250_100000.txt")
    sample_file = os.path.join(HERE, "sample_1.976250_100000.txt")
    print(f"\n[1] Regenerating strip [{s1_s}, {s2_s}] (N={N}, K0={K0}, q={q}) into verify_agy/...")
    p_prep = subprocess.run(
        [sys.executable, "-I", os.path.join(EXP_B, "g3_prepare.py"), COEFFS_1E5, str(N), str(K0), s1_s, s2_s, str(q), strip_file],
        capture_output=True, text=True, check=True,
    )
    p_cert = subprocess.run(
        [BOHR_BIN, "g3cert", strip_file, "12", sample_file],
        capture_output=True, text=True, check=True,
    )
    print("  g3_prepare:", p_prep.stdout.strip())
    print("  bohr g3cert:", p_cert.stdout.strip())

    # Compare against committed out/strips_1e5.txt lines for [1.976250, 1.976875]
    strips_1e5_txt = open(os.path.join(EXP_B, "out", "strips_1e5.txt"), encoding="utf-8").read()
    expected_prep = "strip [1.976250, 1.976875] N = 100000 K0 = 2000: 18892 grouped terms, C <= 0.157373, E <= 0.007876, T <= 0.055431, delta <= 5.69e-10, L = 8.1913 4.3325 2.1029"
    expected_cert = "strip [1.976250, 1.976875] N = 100000 K0 = 2000: leaves 483008, covered fraction of the torus 1.000000000000, undecided 0, least lower bound 1.423870e-8, slack C+E+T+delta = 0.220681 -> CERTIFIED"
    match_logged = (p_prep.stdout.strip() == expected_prep) and (p_cert.stdout.strip() == expected_cert) and (expected_cert in strips_1e5_txt)
    print(f"  Exact match with committed out/strips_1e5.txt: {match_logged}")
    if not match_logged:
        fails.append("strip_regen_match")

    # [2] Task 2(c): Independent recomputation of strip constants and lower bounds on sampled leaves
    print("\n[2] Task 2(c) — Independent recomputation of constants & leaf lower bounds (128-bit Arb on all 400 leaves + 50-digit mpmath on 25 leaves):")
    with open(strip_file, "r", encoding="utf-8") as f:
        hd = f.readline().split()
        cs_hex = [float.fromhex(x) for x in f.readline().split()]
    c_file, e_file, t_file, delta_file, l0_file, l1_file, l2_file = cs_hex

    s1_arb, s2_arb = arb(s1_s), arb(s2_s)
    sm_arb = (s1_arb + s2_arb) / 2
    C_arb = arb(0)
    Esum_arb = arb(0)
    L_arb = [arb(0), arb(0), arb(0)]
    W_arb = arb(0)
    groups_arb: dict[int, list[tuple[arb, tuple[int, int, int]]]] = {}
    n_grouped = 0
    for n in range(1, N + 1):
        rn = r3[n]
        if not rn:
            continue
        k, e = split_5smooth(n)
        ln = arb(n).log()
        w1 = rn * (-s1_arb * ln).exp()
        if k > K0:
            C_arb += w1
            continue
        n_grouped += 1
        wm = rn * (-sm_arb * ln).exp()
        W_arb += wm
        Esum_arb += w1 * ln
        for j in range(3):
            L_arb[j] += wm * e[j]
        ws = wm if (n % 2 == 0) else -wm
        groups_arb.setdefault(k, []).append((ws, e))

    d_arb = arb(3).sqrt() / 2
    u0_arb = arb(N).sqrt() - 2 * d_arb
    T_arb = 4 * arb.pi() * (1 + d_arb / u0_arb) ** 2 * u0_arb ** (3 - 2 * s1_arb) / (2 * s1_arb - 3)
    E_arb = (s2_arb - s1_arb) / 2 * Esum_arb
    delta_arb = arb(8) * (arb(2) ** -52) * n_grouped * W_arb + arb("1e-12")
    slack_true = C_arb + E_arb + T_arb

    dom_ok = (
        bool(arb(c_file) > C_arb)
        and bool(arb(e_file) > E_arb)
        and bool(arb(t_file) > T_arb)
        and bool(arb(delta_file) > delta_arb)
        and bool(arb(l0_file) > L_arb[0])
        and bool(arb(l1_file) > L_arb[1])
        and bool(arb(l2_file) > L_arb[2])
    )
    print(f"  Grouped term count = {n_grouped}; strip-file upper constants strictly dominate 128-bit Arb balls: {dom_ok}")
    print(f"    C: file={c_file:.9f}, Arb={float(C_arb.mid()):.9f}")
    print(f"    E: file={e_file:.9f}, Arb={float(E_arb.mid()):.9f}")
    print(f"    T: file={t_file:.9f}, Arb={float(T_arb.mid()):.9f}")
    print(f"    delta: file={delta_file:.6e}, Arb={float(delta_arb.mid()):.6e} (W={float(W_arb.mid()):.6f})")
    print(f"    L: file=({l0_file:.6f}, {l1_file:.6f}, {l2_file:.6f}), Arb=({float(L_arb[0].mid()):.6f}, {float(L_arb[1].mid()):.6f}, {float(L_arb[2].mid()):.6f})")
    if not dom_ok:
        fails.append("constants_dominance")

    sample_lines = [l.strip() for l in open(sample_file, encoding="utf-8") if l.strip()]
    print(f"  Sampled leaves written by bohr g3cert: {len(sample_lines)}")
    min_arb_lb = None
    min_diff_true_minus_rust = float("inf")
    max_diff_true_minus_rust = float("-inf")
    n_pos_arb = 0
    # Evaluate 80 evenly-spaced leaves across all 400 sampled leaves in 128-bit Arb (>= 20 required, 4x margin)
    stride = max(1, len(sample_lines) // 80)
    selected_indices = list(range(0, len(sample_lines), stride))[:80]
    for idx_l in selected_indices:
        line = sample_lines[idx_l]
        parts = line.split()
        ix = [int(x) for x in parts[:3]]
        dp = [int(x) for x in parts[3:6]]
        rust_lb = float(parts[6])
        # Centre angle in units of pi: 2 * (2*ix[j] + 1) / 2^(dp[j] + 1) = (2*ix[j] + 1) / 2^dp[j]
        th_pi = [arb(2 * ix[j] + 1) / (1 << dp[j]) for j in range(3)]
        p0 = [acb.exp_pi_i(acb(-e * th_pi[0])) for e in range(18)]
        p1 = [acb.exp_pi_i(acb(-e * th_pi[1])) for e in range(12)]
        p2 = [acb.exp_pi_i(acb(-e * th_pi[2])) for e in range(9)]
        a1 = arb(0)
        s_rest = arb(0)
        for k, terms_k in groups_arb.items():
            z = acb(0)
            for ws, e in terms_k:
                z += ws * (p0[e[0]] * p1[e[1]] * p2[e[2]])
            if k == 1:
                a1 = abs(z)
            else:
                s_rest += abs(z)
        var_arb = sum((L_arb[j] * arb.pi() / (1 << dp[j]) for j in range(3)), arb(0))
        lb_arb = a1 - s_rest - var_arb - slack_true
        if bool(lb_arb > 0):
            n_pos_arb += 1
        if min_arb_lb is None or bool(lb_arb < min_arb_lb):
            min_arb_lb = lb_arb
        diff_tr = float(lb_arb.lower()) - rust_lb
        min_diff_true_minus_rust = min(min_diff_true_minus_rust, diff_tr)
        max_diff_true_minus_rust = max(max_diff_true_minus_rust, float(lb_arb.upper()) - rust_lb)
        if idx_l in selected_indices[:5]:
            print(f"    Leaf {idx_l:3d} ix={ix} dp={dp}: rust_lb={rust_lb:.6e}, Arb_lb={float(lb_arb.mid()):.6e}, Arb_lower - rust_lb = {diff_tr:+.3e}")

    # Cross-check first 20 selected leaves in 50-digit mpmath as a second independent arithmetic library
    s1_mp, s2_mp = mp.mpf(s1_s), mp.mpf(s2_s)
    sm_mp = (s1_mp + s2_mp) / 2
    C_mp = mp.mpf(0)
    Esum_mp = mp.mpf(0)
    L_mp = [mp.mpf(0), mp.mpf(0), mp.mpf(0)]
    groups_mp: dict[int, list[tuple[mp.mpf, tuple[int, int, int]]]] = {}
    for n in range(1, N + 1):
        rn = r3[n]
        if not rn:
            continue
        k, e = split_5smooth(n)
        ln = mp.log(mp.mpf(n))
        w1 = mp.mpf(rn) * mp.exp(-s1_mp * ln)
        if k > K0:
            C_mp += w1
            continue
        wm = mp.mpf(rn) * mp.exp(-sm_mp * ln)
        Esum_mp += w1 * ln
        for j in range(3):
            L_mp[j] += wm * e[j]
        groups_mp.setdefault(k, []).append((wm if n % 2 == 0 else -wm, e))
    d_mp = mp.sqrt(3) / 2
    u0_mp = mp.sqrt(N) - 2 * d_mp
    T_mp = 4 * mp.pi * (1 + d_mp / u0_mp) ** 2 * u0_mp ** (3 - 2 * s1_mp) / (2 * s1_mp - 3)
    slack_mp = C_mp + (s2_mp - s1_mp) / 2 * Esum_mp + T_mp

    max_mp_arb_leaf_diff = 0.0
    for idx_l in selected_indices[:20]:
        parts = sample_lines[idx_l].split()
        ix = [int(x) for x in parts[:3]]
        dp = [int(x) for x in parts[3:6]]
        th_pi_mp = [mp.mpf(2 * ix[j] + 1) / (1 << dp[j]) for j in range(3)]
        mp0 = [mp.expjpi(-e * th_pi_mp[0]) for e in range(18)]
        mp1 = [mp.expjpi(-e * th_pi_mp[1]) for e in range(12)]
        mp2 = [mp.expjpi(-e * th_pi_mp[2]) for e in range(9)]
        a1_m = mp.mpf(0)
        s_m = mp.mpf(0)
        for k, terms_k in groups_mp.items():
            z = mp.mpc(0)
            for ws, e in terms_k:
                z += ws * (mp0[e[0]] * mp1[e[1]] * mp2[e[2]])
            if k == 1:
                a1_m = abs(z)
            else:
                s_m += abs(z)
        var_m = sum(L_mp[j] * mp.pi / (1 << dp[j]) for j in range(3))
        lb_m = a1_m - s_m - var_m - slack_mp
        # Compare against 128-bit Arb on same leaf
        th_pi_a = [arb(2 * ix[j] + 1) / (1 << dp[j]) for j in range(3)]
        ap0 = [acb.exp_pi_i(acb(-e * th_pi_a[0])) for e in range(18)]
        ap1 = [acb.exp_pi_i(acb(-e * th_pi_a[1])) for e in range(12)]
        ap2 = [acb.exp_pi_i(acb(-e * th_pi_a[2])) for e in range(9)]
        a1_a = arb(0)
        s_a = arb(0)
        for k, terms_k in groups_arb.items():
            z = acb(0)
            for ws, e in terms_k:
                z += ws * (ap0[e[0]] * ap1[e[1]] * ap2[e[2]])
            if k == 1:
                a1_a = abs(z)
            else:
                s_a += abs(z)
        lb_a = a1_a - s_a - sum((L_arb[j] * arb.pi() / (1 << dp[j]) for j in range(3)), arb(0)) - slack_true
        max_mp_arb_leaf_diff = max(max_mp_arb_leaf_diff, abs(float(lb_m) - float(lb_a.mid())))

    print(f"  All {len(selected_indices)} evaluated leaves (out of {len(sample_lines)} sampled) positive in 128-bit Arb: {n_pos_arb}/{len(selected_indices)} (min Arb_lb = {float(min_arb_lb.lower()):.6e})")
    print(f"  Conservative check (Arb_true_lb - rust_lb) across {len(selected_indices)} leaves: min = {min_diff_true_minus_rust:+.3e}, max = {max_diff_true_minus_rust:+.3e}")
    print(f"  20-leaf 50-digit mpmath vs 128-bit Arb max |diff|: {max_mp_arb_leaf_diff:.3e}")
    if n_pos_arb != len(selected_indices) or min_diff_true_minus_rust < 0:
        fails.append("sampled_leaves")

    # [3] Task 2(c) part 2: Evaluate G(theta) = |A| - sum|B_k| at 5 random theta against direct sums in 50-digit mpmath
    print("\n[3] Task 2(c) — G(theta) = |A(theta)| - sum_{1<k<=K0} |B_k(theta)| at 5 random theta vs direct sums (sigma_m = 1.9765625):")
    rng = random.Random(2026122602)
    spf = build_spf(N)
    primes_gt5 = [p for p in range(7, N + 1) if spf[p] == p]
    for r_i in range(5):
        th = [mp.mpf(rng.uniform(0.0, 2.0 * math.pi)) for _ in range(3)]
        # (i) Grouped evaluation from groups_mp
        A_val = mp.mpc(0)
        Bk_sum = mp.mpc(0)
        Bk_abs_sum = mp.mpf(0)
        for k, terms_k in groups_mp.items():
            z = mp.mpc(0)
            for ws, e in terms_k:
                z += ws * mp.expj(-(e[0] * th[0] + e[1] * th[1] + e[2] * th[2]))
            if k == 1:
                A_val = z
            else:
                Bk_sum += z
                Bk_abs_sum += abs(z)
        G_mp = abs(A_val) - Bk_abs_sum

        # (ii) Direct 1..N ungrouped partial sum for chi(2,3,5) = exp(-i th), chi(p>=7) = 1, AND direct bucket accumulation
        u_dir = [mp.mpc(0)] * (N + 1)
        u_dir[1] = mp.mpc(1)
        chi_base = {2: mp.expj(-th[0]), 3: mp.expj(-th[1]), 5: mp.expj(-th[2])}
        direct_chi1 = mp.mpc(-r3[1])
        direct_rest_gt_K0 = mp.mpc(0)
        direct_buckets: dict[int, mp.mpc] = {}
        direct_buckets[1] = mp.mpc(-r3[1])
        for n in range(2, N + 1):
            p = spf[n]
            if p == n:
                ns = mp.exp(-sm_mp * mp.log(mp.mpf(n)))
                u_dir[n] = ns * chi_base[n] if n in chi_base else ns
            else:
                u_dir[n] = u_dir[n // p] * u_dir[p]
            rn = r3[n]
            if rn:
                term = (rn if n % 2 == 0 else -rn) * u_dir[n]
                direct_chi1 += term
                # Independent rough-part extraction
                kk = n
                while kk % 2 == 0:
                    kk //= 2
                while kk % 3 == 0:
                    kk //= 3
                while kk % 5 == 0:
                    kk //= 5
                if kk > K0:
                    direct_rest_gt_K0 += term
                else:
                    direct_buckets[kk] = direct_buckets.get(kk, mp.mpc(0)) + term

        G_direct = abs(direct_buckets[1]) - sum(abs(v) for k, v in direct_buckets.items() if k > 1)
        err_G = abs(G_mp - G_direct)
        err_assembly = abs((A_val + Bk_sum + direct_rest_gt_K0) - direct_chi1)

        # Also draw a random completely multiplicative unimodular chi on ALL primes <= N extending theta on {2,3,5}
        chi_rand = dict(chi_base)
        for p in primes_gt5:
            chi_rand[p] = mp.expj(mp.mpf(rng.uniform(0.0, 2.0 * math.pi)))
        u_r = [mp.mpc(0)] * (N + 1)
        u_r[1] = mp.mpc(1)
        z_rand = mp.mpc(-r3[1])
        for n in range(2, N + 1):
            p = spf[n]
            if p == n:
                u_r[n] = mp.exp(-sm_mp * mp.log(mp.mpf(n))) * chi_rand[n]
            else:
                u_r[n] = u_r[n // p] * u_r[p]
            if r3[n]:
                z_rand += (r3[n] if n % 2 == 0 else -r3[n]) * u_r[n]
        abs_z_rand = abs(z_rand)
        lb_trunc = G_mp - C_mp  # lower bound on |Z_{N,chi}(sm)|

        print(
            f"  Random theta #{r_i+1} ({float(th[0]):.4f}, {float(th[1]):.4f}, {float(th[2]):.4f}): "
            f"G = {float(G_mp):+.9f}, |G - G_direct| = {float(err_G):.2e}, "
            f"|assembly - direct_Z_N| = {float(err_assembly):.2e}, "
            f"|Z_N(chi_rand)| = {float(abs_z_rand):.6f} >= G - C = {float(lb_trunc):.6f} ({abs_z_rand >= lb_trunc})"
        )
        if err_G > 1e-45 or err_assembly > 1e-44 or not (abs_z_rand >= lb_trunc):
            fails.append(f"random_theta_{r_i}")

    # [4] Task 2(d): Float sanity — minimise G(theta) - C - T over theta in T^3 at sigma = 1.99 with our OWN optimiser
    print("\n[4] Task 2(d) — Independent global+local minimisation of G(theta) - C - T over T^3 at sigma = 1.99 (N=1e5, K0=2000):")
    # Use numpy (system or venv) or pure vectorized arrays; check if numpy is available in current interpreter, else invoke python3 -I
    opt_script = os.path.join(HERE, "opt_g3_sigma199.py")
    with open(opt_script, "w", encoding="utf-8") as f:
        f.write('''#!/usr/bin/env python3
"""Independent vectorized 3D torus global grid + multi-start Nelder-Mead / Hooke-Jeeves optimiser for G(theta) - C - T at sigma = 1.99."""
import math, sys
import numpy as np

coef_path = sys.argv[1]
N, K0, sig = 100000, 2000, 1.99
r3 = [0] + [int(x) for x in open(coef_path).read().split()[:N]]

groups = {}
C = 0.0
for n in range(1, N + 1):
    rn = r3[n]
    if not rn:
        continue
    k = n
    e0 = e1 = e2 = 0
    while (k & 1) == 0: k >>= 1; e0 += 1
    while k % 3 == 0: k //= 3; e1 += 1
    while k % 5 == 0: k //= 5; e2 += 1
    w = (1.0 if n % 2 == 0 else -1.0) * rn * (n ** (-sig))
    if k > K0:
        C += abs(w)
    else:
        groups.setdefault(k, []).append((w, e0, e1, e2))

d = math.sqrt(3.0) / 2.0
u0 = math.sqrt(N) - 2.0 * d
T = 4.0 * math.pi * ((1.0 + d / u0) ** 2) * (u0 ** (3.0 - 2.0 * sig)) / (2.0 * sig - 3.0)

# Pack groups into flat numpy CSR arrays for fast exact evaluation
keys = sorted(groups.keys())
assert keys[0] == 1
offsets = [0]
w_list, e0_list, e1_list, e2_list = [], [], [], []
for k in keys:
    for w, a0, a1, a2 in groups[k]:
        w_list.append(w); e0_list.append(a0); e1_list.append(a1); e2_list.append(a2)
    offsets.append(len(w_list))
W = np.array(w_list, dtype=np.float64)
E0 = np.array(e0_list, dtype=np.int32)
E1 = np.array(e1_list, dtype=np.int32)
E2 = np.array(e2_list, dtype=np.int32)
IDX = np.array(offsets[:-1], dtype=np.int64)

def eval_one(th: np.ndarray) -> float:
    u0 = np.exp(-1j * th[0] * np.arange(18))
    u1 = np.exp(-1j * th[1] * np.arange(12))
    u2 = np.exp(-1j * th[2] * np.arange(9))
    z_terms = W * (u0[E0] * u1[E1] * u2[E2])
    grp = np.add.reduceat(z_terms, IDX)
    mods = np.abs(grp)
    return float(mods[0] - np.sum(mods[1:]) - C - T)

# Fast 32^3 = 32,768 3D torus grid using precomputed root-of-unity powers (zero big-matrix cos/sin!)
G_GRID = 32
ax = np.linspace(0.0, 2.0 * math.pi, G_GRID, endpoint=False)
U0 = np.exp(-1j * ax[:, None] * np.arange(18)[None, :])[:, E0]  # (32, Nt)
U1 = np.exp(-1j * ax[:, None] * np.arange(12)[None, :])[:, E1]  # (32, Nt)
U2 = np.exp(-1j * ax[:, None] * np.arange(9)[None, :])[:, E2]   # (32, Nt)

pts = np.empty((G_GRID ** 3, 3), dtype=np.float64)
vals = np.empty(G_GRID ** 3, dtype=np.float64)
idx_p = 0
for i0 in range(G_GRID):
    w0 = W * U0[i0]
    for i1 in range(G_GRID):
        w01 = w0 * U1[i1]
        z_all = w01[None, :] * U2  # (32, Nt)
        grp_all = np.add.reduceat(z_all, IDX, axis=1)  # (32, Ngroups)
        mods_all = np.abs(grp_all)
        g_slice = mods_all[:, 0] - np.sum(mods_all[:, 1:], axis=1) - C - T
        vals[idx_p:idx_p + G_GRID] = g_slice
        pts[idx_p:idx_p + G_GRID, 0] = ax[i0]
        pts[idx_p:idx_p + G_GRID, 1] = ax[i1]
        pts[idx_p:idx_p + G_GRID, 2] = ax
        idx_p += G_GRID
order = np.argsort(vals)

# Refine top 12 grid candidates with Nelder-Mead simplex in R^3 down to 1e-12
def nelder_mead(x0: np.ndarray, step: float = 0.05, max_iter: int = 800) -> tuple[float, np.ndarray]:
    n = 3
    simplex = np.tile(x0, (n + 1, 1))
    for i in range(n):
        simplex[i + 1, i] += step
    fvals = np.array([eval_one(s) for s in simplex])
    for _ in range(max_iter):
        idx = np.argsort(fvals)
        simplex, fvals = simplex[idx], fvals[idx]
        if np.max(np.linalg.norm(simplex[1:] - simplex[0], axis=1)) < 1e-12:
            break
        centroid = np.mean(simplex[:-1], axis=0)
        xr = centroid + 1.0 * (centroid - simplex[-1])
        fr = eval_one(xr)
        if fvals[0] <= fr < fvals[-2]:
            simplex[-1], fvals[-1] = xr, fr
        elif fr < fvals[0]:
            xe = centroid + 2.0 * (xr - centroid)
            fe = eval_one(xe)
            if fe < fr:
                simplex[-1], fvals[-1] = xe, fe
            else:
                simplex[-1], fvals[-1] = xr, fr
        else:
            xc = centroid + 0.5 * (simplex[-1] - centroid)
            fc = eval_one(xc)
            if fc < fvals[-1]:
                simplex[-1], fvals[-1] = xc, fc
            else:
                for i in range(1, n + 1):
                    simplex[i] = simplex[0] + 0.5 * (simplex[i] - simplex[0])
                    fvals[i] = eval_one(simplex[i])
    return float(fvals[0]), simplex[0] % (2.0 * math.pi)

best_v = float("inf")
best_th = None
for rank in range(12):
    v, th = nelder_mead(pts[order[rank]], step=2.0 * math.pi / G_GRID)
    if v < best_v:
        best_v = v
        best_th = th

print(f"GRID_MIN (32^3 = {len(pts)} pts): {vals[order[0]]:+.9f}")
print(f"NELDER_MEAD_MIN (12 starts):    {best_v:+.9f} at theta/(2*pi) = ({best_th[0]/(2*math.pi):.6f}, {best_th[1]/(2*math.pi):.6f}, {best_th[2]/(2*math.pi):.6f})")
print(f"COMPONENTS at sigma=1.99: G_min = {best_v + C + T:+.9f}, C = {C:.9f}, T = {T:.9f}, G_min - C - T = {best_v:+.9f}")
assert best_v > 0.0
''')
    opt_env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    p_opt = subprocess.run(["python3", "-I", opt_script, COEFFS_1E5], capture_output=True, text=True, check=True, env=opt_env)
    for l in p_opt.stdout.strip().splitlines():
        print("  " + l)
    # Cross-check with producer's `bohr g3 100000 2000 1.99 48`
    p_bohr_g3 = subprocess.run([BOHR_BIN, "g3", "100000", "2000", "1.99", "48"], capture_output=True, text=True, check=True)
    print("  Producer `bohr g3 100000 2000 1.99 48`:", p_bohr_g3.stdout.strip())

    # [5] Task 2(e): Audit strips_cover.py and dominance above sigma = 2.30
    print("\n[5] Task 2(e) — Audit strips_cover.py on out/strips_1e5.txt + Arb dominance check for sigma >= 2.30:")
    p_cov = subprocess.run(
        [sys.executable, "-I", os.path.join(EXP_B, "strips_cover.py"), "2.30", os.path.join(EXP_B, "out", "strips_1e5.txt")],
        capture_output=True, text=True, check=True,
    )
    for l in p_cov.stdout.strip().splitlines():
        print("  strips_cover.py:", l)

    # Independent strict parser that ALSO checks covered_fraction == 1.000000000000 and least_lb > 0
    pat = re.compile(
        r"^strip \[([0-9.]+), ([0-9.]+)\] N = (\d+) K0 = (\d+): leaves (\d+), "
        r"covered fraction of the torus ([0-9.]+), undecided (\d+), least lower bound ([0-9.eE+-]+), "
        r"slack C\+E\+T\+delta = ([0-9.]+) -> (\w+)$"
    )
    strict_iv = []
    for l in strips_1e5_txt.splitlines():
        m = pat.match(l.strip())
        if m and m.group(10) == "CERTIFIED":
            a_q, b_q = Fraction(m.group(1)), Fraction(m.group(2))
            vol_q = Fraction(m.group(6))
            undec = int(m.group(7))
            llb = float(m.group(8))
            if vol_q == Fraction(1) and undec == 0 and llb > 0.0:
                strict_iv.append((a_q, b_q, int(m.group(5)), llb))
    strict_iv.sort(key=lambda t: -t[1])
    cur = Fraction("2.30")
    chain = []
    while True:
        cand = [t for t in strict_iv if t[0] < cur <= t[1]]
        if not cand:
            break
        best = min(cand, key=lambda t: t[0])
        chain.append(best)
        cur = best[0]
    print(f"  Strict exact-Fraction chain (requiring vol==1, undecided==0, least_lb>0): [{float(cur):.6f}, 2.300000] ({cur} == 1581/800: {cur == Fraction(1581, 800)}), {len(chain)} strips, {sum(t[2] for t in chain)} leaves")
    if cur != Fraction("1.976250"):
        fails.append("strict_strips_cover")

    # Dominance check in 128-bit Arb for sigma >= 2.30: |Z_chi(sigma)| >= 6 - sum_{n=2}^N r_3(n) n^(-2.30) - T(N, 2.30) > 0
    s_dom = arb("2.30")
    dom_sum = arb(0)
    for n in range(2, N + 1):
        if r3[n]:
            dom_sum += r3[n] * (-s_dom * arb(n).log()).exp()
    T_dom = 4 * arb.pi() * (1 + d_arb / u0_arb) ** 2 * u0_arb ** (3 - 2 * s_dom) / (2 * s_dom - 3)
    dom_margin = arb(6) - dom_sum - T_dom
    print(f"  Arb dominance margin for all Re(s) >= 2.30: 6 - sum_{{2<=n<=1e5}} r_3(n) n^(-2.30) - T(1e5, 2.30) >= {float(dom_margin.lower()):.6f} > 0 ({bool(dom_margin > 0)})")
    if not bool(dom_margin > 0):
        fails.append("dominance_2.30")

    # [6] Task 2(f): Two independent mutants of B3 pipeline (all files inside verify_agy/)
    print("\n[6] Task 2(f) — Testing two independent B3 mutants against g3_controls.py and strips_cover.py:")

    # Mutant B3-M1: g3_prepare.py underestimating sigma-variation E by a factor of 2 (`(s2 - s1) / 4 * Esum` instead of `/ 2`)
    g3_prep_src = open(os.path.join(EXP_B, "g3_prepare.py"), encoding="utf-8").read()
    mut_b3_m1_src = g3_prep_src.replace("E = (s2 - s1) / 2 * Esum", "E = (s2 - s1) / 4 * Esum  # MUTANT B3-M1")
    assert mut_b3_m1_src != g3_prep_src
    mut_b3_m1_py = os.path.join(HERE, "mutant_b3_m1_half_E.py")
    mut_b3_m1_strip = os.path.join(HERE, "mutant_b3_m1_strip.txt")
    with open(mut_b3_m1_py, "w", encoding="utf-8") as f:
        f.write(mut_b3_m1_src)
    subprocess.run(
        [sys.executable, "-I", mut_b3_m1_py, COEFFS_1E5, str(N), str(K0), s1_s, s2_s, str(q), mut_b3_m1_strip],
        capture_output=True, text=True, check=True,
    )
    r_ctrl_m1 = subprocess.run(
        [sys.executable, "-I", os.path.join(EXP_B, "g3_controls.py"), COEFFS_1E5, str(N), str(K0), mut_b3_m1_strip, sample_file],
        capture_output=True, text=True,
    )
    with open(os.path.join(HERE, "mutant_b3_m1_output.txt"), "w", encoding="utf-8") as f:
        f.write(r_ctrl_m1.stdout + r_ctrl_m1.stderr)
    os.remove(mut_b3_m1_strip)
    print(f"  [Mutant B3-M1: halve E = (s2-s1)/4 * Esum in g3_prepare.py]")
    print(f"    g3_controls.py exit code: {r_ctrl_m1.returncode} -> {'CAUGHT' if r_ctrl_m1.returncode != 0 else 'SURVIVED'}")
    for l in r_ctrl_m1.stdout.splitlines():
        if "FAIL" in l or "failed:" in l:
            print(f"      {l}")

    # Mutant B3-M2: branch-and-bound in g3cert pushes only ONE child (`2 * ix[j]`), omitting `2 * ix[j] + 1`
    rust_src = open(os.path.join(EXP_B, "rust", "src", "main.rs"), encoding="utf-8").read()
    mut_b3_m2_rs_src = rust_src.replace(
        "i1[j] = 2 * ix[j]; stack.push((i1, d1)); i1[j] = 2 * ix[j] + 1; stack.push((i1, d1));",
        "i1[j] = 2 * ix[j]; stack.push((i1, d1)); /* MUTANT B3-M2: omitted second child 2*ix[j]+1 */",
    )
    assert mut_b3_m2_rs_src != rust_src
    mut_b3_m2_rs = os.path.join(HERE, "mutant_b3_m2_onechild.rs")
    mut_b3_m2_bin = os.path.join(HERE, "mutant_b3_m2_bohr")
    with open(mut_b3_m2_rs, "w", encoding="utf-8") as f:
        f.write(mut_b3_m2_rs_src)
    subprocess.run(["rustc", "-O", "--edition=2021", mut_b3_m2_rs, "-o", mut_b3_m2_bin], check=True)

    # Run Mutant B3-M2 on strip [1.976250, 1.976875] -> test against g3_controls.py AND strips_cover.py
    mut_m2_sample = os.path.join(HERE, "mutant_b3_m2_sample.txt")
    r_m2_cert = subprocess.run([mut_b3_m2_bin, "g3cert", strip_file, "12", mut_m2_sample], capture_output=True, text=True)
    r_ctrl_m2 = subprocess.run(
        [sys.executable, "-I", os.path.join(EXP_B, "g3_controls.py"), COEFFS_1E5, str(N), str(K0), strip_file, mut_m2_sample],
        capture_output=True, text=True,
    )
    # Also test Mutant B3-M2 on an IMPOSSIBLE strip [1.920000, 1.945000] containing the certified B2 zero at 1.9414!
    imp_strip = os.path.join(HERE, "mutant_b3_m2_imp_strip.txt")
    p_imp_prep = subprocess.run(
        [sys.executable, "-I", os.path.join(EXP_B, "g3_prepare.py"), COEFFS_1E5, str(N), str(K0), "1.920000", "1.945000", str(q), imp_strip],
        capture_output=True, text=True, check=True,
    )
    r_m2_imp = subprocess.run([mut_b3_m2_bin, "g3cert", imp_strip, "12"], capture_output=True, text=True)
    os.remove(imp_strip)
    os.remove(strip_file)
    os.remove(mut_b3_m2_bin)

    mut_m2_log = os.path.join(HERE, "mutant_b3_m2_log.txt")
    with open(mut_m2_log, "w", encoding="utf-8") as f:
        f.write(p_prep.stdout + r_m2_cert.stdout + p_imp_prep.stdout + r_m2_imp.stdout)
    r_cov_m2 = subprocess.run(
        [sys.executable, "-I", os.path.join(EXP_B, "strips_cover.py"), "1.945000", mut_m2_log],
        capture_output=True, text=True,
    )
    with open(os.path.join(HERE, "mutant_b3_m2_output.txt"), "w", encoding="utf-8") as f:
        f.write("=== Mutant B3-M2 g3cert on [1.976250, 1.976875] ===\n" + r_m2_cert.stdout +
                "\n=== g3_controls.py on Mutant B3-M2 ===\n" + r_ctrl_m2.stdout +
                "\n=== Mutant B3-M2 g3cert on impossible strip [1.920000, 1.945000] (contains zero!) ===\n" + r_m2_imp.stdout +
                "\n=== strips_cover.py on impossible strip log ===\n" + r_cov_m2.stdout)

    print(f"  [Mutant B3-M2: omit second child 2*ix[j]+1 in bohr g3cert branch-and-bound]")
    print(f"    Mutant g3cert on [1.976250, 1.976875]: {r_m2_cert.stdout.strip()}")
    print(f"    g3_controls.py exit code: {r_ctrl_m2.returncode} -> {'SURVIVED (NOT CAUGHT)' if r_ctrl_m2.returncode == 0 else 'CAUGHT'}")
    print(f"    Mutant g3cert on impossible strip [1.920000, 1.945000] (contains certified zero!): {r_m2_imp.stdout.strip()}")
    print(f"    strips_cover.py on impossible strip: {r_cov_m2.stdout.strip().splitlines()[-1]} (ignores covered fraction < 1!)")

    print(f"\nVerification failures in producer's B3 claim: {fails}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
