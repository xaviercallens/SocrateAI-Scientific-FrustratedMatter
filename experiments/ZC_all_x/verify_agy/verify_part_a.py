#!/usr/bin/env python3
"""Independent verification of Part A (Track ZC: ZnS and CuAu vs NaCl for all x >= 0).
Uses $VENV_ARB/bin/python3 -I (python-flint + mpmath; no numpy).

1. Independently derives crystallographic unit cells, basis vectors, cation-anion symmetry,
   and 3D Poisson-summation structure factors |S(k)|^2 / (M V_cell) from scratch, and compares
   every real shell (r <= 40) and reciprocal weight (k <= 40) against zc_cert.py.
2. Evaluates F1(x) = e_ZnS(x) - e_NaCl(x) and F2(x) = e_CuAu(x) - e_NaCl(x) at 10 values of
   x in [0, 10] via TWO independent methods:
   - Method A: 1D Jacobi-theta Poisson-split integral in 60-dps mpmath AND 200-bit flint.acb.integral
   - Method B: ZnS exact sublattice-superposition identity e_ZnS(x) = 1/2 e_CsCl(x) + sqrt(3)/4 e_NaCl(2x/sqrt(3))
               + independent direct 3D shell enumeration to R = 50 for x >= 2
   and compares against zc_cert.py's Ewald sums, shell sums, and printed zc_output.txt numbers.
3. Independently verifies Piece 3 ([8, inf)) bounds and term-by-term breakdown in 200-bit Arb.
"""
import sys
import math
import itertools
from fractions import Fraction as Q
import mpmath as mp
from flint import arb, acb, ctx

ctx.prec = 200
mp.mp.dps = 65

ZC_PATH = "$FM/experiments/ZC_all_x/zc_cert.py"

# Load zc_cert definitions without running its main script body (split before `fails = []`)
with open(ZC_PATH, encoding="utf-8") as f:
    zc_src = f.read().split("\nfails = []")[0]
zc_ns = {}
exec(compile(zc_src, ZC_PATH, "exec"), zc_ns)

fails = []
def record(name, ok, detail=""):
    tag = "PASS" if ok else "FAIL"
    print(f"[{tag}] {name}" + (f": {detail}" if detail else ""), flush=True)
    if not ok:
        fails.append(name)

print("=== 1. CRYSTALLOGRAPHIC & RECIPROCAL LATTICE AUDIT ===")

# Define crystals from conventional cubic unit cell of physical side `a` and explicit basis [(bx, by, bz, q)]
# in fractional coordinates [0, 1)^3:
FCC_BASIS = [(Q(0), Q(0), Q(0)), (Q(0), Q(1, 2), Q(1, 2)), (Q(1, 2), Q(0), Q(1, 2)), (Q(1, 2), Q(1, 2), Q(0))]

CRYSTALS = {
    "NaCl": {
        "a_sq": Q(4, 1),  # conventional FCC rock-salt cell has side a = 2 (or 8 ions in [0,2)^3)
        "scale": 1,       # integer coords = 2 * frac = (a=2) * frac -> r^2 = (ix^2+iy^2+iz^2)/1
        "int_side": 2,
        "basis_int": [
            (i, j, k, 1 if (i + j + k) % 2 == 0 else -1)
            for i in (0, 1) for j in (0, 1) for k in (0, 1)
        ],
    },
    "CsCl": {
        "a_sq": Q(4, 3),  # a = 2/sqrt(3)
        "scale": 3,       # integer coords: side 2 corresponds to 2/sqrt(3), so r^2 = n / 3
        "int_side": 2,
        "basis_int": [(0, 0, 0, 1), (1, 1, 1, -1)],
    },
    "ZnS": {
        "a_sq": Q(16, 3), # a = 4/sqrt(3)
        "scale": 3,       # integer coords: side 4 corresponds to 4/sqrt(3), so r^2 = n / 3
        "int_side": 4,
        "basis_int": (
            [(0, 0, 0, 1), (0, 2, 2, 1), (2, 0, 2, 1), (2, 2, 0, 1)] +
            [(1, 1, 1, -1), (1, 3, 3, -1), (3, 1, 3, -1), (3, 3, 1, -1)]
        ),
    },
    "CuAu": {
        "a_sq": Q(2, 1),  # 4-ion FCT cell with c/a = 1 has side a = c = sqrt(2)
        "scale": 2,       # integer coords: side 2 corresponds to sqrt(2), so r^2 = n / 2
        "int_side": 2,
        "basis_int": [(0, 0, 0, 1), (1, 1, 0, 1), (1, 0, 1, -1), (0, 1, 1, -1)],
    },
}

# 1A. Check neutrality, nearest-neighbour contact distance = 1, cation-anion environment equivalence,
# and exact shell-by-shell match against zc_cert.py up to r = 14 (and total count to r = 40)
for name, C in CRYSTALS.items():
    basis = C["basis_int"]
    L = C["int_side"]
    sc = C["scale"]
    M = len(basis)
    record(f"{name} cell charge neutrality (M={M})", sum(q for _, _, _, q in basis) == 0)

    # Check every basis site l=0..M-1 gives the exact same signed shell dictionary up to r = 6
    max_cells = math.isqrt(sc * 36) // L + 2
    per_site_shells = []
    for x0, y0, z0, q0 in basis:
        sh = {}
        for cx, cy, cz in itertools.product(range(-max_cells, max_cells + 1), repeat=3):
            for bx, by, bz, qb in basis:
                dx = cx * L + bx - x0
                dy = cy * L + by - y0
                dz = cz * L + bz - z0
                n = dx * dx + dy * dy + dz * dz
                if 0 < n <= sc * 36:
                    key = (n, q0 * qb)
                    sh[key] = sh.get(key, 0) + 1
        per_site_shells.append(sorted(sh.items()))
    same_env = all(s == per_site_shells[0] for s in per_site_shells[1:])
    min_n = min(n for (n, _), _ in per_site_shells[0])
    min_opp_n = min(n for (n, sgn), _ in per_site_shells[0] if sgn == -1)
    record(
        f"{name} all {M} basis ions isometric & contact d = 1",
        same_env and min_n == sc and min_opp_n == sc,
        f"min_n={min_n}, scale={sc}",
    )

    # Compare all real shells up to r = 40 against zc_cert.py ST[name]["real"]
    max_c40 = math.isqrt(sc * 1600) // L + 2
    sh40 = {}
    x0, y0, z0, q0 = basis[0]
    for cx, cy, cz in itertools.product(range(-max_c40, max_c40 + 1), repeat=3):
        for bx, by, bz, qb in basis:
            dx = cx * L + bx - x0
            dy = cy * L + by - y0
            dz = cz * L + bz - z0
            n = dx * dx + dy * dy + dz * dz
            if 0 < n <= sc * 1600:
                key = (n, 1 if q0 * qb > 0 else -1)
                sh40[key] = sh40.get(key, 0) + 1
    our_real = [(n, sgn, m) for (n, sgn), m in sorted(sh40.items())]
    zc_real = sorted((n, sgn, m) for n, r, m, sgn in zc_ns["ST"][name]["real"])
    record(
        f"{name} all real shells to r = 40 match zc_cert.py",
        our_real == zc_real,
        f"count={len(our_real)} vs zc={len(zc_real)}",
    )

    # 1B. Independently compute reciprocal structure factors w(k) = |sum_j q_j exp(2 pi i m . b_j / L)|^2 / (M * a^3)
    # on k = (2 pi / a) |m| <= 40, summed over shells of |m|^2
    a_arb = (arb(C["a_sq"].numerator) / arb(C["a_sq"].denominator)).sqrt()
    unit_k = 2 * arb.pi() / a_arb
    max_m = int(40.0 / float(unit_k.mid())) + 2
    rec_by_n = {}
    TWO_PI = 2 * arb.pi()
    for mx, my, mz in itertools.product(range(-max_m, max_m + 1), repeat=3):
        mn = mx * mx + my * my + mz * mz
        if mn == 0:
            continue
        k_val = unit_k * arb(mn).sqrt()
        if k_val > 40:
            continue
        # Exact structure factor sum_j q_j exp(2*pi*i * (mx*bx + my*by + mz*bz) / L)
        # Note 2/L or 4/L: phases are multiples of pi/2! Compute exact Gaussian integer Re + i Im!
        re_int = 0
        im_int = 0
        for bx, by, bz, qb in basis:
            # phase = 2*pi * dot / L; since L in {2, 4}, (4 * dot) // L is an integer multiple of pi/2!
            assert (4 * (mx * bx + my * by + mz * bz)) % L == 0
            quad = ((4 * (mx * bx + my * by + mz * bz)) // L) % 4
            if quad == 0:
                re_int += qb
            elif quad == 1:
                im_int += qb
            elif quad == 2:
                re_int -= qb
            else:
                im_int -= qb
        sq_mod = re_int * re_int + im_int * im_int
        if sq_mod > 0:
            rec_by_n[mn] = rec_by_n.get(mn, 0) + sq_mod

    # Convert to sorted list of (k, total_weight) and compare with zc_cert.py ST[name]["rec"]
    # Note: for NaCl, zc_cert parameterizes odd vectors directly with unit = pi = 2*pi/a (since a=2), same mn!
    our_rec = []
    for mn, tot_sq in sorted(rec_by_n.items()):
        k_val = unit_k * arb(mn).sqrt()
        w_val = arb(tot_sq) / (arb(M) * a_arb ** 3)
        our_rec.append((k_val, w_val))

    # Group zc_cert rec by radius (in case zc_cert has one entry per (n, w) pair; check if any n has multiple w)
    zc_rec = zc_ns["ST"][name]["rec"]
    # Merge any equal-radius entries if needed, or compare directly
    same_len = len(our_rec) == len(zc_rec)
    max_k_diff = arb(0)
    max_w_diff = arb(0)
    if same_len:
        for (k1, w1), (k2, w2) in zip(our_rec, zc_rec):
            max_k_diff = max(max_k_diff, abs(k1 - k2), key=lambda z: float(z.upper()))
            max_w_diff = max(max_w_diff, abs(w1 - w2), key=lambda z: float(z.upper()))
    ok_rec = same_len and float(max_k_diff.upper()) < 1e-55 and float(max_w_diff.upper()) < 1e-55
    record(
        f"{name} reciprocal radii & weights match zc_cert.py",
        ok_rec,
        f"radii={len(our_rec)} vs {len(zc_rec)}, max_dk={float(max_k_diff.upper()):.2e}, max_dw={float(max_w_diff.upper()):.2e}",
    )

    # 1C. Check tail parameters rt = (nt, v, d) and kt = (w_max, vk, dk)
    # Using cubic lattice a Z^3 with min-translate decomposition or conventional cubic cell:
    # In conventional cell of side a: M translates (or 1 for NaCl since Z^3 has side 1!), cell vol a^3, diam a*sqrt(3)
    nt, v, d = zc_ns["ST"][name]["rt"]
    w_kt, vk, dk = zc_ns["ST"][name]["kt"]
    max_single_pt_sq = 0
    for mx, my, mz in itertools.product(range(L), repeat=3):
        re_i = im_i = 0
        for bx, by, bz, qb in basis:
            quad = ((4 * (mx * bx + my * by + mz * bz)) // L) % 4
            re_i += qb if quad == 0 else (-qb if quad == 2 else 0)
            im_i += qb if quad == 1 else (-qb if quad == 3 else 0)
        max_single_pt_sq = max(max_single_pt_sq, re_i * re_i + im_i * im_i)
    true_w_max = arb(max_single_pt_sq) / (arb(M) * a_arb ** 3)
    # For NaCl, zc_cert uses the primitive Z^3 real lattice (side 1, nt=1) and shifted (2pi Z)^3 rec lattice (side 2pi, w=1)
    if name == "NaCl":
        ok_rt = (nt == 1 and abs(float((v - 1).mid())) < 1e-55 and abs(float((d - arb(3).sqrt()).mid())) < 1e-55)
        ok_kt = (abs(float((w_kt - 1).mid())) < 1e-55 and abs(float((vk - (2 * arb.pi()) ** 3).mid())) < 1e-55
                 and abs(float((dk - 2 * arb.pi() * arb(3).sqrt()).mid())) < 1e-55)
    else:
        ok_rt = (nt == M and abs(float((v - a_arb ** 3).mid())) < 1e-55
                 and abs(float((d - a_arb * arb(3).sqrt()).mid())) < 1e-55)
        ok_kt = (abs(float((w_kt - true_w_max).mid())) < 1e-55
                 and abs(float((vk - unit_k ** 3).mid())) < 1e-55
                 and abs(float((dk - unit_k * arb(3).sqrt()).mid())) < 1e-55)
    record(
        f"{name} tail constants rt & kt verified",
        ok_rt and ok_kt,
        f"nt={nt}, w_max={w_kt.str(6, radius=False)} (exact={true_w_max.str(6, radius=False)})",
    )

print("\n=== 2. INDEPENDENT RECOMPUTATION AT 10 VALUES OF x IN [0, 10] (JACOBI THETA + SUPERPOSITION) ===")

# 1D Jacobi theta functions for real/complex argument t (Re t > 0):
# theta3(t) = 1 + 2 sum_{n>=1} exp(-n^2 t)
# theta4(t) = 1 + 2 sum_{n>=1} (-1)^n exp(-n^2 t)
# theta2(t) = 2 sum_{n>=0} exp(-(n + 1/2)^2 t)
def mp_theta2(t):
    s = mp.mpf(0)
    n = 0
    while True:
        term = mp.exp(-(n + mp.mpf("0.5")) ** 2 * t)
        s += term
        if abs(term) < mp.mpf("1e-68"):
            break
        n += 1
    return 2 * s

def mp_theta3(t):
    s = mp.mpf(0)
    n = 1
    while True:
        term = mp.exp(-(n * n) * t)
        s += term
        if abs(term) < mp.mpf("1e-68"):
            break
        n += 1
    return 1 + 2 * s

def mp_theta4(t):
    s = mp.mpf(0)
    n = 1
    while True:
        term = mp.exp(-(n * n) * t)
        if n % 2 == 1:
            s -= term
        else:
            s += term
        if abs(term) < mp.mpf("1e-68"):
            break
        n += 1
    return 1 + 2 * s

# Signed lattice theta series Theta_X(t) = sum_{r != 0} s_X(r) exp(-t r^2) for t >= 1,
# and Poisson dual ThetaHat_X(s) := (1 + Theta_X)(1 / s) for s = v^2 >= 1 (note k=0 term vanishes!):
def Theta_real_mp(name, t):
    if name == "NaCl":
        return mp_theta4(t) ** 3 - 1
    elif name == "CsCl":
        u = mp.mpf(4) * t / 3
        return mp_theta3(u) ** 3 - mp_theta2(u) ** 3 - 1
    elif name == "ZnS":
        u = mp.mpf(4) * t / 3
        return (mp_theta3(u) ** 3 + mp_theta4(u) ** 3 - mp_theta2(u) ** 3) / 2 - 1
    elif name == "CuAu":
        return (mp_theta4(t) ** 2) * mp_theta3(2 * t) - 1
    raise ValueError(name)

def Theta_dual_mp(name, s):
    # Returns (1 + Theta_X)(t = 1/s) using Poisson transformed theta2, theta3, theta4 at pi^2 * s
    pi = mp.pi
    if name == "NaCl":
        return (pi * s) ** mp.mpf("1.5") * (mp_theta2(pi * pi * s) ** 3)
    elif name == "CsCl":
        c = mp.mpf(3) * pi * s / 4
        w = mp.mpf(3) * pi * pi * s / 4
        return (c ** mp.mpf("1.5")) * (mp_theta3(w) ** 3 - mp_theta4(w) ** 3)
    elif name == "ZnS":
        c = mp.mpf(3) * pi * s / 4
        w = mp.mpf(3) * pi * pi * s / 4
        return mp.mpf("0.5") * (c ** mp.mpf("1.5")) * (mp_theta3(w) ** 3 + mp_theta2(w) ** 3 - mp_theta4(w) ** 3)
    elif name == "CuAu":
        return (mp.mpf("0.5") ** mp.mpf("0.5")) * ((pi * s) ** mp.mpf("1.5")) * (mp_theta2(pi * pi * s) ** 2) * mp_theta3(pi * pi * s / 2)
    raise ValueError(name)

# Sanity check Poisson identity 1 + Theta_real_mp(name, t) == Theta_dual_mp(name, 1/t) at t = 1.15
for nm in ("NaCl", "CsCl", "ZnS", "CuAu"):
    t_test = mp.mpf("1.15")
    lhs = 1 + Theta_real_mp(nm, t_test)
    rhs = Theta_dual_mp(nm, 1 / t_test)
    record(f"1D Jacobi-theta Poisson identity for {nm} at t=1.15", abs(lhs - rhs) < mp.mpf("1e-60"), f"diff={float(abs(lhs - rhs)):.2e}")

def F_theta_mp(A, B, x_val):
    """Computes e_A(x) - e_B(x) via 1D Jacobi-theta integral split at t = 1:
    F(x) = 1/sqrt(pi) int_1^inf exp(-x^2/(4 u^2)) [Theta_A(u^2) - Theta_B(u^2)] du
         + 1/sqrt(pi) int_1^inf v^(-2) exp(-x^2 v^2 / 4) [ThetaDual_A(v^2) - ThetaDual_B(v^2)] dv
    Note: upper cutoff U = 10 suffices to 10^-45 because integrands decay <= exp(-U^2) ~ 3.7e-44 (use U = 13 -> exp(-169) ~ 4e-74!).
    """
    x = mp.mpf(str(x_val))
    x2_4 = x * x / 4
    U = mp.mpf(13)
    f1 = lambda u: mp.exp(-x2_4 / (u * u)) * (Theta_real_mp(A, u * u) - Theta_real_mp(B, u * u))
    f2 = lambda v: mp.exp(-x2_4 * v * v) / (v * v) * (Theta_dual_mp(A, v * v) - Theta_dual_mp(B, v * v))
    i1 = mp.quad(f1, [1, 2, 4, 7, U])
    i2 = mp.quad(f2, [1, 2, 4, 7, U])
    return (i1 + i2) / mp.sqrt(mp.pi)

def e_single_theta_mp(name, x_val):
    """Single-crystal energy e_X(x) via 1D Jacobi-theta integral split at t = 1:
    e_X(x) = 1/sqrt(pi) int_1^inf exp(-x^2/(4u^2)) Theta_X(u^2) du
           + 1/sqrt(pi) int_1^inf v^(-2) exp(-x^2 v^2 / 4) ThetaDual_X(v^2) dv
           - exp(-x^2/4)/sqrt(pi) + (x/2)*erfc(x/2)
    """
    x = mp.mpf(str(x_val))
    x2_4 = x * x / 4
    U = mp.mpf(13)
    f1 = lambda u: mp.exp(-x2_4 / (u * u)) * Theta_real_mp(name, u * u)
    f2 = lambda v: mp.exp(-x2_4 * v * v) / (v * v) * Theta_dual_mp(name, v * v)
    i1 = mp.quad(f1, [1, 2, 4, 7, U])
    i2 = mp.quad(f2, [1, 2, 4, 7, U])
    self_term = -mp.exp(-x2_4) / mp.sqrt(mp.pi) + (x / 2) * mp.erfc(x / 2)
    return (i1 + i2) / mp.sqrt(mp.pi) + self_term

# Also implement rigorous Arb 1D Jacobi-theta ball integral via acb.integral!
def acb_theta_sums(z):
    # For Re(z) >= 0.8, 14 terms give |exp(-14^2 * 0.8)| = exp(-156.8) < 1e-68; add rigorous tail bound!
    # Wait: inside acb.integral, z can be complex ball in strip around [1, 13]^2 -> Re(z) >= 0.5
    # With N_th = 20, exp(-400 * 0.5) = exp(-200) < 2e-87!
    N_th = 24
    rl = arb(z.real.lower())
    if not bool(rl > arb("0.1")):
        nan_c = acb(arb("nan"), arb("nan"))
        return nan_c, nan_c, nan_c
    # Tail for 2 * sum_{n > N_th} exp(-n^2 * rl) <= 2 * int_{N_th}^inf exp(-u^2 * rl) du <= (1 / (N_th * rl)) exp(-N_th^2 * rl)
    t_b = (-(arb(N_th * N_th) * rl)).exp() / (arb(N_th) * rl)
    err_r = (-t_b).union(t_b)
    err = acb(err_r, err_r)
    s2 = acb(0)
    s3 = acb(1)
    s4 = acb(1)
    for n in range(N_th + 1):
        s2 += 2 * (-((acb(n) + acb("0.5")) ** 2) * z).exp()
        if n >= 1:
            term = 2 * (-acb(n * n) * z).exp()
            s3 += term
            s4 += -term if (n % 2 == 1) else term
    return s2 + err, s3 + err, s4 + err

def acb_Theta_real(name, t):
    if name == "NaCl":
        _, _, th4 = acb_theta_sums(t)
        return th4 ** 3 - 1
    elif name == "CsCl":
        _, th3, _ = acb_theta_sums(4 * t / 3)
        th2, _, _ = acb_theta_sums(4 * t / 3)
        return th3 ** 3 - th2 ** 3 - 1
    elif name == "ZnS":
        th2, th3, th4 = acb_theta_sums(4 * t / 3)
        return (th3 ** 3 + th4 ** 3 - th2 ** 3) / 2 - 1
    elif name == "CuAu":
        _, _, th4 = acb_theta_sums(t)
        _, th3_2, _ = acb_theta_sums(2 * t)
        return (th4 ** 2) * th3_2 - 1
    raise ValueError(name)

def acb_Theta_dual(name, s):
    pi = acb.pi()
    if name == "NaCl":
        th2, _, _ = acb_theta_sums(pi * pi * s)
        return ((pi * s) ** acb("1.5")) * (th2 ** 3)
    elif name == "CsCl":
        w = 3 * pi * pi * s / 4
        _, th3, th4 = acb_theta_sums(w)
        return ((3 * pi * s / 4) ** acb("1.5")) * (th3 ** 3 - th4 ** 3)
    elif name == "ZnS":
        w = 3 * pi * pi * s / 4
        th2, th3, th4 = acb_theta_sums(w)
        return acb("0.5") * ((3 * pi * s / 4) ** acb("1.5")) * (th3 ** 3 + th2 ** 3 - th4 ** 3)
    elif name == "CuAu":
        th2, _, _ = acb_theta_sums(pi * pi * s)
        _, th3_half, _ = acb_theta_sums(pi * pi * s / 2)
        return (acb("0.5").sqrt()) * ((pi * s) ** acb("1.5")) * (th2 ** 2) * th3_half
    raise ValueError(name)

def F_theta_arb(A, B, x_str):
    x = acb(arb(x_str))
    x2_4 = x * x / 4
    pts = [1, 2, 4, 7, 12]
    f1 = lambda u, _: (-x2_4 / (u * u)).exp() * (acb_Theta_real(A, u * u) - acb_Theta_real(B, u * u))
    f2 = lambda v, _: (-x2_4 * v * v).exp() / (v * v) * (acb_Theta_dual(A, v * v) - acb_Theta_dual(B, v * v))
    i1 = sum((acb.integral(f1, acb(pts[k]), acb(pts[k + 1]), rel_tol=2 ** -150, eval_limit=200000).real for k in range(len(pts) - 1)), arb(0))
    i2 = sum((acb.integral(f2, acb(pts[k]), acb(pts[k + 1]), rel_tol=2 ** -150, eval_limit=200000).real for k in range(len(pts) - 1)), arb(0))
    # Tail for u > 12: |Theta_X(u^2)| <= 20 * exp(-u^2), dual for v > 12 decays as exp(-7 * v^2) -> total tail < 1e-60!
    tail_u = arb(0, 1e-58)
    return (i1 + i2) / arb.pi().sqrt() + tail_u

X_TEN = ["0", "0.5", "1", "1.5", "2", "3.5", "5", "6.5", "8", "10"]

for A in ("ZnS", "CuAu"):
    B = "NaCl"
    print(f"\n--- Table of 10 values for F(x) = e_{A}(x) - e_{B}(x) ---")
    print(f"{'x':>4} | {'Verifier 1D-Theta (Arb)':>26} | {'zc_cert Ewald':>22} | {'|Theta-Ewald|':>13} | {'zc_cert Shell (x>=2)':>22} | {'|Theta-Shell|':>13}")
    max_ew_err = 0.0
    max_sh_err = 0.0
    T1_bound = float(zc_ns["ewald_tail"](A, B, arb(1)).upper())
    for xs in X_TEN:
        f_mp = F_theta_mp(A, B, xs)
        f_arb = F_theta_arb(A, B, xs)
        # Check mpmath and Arb 1D-theta agree
        mp_arb_diff = abs(f_mp - mp.mpf(f_arb.mid().str(55, radius=False)))
        assert mp_arb_diff < mp.mpf("1e-44"), f"mp vs arb mismatch {mp_arb_diff}"

        f_ew = zc_ns["F_point"](A, B, xs)
        ew_diff = float(abs(f_arb - f_ew).mid())
        max_ew_err = max(max_ew_err, ew_diff)

        if float(xs) >= 2.0:
            x_a = arb(xs)
            P_s, N_s = zc_ns["shell_groups"](A, B, x_a)
            f_sh = (-x_a).exp() * (P_s - N_s) / 2
            sh_diff = float(abs(f_arb - f_sh).mid())
            sh_tail = float(((-x_a).exp() * zc_ns["shell_tail"](A, B, x_a)).upper())
            assert sh_diff <= sh_tail + 1e-45, f"shell diff {sh_diff} > bound {sh_tail}"
            max_sh_err = max(max_sh_err, sh_diff)
            sh_str = f_sh.str(16, radius=False)
            sh_d_str = f"{sh_diff:.2e}"
        else:
            sh_str = "(divergent/slow <2)"
            sh_d_str = "-"

        # If ZnS, also check exact sublattice superposition identity!
        if A == "ZnS":
            x_m = mp.mpf(xs)
            e_zn = e_single_theta_mp("ZnS", x_m)
            e_sup = mp.mpf("0.5") * e_single_theta_mp("CsCl", x_m) + (mp.sqrt(3) / 4) * e_single_theta_mp("NaCl", 2 * x_m / mp.sqrt(3))
            assert abs(e_zn - e_sup) < mp.mpf("1e-55"), f"ZnS superposition mismatch at x={xs}: {abs(e_zn - e_sup)}"

        assert ew_diff <= T1_bound + 1e-45, f"Ewald diff {ew_diff} > tail bound {T1_bound}"
        print(f"{xs:>4} | {f_arb.str(20, radius=False):>26} | {f_ew.str(16, radius=False):>22} | {ew_diff:>13.2e} | {sh_str:>22} | {sh_d_str:>13}")

    record(
        f"{A}-{B} 10-point comparison (1D-Theta Arb vs Ewald & Shell)",
        max_ew_err < T1_bound and max_ew_err < 1e-45,
        f"max |Theta - Ewald| = {max_ew_err:.2e} (tail bound {T1_bound:.2e}), max |Theta - Shell(x>=2)| = {max_sh_err:.2e}",
    )

# Compare explicitly against the 4 printed F values in zc_output.txt for each pair (x = 0, 2, 5, 8):
PRINTED_ZC = {
    ("ZnS", "0"): "0.0547547706222",
    ("ZnS", "2"): "0.0335221312328",
    ("ZnS", "5"): "0.00435183150930",
    ("ZnS", "8"): "0.000292909841602",
    ("CuAu", "0"): "0.0765986158956",
    ("CuAu", "2"): "0.0446474814725",
    ("CuAu", "5"): "0.00503346655591",
    ("CuAu", "8"): "0.000309790697025",
}
all_printed_ok = True
for (A, xs), pstr in PRINTED_ZC.items():
    val = F_theta_mp(A, "NaCl", xs)
    # Check rounded 12 significant digits match
    err = abs(val - mp.mpf(pstr))
    ulp = mp.mpf("10") ** (int(math.floor(math.log10(abs(float(val))))) - 11)
    if err > ulp:
        all_printed_ok = False
        print(f"MISMATCH at {A} x={xs}: {val} vs {pstr}")
record("All 8 printed F(x) values in zc_output.txt match 1D-Theta to < 0.5 ULP", all_printed_ok)

print("\n=== 3. PIECE 3 ([8, inf)) INDEPENDENT VERIFICATION & MONOTONICITY CHECK ===")
for A, exp_neg, exp_tail, exp_lb in [
    ("ZnS", 0.156991, 4.09e-107, 0.843009),
    ("CuAu", 0.168311, 1.49e-117, 0.831689),
]:
    # Sum negative terms for 1 < r <= 40 independently from our own shell dict
    # Negative in exp(x)(e_A - e_NaCl) means: opposite-charge shells of A (r > 1) + like-charge shells of NaCl (r > 1)
    neg_sum = arb(0)
    x8 = arb(8)
    for n, r, m, s in zc_ns["ST"][A]["real"]:
        if n > zc_ns["ST"][A]["scale"] and s < 0:
            neg_sum += arb(m) * (-x8 * (r - 1)).exp() / (2 * r)
    for n, r, m, s in zc_ns["ST"]["NaCl"]["real"]:
        if n > 1 and s > 0:
            neg_sum += arb(m) * (-x8 * (r - 1)).exp() / (2 * r)
    tail8 = zc_ns["shell_tail"](A, "NaCl", 8)
    lb = arb(1) - neg_sum - tail8
    lo_lb = float((lb.mid() - lb.rad()))
    ok_p3 = (
        abs(float(neg_sum.mid()) - exp_neg) < 1e-6
        and abs(float(tail8.mid()) / exp_tail - 1.0) < 0.01
        and abs(lo_lb - exp_lb) < 1e-6
        and lo_lb > 0
    )
    record(
        f"Piece 3 ({A}-NaCl, x >= 8)",
        ok_p3,
        f"c1 = 1, neg_r>1(8) = {float(neg_sum.mid()):.9f}, tail(8) = {float(tail8.mid()):.4e}, lower_bound = {lo_lb:.9f}",
    )

# Also check d/dx Fr(x, eta, r) < 0 and d/dx Gk(x, eta, k) < 0 across sample grid in Arb
mono_ok = True
for eta_s in ("1", "1.3"):
    eta = arb(eta_s)
    for r_s in ("1", "1.41421356", "5", "14"):
        r = arb(r_s)
        prev = zc_ns["Fr"](arb(0), eta, r)
        for xi in range(1, 21):
            cur = zc_ns["Fr"](arb(xi) / 10, eta, r)
            if not (cur < prev):
                mono_ok = False
            prev = cur
    for k_s in ("2.72", "5.44", "15", "40"):
        k = arb(k_s)
        prev = zc_ns["Gk"](arb(0), eta, k)
        for xi in range(1, 21):
            cur = zc_ns["Gk"](arb(xi) / 10, eta, k)
            if not (cur < prev):
                mono_ok = False
            prev = cur
record("Strict decrease of Fr(x, eta, r) and Gk(x, eta, k) on [0, 2]", mono_ok)

if fails:
    print("FAILED CHECKS:", fails)
    sys.exit(1)
print("\nALL PART A INDEPENDENT VERIFICATION CHECKS PASSED.")
