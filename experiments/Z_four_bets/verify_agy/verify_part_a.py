#!/usr/bin/env python3
"""Independent cross-family verification of Part A (Track Z: B1, B6, B2, B5).
Methods:
  1. Direct crystallographic basis generation & cation/anion symmetry equivalence audit (A2).
  2. Jacobi theta-function / Ewald-Poisson 1D representation in mpmath (50 dps) & python-flint Arb
     ball arithmetic, covering x = 0 (Madelung constants including CuAu L1_0), x in (0, 0.2),
     and shifted/dense grids on [0, 60], cross-checked against 3D explicit enumeration (A1).
  3. Direct theta-Mellin analytic continuation for inverse-power lattice sums E_X(p) (p > 0),
     checking B2 (p = 4, 6, 9, 12) and B5 (41 points p in [1.05, 24] plus p in (0, 1]) without
     any [0, 0.2] quadratic model.
  4. Quantitative Piece-1 / Piece-3 diagnostics for Article 4 Section 3 proof feasibility (A4).
"""
import math
import time
import mpmath as mp
from flint import arb, ctx

ctx.prec = 180
mp.mp.dps = 50
T0 = time.time()


# ============================================================================
# 1. A2: INDEPENDENT CRYSTALLOGRAPHIC GEOMETRY & SYMMETRY AUDIT
# ============================================================================
def gen_crystal_sites(name, R_max):
    """Generate (x_phys, y_phys, z_phys, charge) from textbook primitive/conventional unit cells
    for all sites with |r| <= R_max, plus return a second anion reference site r_anion."""
    sites = []
    if name == "NaCl":
        # Conventional FCC cell of side a = 2 (contact d = a/2 = 1):
        # FCC shifts: (0,0,0), (0,1,1), (1,0,1), (1,1,0)
        # Basis: +1 at (0,0,0), -1 at (1,0,0)
        a = 2.0
        fcc = [(0.0, 0.0, 0.0), (0.0, 1.0, 1.0), (1.0, 0.0, 1.0), (1.0, 1.0, 0.0)]
        basis = [((0.0, 0.0, 0.0), 1), ((1.0, 0.0, 0.0), -1)]
        anion_ref = (1.0, 0.0, 0.0)
        N = int(math.ceil(R_max / a)) + 2
        for i in range(-N, N + 1):
            for j in range(-N, N + 1):
                for k in range(-N, N + 1):
                    for fx, fy, fz in fcc:
                        for (bx, by, bz), q in basis:
                            rx = a * i + fx + bx
                            ry = a * j + fy + by
                            rz = a * k + fz + bz
                            if rx * rx + ry * ry + rz * rz <= R_max * R_max + 1e-9:
                                sites.append((rx, ry, rz, q))
    elif name == "CsCl":
        # Simple cubic cell of side a = 2/sqrt(3) (contact d = sqrt(3)*a/2 = 1):
        # Basis: +1 at (0,0,0), -1 at (a/2, a/2, a/2)
        a = 2.0 / math.sqrt(3.0)
        basis = [((0.0, 0.0, 0.0), 1), ((0.5 * a, 0.5 * a, 0.5 * a), -1)]
        anion_ref = (0.5 * a, 0.5 * a, 0.5 * a)
        N = int(math.ceil(R_max / a)) + 2
        for i in range(-N, N + 1):
            for j in range(-N, N + 1):
                for k in range(-N, N + 1):
                    for (bx, by, bz), q in basis:
                        rx = a * i + bx
                        ry = a * j + by
                        rz = a * k + bz
                        if rx * rx + ry * ry + rz * rz <= R_max * R_max + 1e-9:
                            sites.append((rx, ry, rz, q))
    elif name == "ZnS":
        # Sphalerite (B3, F-43m): conventional FCC cell of side a = 4/sqrt(3) (contact d = sqrt(3)*a/4 = 1)
        # FCC translations in units of a: (0,0,0), (0,1/2,1/2), (1/2,0,1/2), (1/2,1/2,0)
        # Basis: +1 at (0,0,0), -1 at (a/4, a/4, a/4)
        a = 4.0 / math.sqrt(3.0)
        fcc = [(0.0, 0.0, 0.0), (0.0, 0.5 * a, 0.5 * a), (0.5 * a, 0.0, 0.5 * a), (0.5 * a, 0.5 * a, 0.0)]
        basis = [((0.0, 0.0, 0.0), 1), ((0.25 * a, 0.25 * a, 0.25 * a), -1)]
        anion_ref = (0.25 * a, 0.25 * a, 0.25 * a)
        N = int(math.ceil(R_max / a)) + 2
        for i in range(-N, N + 1):
            for j in range(-N, N + 1):
                for k in range(-N, N + 1):
                    for fx, fy, fz in fcc:
                        for (bx, by, bz), q in basis:
                            rx = a * i + fx + bx
                            ry = a * j + fy + by
                            rz = a * k + fz + bz
                            if rx * rx + ry * ry + rz * rz <= R_max * R_max + 1e-9:
                                sites.append((rx, ry, rz, q))
    elif name == "CuAu":
        # L1_0 CuAu-I with c_FCT / a_FCT = 1 (a_FCT = c_FCT = sqrt(2), contact d = 1):
        # Equivalently primitive BCT cell (P4/mmm) with a_prim = 1, c_prim = sqrt(2),
        # +1 at (0, 0, 0), -1 at (1/2, 1/2, sqrt(2)/2).
        # Let's generate from conventional 4-ion FCT cell of side a = sqrt(2):
        # +1 at (0,0,0) and (a/2, a/2, 0); -1 at (a/2, 0, a/2) and (0, a/2, a/2).
        a = math.sqrt(2.0)
        basis = [
            ((0.0, 0.0, 0.0), 1),
            ((0.5 * a, 0.5 * a, 0.0), 1),
            ((0.5 * a, 0.0, 0.5 * a), -1),
            ((0.0, 0.5 * a, 0.5 * a), -1),
        ]
        anion_ref = (0.5 * a, 0.0, 0.5 * a)
        N = int(math.ceil(R_max / a)) + 2
        for i in range(-N, N + 1):
            for j in range(-N, N + 1):
                for k in range(-N, N + 1):
                    for (bx, by, bz), q in basis:
                        rx = a * i + bx
                        ry = a * j + by
                        rz = a * k + bz
                        if rx * rx + ry * ry + rz * rz <= R_max * R_max + 1e-9:
                            sites.append((rx, ry, rz, q))
    else:
        raise ValueError(name)
    return sites, anion_ref


def check_producer_site_equivalence():
    """Verify on [-8, 8]^3 that z_bets.py integer weight rules match our crystallographic cells identically."""
    print("=== A2: CRYSTALLOGRAPHIC GEOMETRY & SYMMETRY VERIFICATION ===")
    for name, c2 in [("NaCl", 1), ("CsCl", 3), ("ZnS", 3), ("CuAu", 2)]:
        sites_cryst, anion_ref = gen_crystal_sites(name, 8.0)
        # Map physical coordinates back to scaled integer tuple (round(rx*sqrt(c2)), ...)
        sc = math.sqrt(c2)
        cryst_map = {}
        for rx, ry, rz, q in sites_cryst:
            ix, iy, iz = round(rx * sc), round(ry * sc), round(rz * sc)
            assert abs(rx * sc - ix) < 1e-9 and abs(ry * sc - iy) < 1e-9 and abs(rz * sc - iz) < 1e-9
            if ix * ix + iy * iy + iz * iz <= 64 * c2:
                cryst_map[(ix, iy, iz)] = q

        # Compare against producer's integer rules on |r| <= 6.0
        H = int(6.0 * sc)
        mismatches = 0
        checked = 0
        for x in range(-H, H + 1):
            for y in range(-H, H + 1):
                for z in range(-H, H + 1):
                    if x * x + y * y + z * z > 36 * c2:
                        continue
                    checked += 1
                    if name == "NaCl":
                        wp = 1 if (x + y + z) % 2 == 0 else -1
                    elif name == "CsCl":
                        wp = 1 if (x % 2 == 0 and y % 2 == 0 and z % 2 == 0) else (-1 if (x % 2 == 1 and y % 2 == 1 and z % 2 == 1) else 0)
                    elif name == "ZnS":
                        s = (x + y + z) % 4
                        wp = 1 if (x % 2 == 0 and y % 2 == 0 and z % 2 == 0 and s == 0) else (-1 if (x % 2 == 1 and y % 2 == 1 and z % 2 == 1 and s == 3) else 0)
                    elif name == "CuAu":
                        wp = (1 if z % 2 == 0 else -1) if (x + y + z) % 2 == 0 else 0
                    wc = cryst_map.get((x, y, z), 0)
                    if wp != wc:
                        mismatches += 1

        # Cation vs Anion local environment equivalence up to r = 4.5
        all_sites, _ = gen_crystal_sites(name, 7.5)
        def shell_profile(ref_pt, q_ref, r_lim=4.5):
            prof = {}
            for rx, ry, rz, q in all_sites:
                dx, dy, dz = rx - ref_pt[0], ry - ref_pt[1], rz - ref_pt[2]
                d2 = round((dx * dx + dy * dy + dz * dz) * c2)
                if 0 < d2 <= round(r_lim * r_lim * c2):
                    entry = prof.setdefault(d2, [0, 0])  # [n_like, n_opp]
                    if q * q_ref > 0:
                        entry[0] += 1
                    else:
                        entry[1] += 1
            return sorted(prof.items())

        cat_prof = shell_profile((0.0, 0.0, 0.0), 1)
        ani_prof = shell_profile(anion_ref, -1)
        assert cat_prof == ani_prof, f"Cation/anion mismatch in {name}!"
        first5 = [(round(math.sqrt(d2 / c2), 6), lk, op, lk - op) for d2, (lk, op) in cat_prof[:5]]
        print(f"{name:4s}: site-by-site match vs z_bets.py on {checked} grid pts (mismatches={mismatches}); "
              f"cation==anion env up to r=4.5 ({len(cat_prof)} shells); first 5 shells (r, like, opp, net): {first5}")


# ============================================================================
# 2. A1: JACOBI THETA / EWALD-POISSON 1D EVALUATOR (MPMATH 50 DPS + ARB)
# ============================================================================
def theta_234_mp(u):
    """Jacobi theta constants sum_n exp(-u n^2), sum_n (-1)^n exp(-u n^2), sum_n exp(-u (n+1/2)^2) for u >= 0.5."""
    # Use Poisson transform if u < pi so series always has u_eff >= pi (exp(-pi) = 0.0432, ~15 terms for 50 dps)
    if u < mp.pi:
        w = (mp.pi ** 2) / u
        pref = mp.sqrt(mp.pi / u)
        t2w, t3w, t4w = theta_234_mp(w)
        return pref * t4w, pref * t3w, pref * t2w
    t3 = mp.mpf(1)
    t4 = mp.mpf(1)
    t2 = mp.mpf(0)
    k = 1
    while True:
        term = mp.exp(-u * k * k)
        if term < mp.mpf("1e-58"):
            break
        t3 += 2 * term
        t4 += (-2 if (k & 1) else 2) * term
        k += 1
    k = 0
    while True:
        term = mp.exp(-u * (k + mp.mpf("0.5")) ** 2)
        if term < mp.mpf("1e-58"):
            break
        t2 += 2 * term
        k += 1
    return t2, t3, t4


def Theta_X_large_u(name, u):
    """Theta_X(u) = sum_{r != 0} q0*q(r) exp(-u |r|^2), rapidly decaying for u >= 1."""
    if name == "NaCl":
        _, _, t4 = theta_234_mp(u)
        return t4 ** 3 - 1
    elif name == "CsCl":
        t2, t3, _ = theta_234_mp(4 * u / 3)
        return t3 ** 3 - t2 ** 3 - 1
    elif name == "ZnS":
        t2, t3, t4 = theta_234_mp(4 * u / 3)
        return mp.mpf("0.5") * (t3 ** 3 + t4 ** 3 - t2 ** 3) - 1
    elif name == "CuAu":
        _, _, t4 = theta_234_mp(u)
        _, t3_2u, _ = theta_234_mp(2 * u)
        return (t4 ** 2) * t3_2u - 1
    raise ValueError(name)


def one_plus_Theta_X_small_u(name, u):
    """1 + Theta_X(u) via exact Poisson dual, exponentially decaying as u -> 0+!"""
    if name == "NaCl":
        w = (mp.pi ** 2) / u
        t2, _, _ = theta_234_mp(w)
        return (mp.pi / u) ** mp.mpf("1.5") * (t2 ** 3)
    elif name == "CsCl":
        w = 3 * (mp.pi ** 2) / (4 * u)
        _, t3, t4 = theta_234_mp(w)
        # Compute t3^3 - t4^3 without cancellation: (t3 - t4)*(t3^2 + t3*t4 + t4^2)
        # Even better, directly sum t3 - t4 = 4*(e^{-w} + e^{-9w} + e^{-25w} + ...)
        diff = mp.mpf(0)
        k = 0
        while True:
            m = 2 * k + 1
            term = 4 * mp.exp(-w * m * m)
            if term < mp.mpf("1e-58"):
                break
            diff += term
            k += 1
        return (3 * mp.pi / (4 * u)) ** mp.mpf("1.5") * diff * (t3 * t3 + t3 * t4 + t4 * t4)
    elif name == "ZnS":
        # Exact identity: 1 + Theta_ZnS(u) = 0.5*(1 + Theta_CsCl(u)) + 0.5*(1 + Theta_NaCl(4u/3))
        return mp.mpf("0.5") * one_plus_Theta_X_small_u("CsCl", u) + mp.mpf("0.5") * one_plus_Theta_X_small_u("NaCl", 4 * u / 3)
    elif name == "CuAu":
        w = (mp.pi ** 2) / u
        t2, _, _ = theta_234_mp(w)
        _, t3_half, _ = theta_234_mp(w / 2)
        return (mp.mpf(1) / mp.sqrt(2)) * (mp.pi / u) ** mp.mpf("1.5") * (t2 ** 2) * t3_half
    raise ValueError(name)


def e_yukawa_mp(name, x, u0=None):
    """Exact infinite-lattice Yukawa energy e_X(x) for x in [0, 15] via 1D Jacobi-theta Poisson split."""
    x = mp.mpf(x)
    if u0 is None:
        u0 = max(mp.mpf("2.0"), x / 2)
    # High-u real-space piece: int_{u0}^inf u^{-1/2} exp(-x^2/(4u)) Theta_X(u) du
    def f_hi(s):
        u = u0 + s * s
        return 2 * s * (u ** mp.mpf("-0.5")) * mp.exp(-(x * x) / (4 * u)) * Theta_X_large_u(name, u)
    I_hi = mp.quad(f_hi, [0, 3, 7, 12])

    # Low-u reciprocal piece: int_0^{u0} u^{-1/2} exp(-x^2/(4u)) (1 + Theta_X(u)) du
    v0 = 1 / u0
    def f_lo(s):
        v = v0 + s * s
        u = 1 / v
        return (2 * s / (v ** mp.mpf("1.5"))) * mp.exp(-(x * x) * v / 4) * one_plus_Theta_X_small_u(name, u)
    I_lo = mp.quad(f_lo, [0, 2, 5, 10])

    if x == 0:
        I_self = 2 * mp.sqrt(u0)
    else:
        I_self = 2 * mp.sqrt(u0) * mp.exp(-(x * x) / (4 * u0)) - mp.sqrt(mp.pi) * x * mp.erfc(x / (2 * mp.sqrt(u0)))

    return (I_hi + I_lo - I_self) / (2 * mp.sqrt(mp.pi))


def e_power_mp(name, p, u0=None):
    """Exact infinite-lattice inverse-power energy e_X^{pow}(p) for ANY p > 0 via Mellin transform:
    e_X^{pow}(p) = 1/(2 Gamma(p/2)) * [ int_{u0}^inf u^{p/2 - 1} Theta_X(u) du
                                       + int_0^{u0} u^{p/2 - 1} (1 + Theta_X(u)) du - u0^{p/2}/(p/2) ]."""
    p = mp.mpf(p)
    hp = p / 2
    if u0 is None:
        u0 = mp.mpf("2.0")
    def f_hi(s):
        u = u0 + s * s
        return 2 * s * (u ** (hp - 1)) * Theta_X_large_u(name, u)
    v0 = 1 / u0
    def f_lo(s):
        v = v0 + s * s
        u = 1 / v
        return 2 * s * (v ** (-hp - 1)) * one_plus_Theta_X_small_u(name, u)
    I_hi = mp.quad(f_hi, [0, 3, 7, 13])
    I_lo = mp.quad(f_lo, [0, 2, 5, 10])
    I_self = (u0 ** hp) / hp
    return (I_hi + I_lo - I_self) / (2 * mp.gamma(hp))


# ============================================================================
# 3. ARB CERTIFIED MADELUNG CONSTANTS & SMALL-X EWALD CHECK
# ============================================================================
# Precompute grouped Ewald real & reciprocal shells for fast (<1 ms/pt) certified Arb evaluation on [0, 60]
def build_ewald_tables(R_cut=14, K_cut=48):
    PI = arb.pi()
    S3 = arb(3).sqrt()
    S2 = arb(2).sqrt()
    tabs = {}

    # NaCl
    r_na, k_na = {}, {}
    for i in range(-R_cut, R_cut + 1):
        for j in range(-R_cut, R_cut + 1):
            for k in range(-R_cut, R_cut + 1):
                n = i * i + j * j + k * k
                if 0 < n <= R_cut * R_cut:
                    r_na[n] = r_na.get(n, 0) + (1 if ((i + j + k) & 1) == 0 else -1)
    M = int(K_cut / math.pi) + 2
    for i in range(-M, M + 1):
        oi = 2 * i + 1
        for j in range(-M, M + 1):
            oj = 2 * j + 1
            for k in range(-M, M + 1):
                ok = 2 * k + 1
                n = oi * oi + oj * oj + ok * ok
                if math.pi * math.sqrt(n) <= K_cut:
                    k_na[n] = k_na.get(n, 0) + 1
    tabs["NaCl"] = (
        [(arb(n).sqrt(), w) for n, w in sorted(r_na.items()) if w],
        [(PI * arb(n).sqrt(), arb(m)) for n, m in sorted(k_na.items())],
        (arb(1), S3, 1, (2 * PI) ** 3, 2 * PI * S3, arb(1), R_cut, K_cut),
    )

    # CsCl
    a = 2 / S3
    r_cs, k_cs = {}, {}
    H = int(R_cut * math.sqrt(3)) + 1
    for i in range(-H, H + 1):
        for j in range(-H, H + 1):
            if (i - j) & 1:
                continue
            for k in range(-H, H + 1):
                if (i - k) & 1:
                    continue
                n = i * i + j * j + k * k
                if 0 < n <= 3 * R_cut * R_cut:
                    r_cs[n] = r_cs.get(n, 0) + (1 if (i & 1) == 0 else -1)
    M = int(K_cut / (math.pi * math.sqrt(3))) + 2
    pref_cs = 2 / (a ** 3)
    for i in range(-M, M + 1):
        for j in range(-M, M + 1):
            for k in range(-M, M + 1):
                if (i + j + k) & 1:
                    n = i * i + j * j + k * k
                    if math.pi * math.sqrt(3 * n) <= K_cut:
                        k_cs[n] = k_cs.get(n, 0) + 1
    tabs["CsCl"] = (
        [(arb(n).sqrt() / S3, w) for n, w in sorted(r_cs.items()) if w],
        [(PI * S3 * arb(n).sqrt(), pref_cs * m) for n, m in sorted(k_cs.items())],
        (a ** 3, a * S3, 2, (2 * PI / a) ** 3, (2 * PI / a) * S3, pref_cs, R_cut, K_cut),
    )

    # CuAu
    r_cu, k_cu = {}, {}
    H = int(R_cut * math.sqrt(2)) + 1
    for i in range(-H, H + 1):
        for j in range(-H, H + 1):
            for k in range(-H, H + 1):
                if (i + j + k) & 1:
                    continue
                n = i * i + j * j + k * k
                if 0 < n <= 2 * R_cut * R_cut:
                    r_cu[n] = r_cu.get(n, 0) + (1 if (k & 1) == 0 else -1)
    M = int(K_cut / math.pi) + 2
    pref_cu = 1 / S2
    for i in range(-M, M + 1):
        oi = 2 * i + 1
        for j in range(-M, M + 1):
            oj = 2 * j + 1
            for k in range(-M, M + 1):
                n = oi * oi + oj * oj + 2 * k * k
                if math.pi * math.sqrt(n) <= K_cut:
                    k_cu[n] = k_cu.get(n, 0) + 1
    tabs["CuAu"] = (
        [(arb(n).sqrt() / S2, w) for n, w in sorted(r_cu.items()) if w],
        [(PI * arb(n).sqrt(), pref_cu * m) for n, m in sorted(k_cu.items())],
        (S2, arb(2), 2, 4 * S2 * (PI ** 3), PI * arb(10).sqrt(), pref_cu, R_cut, K_cut),
    )
    return tabs


EWALD_TABS = build_ewald_tables(14, 48)
# Also precompute direct shells to R_direct = 26 for fast certified Arb direct evaluation when x >= 6
DIRECT_TABS = {}
for _nm, _c2 in [("NaCl", 1), ("CsCl", 3), ("ZnS", 3), ("CuAu", 2)]:
    _sites, _ = gen_crystal_sites(_nm, 26.0)
    _sh = {}
    for _rx, _ry, _rz, _q in _sites:
        _n = round((_rx * _rx + _ry * _ry + _rz * _rz) * _c2)
        if 0 < _n <= 26 * 26 * _c2:
            _sh[_n] = _sh.get(_n, 0) + _q
    DIRECT_TABS[_nm] = [(arb(_n).sqrt() / arb(_c2).sqrt(), _w) for _n, _w in sorted(_sh.items()) if _w]


def e_arb_certified(name, x_in):
    """Certified 180-bit Arb evaluation of e_X(x) for ANY x in [0, 80].
    Uses grouped 3D Ewald for x < 6.0 and direct shell sum + rigorous spherical tail for x >= 6.0."""
    x = x_in if isinstance(x_in, arb) else arb(str(x_in))
    PI = arb.pi()
    S3 = arb(3).sqrt()
    S2 = arb(2).sqrt()
    if float(x.mid()) >= 6.0:
        tot = arb(0)
        for r, w in DIRECT_TABS[name]:
            tot += w * (-x * r).exp() / r
        # Rigorous spherical lattice tail beyond R = 26:
        R = arb(26)
        if name == "NaCl":
            v_r, d_r, n_s = arb(1), S3, 1
        elif name == "CsCl":
            a = 2 / S3
            v_r, d_r, n_s = a ** 3, a * S3, 2
        elif name == "ZnS":
            a = 4 / S3
            v_r, d_r, n_s = a ** 3, a * S3, 8
        elif name == "CuAu":
            v_r, d_r, n_s = S2, arb(2), 2
        u0 = R - 2 * d_r
        tb = n_s * (4 * PI / v_r) * (1 + d_r / u0) ** 2 * (-x * u0).exp() * (u0 / x + 1 / (x * x))
        return (tot + arb(0, float(tb.upper()) * 1.0001)) / 2

    if name == "ZnS":
        return arb("0.5") * e_arb_certified("CsCl", x) + (S3 / 4) * e_arb_certified("NaCl", 2 * x / S3)

    eta = arb("1.2")
    r_list, k_list, (v_real, d_real, n_sub, v_rec, d_rec, rec_pref, R_cut, K_cut) = EWALD_TABS[name]
    tot = arb(0)
    if x == 0:
        for r, w in r_list:
            tot += w * (eta * r).erfc() / r
    else:
        x_2e = x / (2 * eta)
        for r, w in r_list:
            er = eta * r
            xr = x * r
            fr = ((-xr).exp() * (er - x_2e).erfc() + xr.exp() * (er + x_2e).erfc()) / (2 * r)
            tot += w * fr
    x2 = x * x
    four_eta2 = 4 * eta * eta
    for kv, mw in k_list:
        k2x2 = kv * kv + x2
        tot += mw * (4 * PI * (-k2x2 / four_eta2).exp() / k2x2)
    if x == 0:
        self_term = 2 * eta / PI.sqrt()
    else:
        self_term = 2 * eta * (-x2 / four_eta2).exp() / PI.sqrt() - x * (x / (2 * eta)).erfc()
    tot -= self_term
    u0_r = arb(R_cut) - 2 * d_real
    tail_r = n_sub * (4 * PI / v_real) * (1 + d_real / u0_r) ** 2 * (-(eta * u0_r) ** 2).exp() / (2 * eta * eta)
    u0_k = arb(K_cut) - 2 * d_rec
    tail_k = rec_pref * (4 * PI / v_rec) * (1 + d_rec / u0_k) ** 2 * 4 * PI * (2 * eta * eta / u0_k) * (-(u0_k * u0_k) / four_eta2).exp()
    err = arb(0, float((tail_r + tail_k).upper()) * 1.0001)
    return (tot + err) / 2


# Validate our 1D theta evaluator against 3D explicit enumeration at x = 3.0 and certified Arb Ewald at x = 0, 0.05, 6.5
check_producer_site_equivalence()

print("\n=== CROSS-CHECK: 1D JACOBI-THETA vs 3D EXPLICIT ENUMERATION & CERTIFIED ARB EWALD ===")
for name in ["NaCl", "CsCl", "ZnS", "CuAu"]:
    sites, _ = gen_crystal_sites(name, 22.0)
    tot3d = 0.0
    for rx, ry, rz, q in sites:
        r = math.sqrt(rx * rx + ry * ry + rz * rz)
        if 1e-12 < r <= 22.0:
            tot3d += q * math.exp(-3.0 * r) / r
    e3d = 0.5 * tot3d
    eth = float(e_yukawa_mp(name, "3.0"))
    e_u1 = e_yukawa_mp(name, "0.05", u0=mp.mpf("1.3"))
    e_u2 = e_yukawa_mp(name, "0.05", u0=mp.mpf("2.7"))
    arb0 = e_arb_certified(name, "0")
    mp0 = e_yukawa_mp(name, "0")
    arb005 = e_arb_certified(name, "0.05")
    arb65 = e_arb_certified(name, "6.5")
    mp65 = e_yukawa_mp(name, "6.5")
    print(f"{name:4s}: |theta(3.0)-3D(3.0)|={abs(eth - e3d):.2e} | "
          f"|u0_1.3-u0_2.7|(0.05)={float(abs(e_u1 - e_u2)):.2e} | "
          f"|theta(0)-Arb(0)|={abs(float(mp0 - mp.mpf(arb0.str(50, radius=False)))):.2e} (rad={float(arb0.rad()):.2e}) | "
          f"|theta(6.5)-ArbDirect(6.5)|={abs(float(mp65 - mp.mpf(arb65.str(50, radius=False)))):.2e} (rad={float(arb65.rad()):.2e})")
    assert abs(eth - e3d) < 1e-14
    assert abs(e_u1 - e_u2) < mp.mpf("1e-45")
    assert abs(mp0 - mp.mpf(arb0.str(50, radius=False))) < mp.mpf("1e-45") and float(arb0.rad()) < 1e-45
    assert abs(e_u1 - mp.mpf(arb005.str(50, radius=False))) < mp.mpf("1e-45") and float(arb005.rad()) < 1e-45

print("\n=== MADELUNG CONSTANTS AT x = 0 (M_X = -2 * e_X(0), contact distance d = 1) ===")
for name in ["CsCl", "NaCl", "ZnS", "CuAu"]:
    arb_val = e_arb_certified(name, "0")
    M_arb = -2 * arb_val
    print(f"  {name:4s}: e(0) = {arb_val.str(25, radius=False)} | M_{name} = {M_arb.str(35, radius=False)} (rad={float(M_arb.rad()):.2e})")

for xv in ["0", "0.05", "0.2", "1.5"]:
    lhs = e_yukawa_mp("ZnS", xv)
    rhs = mp.mpf("0.5") * e_yukawa_mp("CsCl", xv) + (mp.sqrt(3) / 4) * e_yukawa_mp("NaCl", mp.mpf(xv) * 2 / mp.sqrt(3))
    print(f"  Identity check e_ZnS({xv}) == 1/2 e_CsCl({xv}) + sqrt(3)/4 e_NaCl(2x/sqrt(3)): diff = {float(abs(lhs - rhs)):.2e}")
    assert abs(lhs - rhs) < mp.mpf("1e-44")


# ============================================================================
# 4. A1: UNEXPLORED SMALL-X [0, 0.2) + SHIFTED/FULL GRID SCAN IN CERTIFIED ARB
# ============================================================================
S3_A = arb(3).sqrt()
dC_A = S3_A / 2 * (arb(2) ** (arb(1) / 3))
dZ_A = S3_A / 2

small_xs = ["0", "0.001", "0.005", "0.01", "0.02", "0.05", "0.1", "0.15", "0.19", "0.2"]
print("\n=== SMALL SCREENING x IN [0, 0.2] (CERTIFIED ARB, NOT COVERED BY PRODUCER) ===")
print(f"{'x':>6s} | {'B1: ZnS-NaCl':>14s} | {'B6a: CuAu-CsCl':>14s} | {'B6b: CuAu-NaCl':>14s} | {'CuAu-ZnS':>12s} | {'B2a: Na-Zn(eq)':>14s} | {'B2b: Cs-Na(eq)':>14s}")
for xs in small_xs:
    xv = arb(xs)
    eN = e_arb_certified("NaCl", xv)
    eC = e_arb_certified("CsCl", xv)
    eZ = e_arb_certified("ZnS", xv)
    eA = e_arb_certified("CuAu", xv)
    eC_eq = e_arb_certified("CsCl", xv * dC_A) / dC_A
    eZ_eq = e_arb_certified("ZnS", xv * dZ_A) / dZ_A
    print(f"{xs:>6s} | {float((eZ - eN).mid()):+14.9f} | {float((eA - eC).mid()):+14.9f} | {float((eA - eN).mid()):+14.9f} | "
          f"{float((eA - eZ).mid()):+12.8f} | {float((eN - eZ_eq).mid()):+14.9f} | {float((eC_eq - eN).mid()):+14.9f}")

scan_xs_str = (
    [f"{0.005 * i:.3f}" for i in range(41)]  # 0.000, 0.005, ..., 0.200
    + [f"{0.223 + 0.08 * i:.3f}" for i in range(123)]  # shifted off-grid up to ~10.063
    + [f"{10.37 + 1.0 * i:.2f}" for i in range(50)]
    + ["0.2", "1.0", "2.0", "8.0", "60.0"]
)
scan_xs = sorted(set(scan_xs_str), key=float)

wrong = {"B1": [], "B6a": [], "B6b_pos": [], "B2a": [], "B2b": [], "D_CsNa": []}
min_exp = {"B1": (1e9, None), "B6a": (1e9, None), "B6b": (1e9, None)}
monotone_exp = {"B1": True, "B6a": True, "B6b": True, "D_CsNa": True}
prev_exp = {}
at_02 = {}
at_60 = {}

for xs in scan_xs:
    xv = arb(xs)
    eN = e_arb_certified("NaCl", xv)
    eC = e_arb_certified("CsCl", xv)
    eZ = e_arb_certified("ZnS", xv)
    eA = e_arb_certified("CuAu", xv)
    eC_eq = e_arb_certified("CsCl", xv * dC_A) / dC_A
    eZ_eq = e_arb_certified("ZnS", xv * dZ_A) / dZ_A

    d_b1 = eZ - eN
    d_b6a = eA - eC
    d_b6b = eA - eN
    d_b2a = eN - eZ_eq
    d_b2b = eC_eq - eN
    d_csna = eN - eC

    if not bool(d_b1 > 0): wrong["B1"].append(xs)
    if not bool(d_b6a > 0): wrong["B6a"].append(xs)
    if not bool(d_b6b > 0): wrong["B6b_pos"].append(xs)
    if not bool(d_b2a > 0): wrong["B2a"].append(xs)
    if not bool(d_b2b > 0): wrong["B2b"].append(xs)
    if not bool(d_csna > 0): wrong["D_CsNa"].append(xs)

    ex = xv.exp()
    cur_exp = {"B1": ex * d_b1, "B6a": ex * d_b6a, "B6b": ex * d_b6b, "D_CsNa": ex * d_csna}
    for k in min_exp:
        if float(cur_exp[k].mid()) < min_exp[k][0]:
            min_exp[k] = (float(cur_exp[k].mid()), float(xs))
    if prev_exp:
        for k in monotone_exp:
            if not bool(cur_exp[k] > prev_exp[k]):
                monotone_exp[k] = False
    prev_exp = cur_exp

    if float(xs) == 0.2:
        at_02 = {"B1": (float(d_b1.mid()), float((ex * d_b1).mid())),
                 "B6a": (float(d_b6a.mid()), float((ex * d_b6a).mid())),
                 "B6b": (float(d_b6b.mid()), float((ex * d_b6b).mid())),
                 "B2a": (float(d_b2a.mid()), float((ex * d_b2a).mid())),
                 "B2b": (float(d_b2b.mid()), float((ex * d_b2b).mid())),
                 "D": float(d_csna.mid())}
    if float(xs) == 60.0:
        at_60 = {"B1": float((ex * d_b1).mid()), "B6a": float((ex * d_b6a).mid()),
                 "B6b": float((ex * d_b6b).mid()), "B2a": float((ex * d_b2a).mid()),
                 "B2b": float((ex * d_b2b).mid())}

print(f"\n=== FULL INDEPENDENT ARB CERTIFIED SCAN ({len(scan_xs)} points on [0, 60], including 41 points in [0, 0.2]) ===")
print("Not-certified-positive counts (testing strict Arb > 0 on all [0, 60]):", {k: len(v) for k, v in wrong.items()})
print("Minima of exp(x)*diff on [0, 60] (attained at x = 0!):", min_exp)
print("Is exp(x)*diff strictly increasing across all 217 points on [0, 60]?:", monotone_exp)
print("Exact infinite-lattice values at x = 0.2 (diff, exp(0.2)*diff):", at_02)
print("Exact infinite-lattice exp(60)*diff at x = 60:", at_60)


# ============================================================================
# 5. B2 INVERSE POWERS (p = 4, 6, 9, 12) & B5 MONOTONICITY OF D_p
# ============================================================================
mp.mp.dps = 40
dC = mp.sqrt(3) / 2 * (mp.mpf(2) ** (mp.mpf(1) / 3))
dZ = mp.sqrt(3) / 2

print("\n=== B2: EQUAL-DENSITY INVERSE POWERS (INFINITE-LATTICE THETA-MELLIN vs PRODUCER R=120) ===")
prod_b2 = {
    4: (-2.761287, -1.931581, -1.425086),
    6: (-4.257582, -2.394222, -1.530235),
    9: (-7.094124, -2.762332, -1.428240),
    12: (-11.157047, -2.911514, -1.212661),
}
for p in (4, 6, 9, 12):
    ez = e_power_mp("ZnS", p) * (dZ ** (-p))
    en = e_power_mp("NaCl", p)
    ec = e_power_mp("CsCl", p) * (dC ** (-p))
    pz, pn, pc = prod_b2[p]
    print(f"  p={p:2d}: ZnS={mp.nstr(ez, 12)} (prod {pz:.6f}, err={float(ez-pz):+.2e}) | "
          f"NaCl={mp.nstr(en, 12)} (prod {pn:.6f}, err={float(en-pn):+.2e}) | "
          f"CsCl={mp.nstr(ec, 12)} (prod {pc:.6f}, err={float(ec-pc):+.2e}) | ordered={ez < en < ec}")

print("\n=== B5: DIRECT THETA-MELLIN ANALYTIC CONTINUATION OF D_p = E_NaCl(p) - E_CsCl(p) ===")
for p_sub in ["0.1", "0.25", "0.5", "0.75", "1.0", "1.01", "1.02", "1.05"]:
    en = e_power_mp("NaCl", p_sub)
    ec = e_power_mp("CsCl", p_sub)
    dp = en - ec
    print(f"  sub/near-Coulomb p={p_sub:>4s}: E_NaCl={float(en):+.10f}, E_CsCl={float(ec):+.10f}, D_p={mp.nstr(dp, 15)}, rel_gap={float(dp/abs(ec)):.6%}")

ps_b5 = [1.05, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2, 2.2, 2.4, 2.6, 2.8, 3,
         3.25, 3.5, 3.75, 4, 4.5, 5, 5.5, 6, 6.5, 7, 7.5, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 22, 23, 24]
prod_b5_str = ("1.05:0.00815 1.1:0.00877 1.2:0.01008 1.3:0.01149 1.4:0.01299 1.5:0.01460 1.6:0.01630 "
               "1.7:0.01810 1.8:0.02001 1.9:0.02202 2:0.02413 2.2:0.02868 2.4:0.03365 2.6:0.03904 "
               "2.8:0.04486 3:0.05110 3.25:0.05948 3.5:0.06849 3.75:0.07813 4:0.08835 4.5:0.11048 "
               "5:0.13465 5.5:0.16060 6:0.18805 6.5:0.21671 7:0.24628 7.5:0.27651 8:0.30712 9:0.36855 "
               "10:0.42892 11:0.48695 12:0.54173 13:0.59268 14:0.63949 15:0.68207 16:0.72047 18:0.78547 "
               "20:0.83655 22:0.87608 23:0.89226 24:0.90638")
prod_b5 = {float(kv.split(":")[0]): float(kv.split(":")[1]) for kv in prod_b5_str.split()}

b5_exact = []
max_round_diff = 0.0
for p in ps_b5:
    dp = e_power_mp("NaCl", str(p)) - e_power_mp("CsCl", str(p))
    b5_exact.append((p, dp))
    rd = round(float(dp), 5)
    diff = abs(rd - prod_b5[float(p)])
    max_round_diff = max(max_round_diff, diff)
    if diff > 0:
        print(f"  5-dec rounding diff at p={p}: exact={float(dp):.10f} (round5={rd:.5f}) vs prod={prod_b5[float(p)]:.5f}")

decreases = [b5_exact[i][0] for i in range(1, len(b5_exact)) if b5_exact[i][1] <= b5_exact[i - 1][1]]
print(f"  All 41 B5 points checked: decreases={decreases}, max 5-dec diff vs z_output.txt = {max_round_diff:.2e}")
print(f"  Exact D_1.05 = {mp.nstr(b5_exact[0][1], 14)} | D_2 = {mp.nstr(dict(b5_exact)[2], 14)} | "
      f"D_3 = {mp.nstr(dict(b5_exact)[3], 14)} | D_3.5 = {mp.nstr(dict(b5_exact)[3.5], 14)} | "
      f"D_4 = {mp.nstr(dict(b5_exact)[4], 14)} | D_24 = {mp.nstr(b5_exact[-1][1], 14)}")

# Check producer's quadratic head error at p = 1.05, 1.1, 1.5, 2.0
D0_p = mp.mpf("0.00755508921890")
D02_exact = e_yukawa_mp("NaCl", "0.2") - e_yukawa_mp("CsCl", "0.2")
K0_p = mp.mpf("0.2")
cq_p = (D0_p - D02_exact) / (K0_p ** 2)
for p_chk in [1.05, 1.1, 1.5, 2.0, 3.0]:
    pm = mp.mpf(str(p_chk))
    head_prod = D0_p * (K0_p ** (pm - 1)) / mp.gamma(pm) - cq_p * (K0_p ** (pm + 1)) / ((pm + 1) * mp.gamma(pm - 1))
    dp_ex = dict(b5_exact)[p_chk]
    print(f"  B5 [0, 0.2] head weight at p={p_chk}: head={float(head_prod):.8f} ({float(head_prod/dp_ex):.1%} of D_p={float(dp_ex):.8f})")


# ============================================================================
# 6. A4: PIECE-3 CROSSOVER THRESHOLDS x_2 FOR ARTICLE 4 SECTION 3 METHOD
# ============================================================================
print("\n=== A4: ARTICLE 4 SECTION 3 PIECE-3 LARGE-X CROSSOVER THRESHOLDS ===")
# Generate shells to R = 25 for each crystal
shells_cache = {}
for name, c2 in [("NaCl", 1), ("CsCl", 3), ("ZnS", 3), ("CuAu", 2)]:
    sites, _ = gen_crystal_sites(name, 25.0)
    sc = math.sqrt(c2)
    sh = {}
    for rx, ry, rz, q in sites:
        n = round((rx * rx + ry * ry + rz * rz) * c2)
        if 0 < n <= 25 * 25 * c2:
            sh[n] = sh.get(n, 0) + q
    shells_cache[name] = [(math.sqrt(n / c2), w) for n, w in sorted(sh.items()) if w != 0]

def piece3_lower_bound(pos_lat, pos_d, neg_lat, neg_d, d_min, c_lead, x):
    """Analytic Piece-3 bound: c_lead - 0.5 * (all negative terms in exp(x*d_min)*(E_pos - E_neg) with R > d_min)."""
    neg_sum = 0.0
    # E_pos = 0.5 * sum w * exp(-x * pos_d * r)/(pos_d * r) -> negative terms are w < 0 with pos_d * r > d_min
    for r, w in shells_cache[pos_lat]:
        R = pos_d * r
        if R > d_min + 1e-12 and w < 0:
            neg_sum += 0.5 * (-w) * math.exp(-x * (R - d_min)) / R
    # -E_neg -> negative terms are w > 0 with neg_d * r > d_min
    for r, w in shells_cache[neg_lat]:
        R = neg_d * r
        if R > d_min + 1e-12 and w > 0:
            neg_sum += 0.5 * w * math.exp(-x * (R - d_min)) / R
    return c_lead - neg_sum

cases_a4 = [
    ("Ref: NaCl - CsCl (eq contact, Art. 4)", "NaCl", 1.0, "CsCl", 1.0, 1.0, 1.0),
    ("B1:  ZnS - NaCl (eq contact)", "ZnS", 1.0, "NaCl", 1.0, 1.0, 1.0),
    ("B6a: CuAu - CsCl (eq contact, net shells)", "CuAu", 1.0, "CsCl", 1.0, 1.0, 2.0),
    ("B6b: CuAu - NaCl (eq contact, net shells)", "CuAu", 1.0, "NaCl", 1.0, 1.0, 1.0),
    ("B2a: NaCl - ZnS (eq density)", "NaCl", 1.0, "ZnS", float(dZ), float(dZ), 2.0 / float(dZ)),
    ("B2b: CsCl - NaCl (eq density)", "CsCl", float(dC), "NaCl", 1.0, 1.0, 3.0),
]
for label, pL, pd, nL, nd, dmin, clead in cases_a4:
    # Find crossover x where piece3_lower_bound > 0
    lo_x, hi_x = 0.5, 30.0
    for xv in [0.5 * k for k in range(1, 61)]:
        if piece3_lower_bound(pL, pd, nL, nd, dmin, clead, xv) > 0:
            hi_x = xv
            lo_x = xv - 0.5
            break
    for _ in range(50):
        mid = 0.5 * (lo_x + hi_x)
        if piece3_lower_bound(pL, pd, nL, nd, dmin, clead, mid) > 0:
            hi_x = mid
        else:
            lo_x = mid
    x_cross = 0.5 * (lo_x + hi_x)
    b8 = piece3_lower_bound(pL, pd, nL, nd, dmin, clead, 8.0)
    b10 = piece3_lower_bound(pL, pd, nL, nd, dmin, clead, 10.0)
    print(f"  {label:42s}: Piece-3 closes for x >= {x_cross:.3f} (bound at x=8: {b8:+.4f}, at x=10: {b10:+.4f})")

print(f"\nCompleted Part A verification in {time.time() - T0:.2f} s.")
