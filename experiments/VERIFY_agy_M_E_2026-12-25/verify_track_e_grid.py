"""Independent verification script for Track E (Items 1 and 2):
1. Recomputes Z_X(sigma) for rock salt (nacl), CsCl (cscl), and zinc blende (zns)
   on a 61-point rational grid (60 evenly-spaced points + sigma = 1.5) of each preregistered interval:
     nacl: [0.55, 2.24]
     cscl: [0.55, 2.310]
     zns:  [0.55, 2.200]
   using TWO independent methods in mpmath (35 decimal digits), NEITHER of which uses the producer's
   t=1 Arb formula as coded:
     Method A (all 61 points x 3 crystals = 183 points): Independent Ewald / incomplete-gamma sum in mpmath
       with a DIFFERENT splitting point lambda = 1.37 (and minimal period P = 2 for CsCl instead of P = 4).
     Method B (cross-check on 7 points x 3 crystals = 21 points, including endpoints and sigma = 1.5):
       Pure 1D Jacobi-theta Mellin integral quadrature (mpmath.quad) split at lambda = 0.73 using closed-form
       1D Jacobi theta identities and Jacobi's imaginary transformation (no 3D shell tables at all).
2. Imports Zfun from experiments/E_real_axis_sign/sign_real_axis.py ONLY to compare signs and values
   across all 61 grid points per crystal (printing a 7-point comparison table per crystal).
3. Audits every inequality in Proofs 1, 2, 3 of Track E RESULT.md, checks python-flint's lower()/upper()
   and float(err.upper())*1.0000001 behavior, and verifies crystal structures & Madelung constants.
"""
import cmath
import os
import sys
sys.dont_write_bytecode = True
from fractions import Fraction
from flint import arb, ctx
from mpmath import mp, mpf, exp as mpexp, pi as mppi, gamma as mpgamma, gammainc, quad, inf, power, nstr

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, "experiments", "E_real_axis_sign"))
from sign_real_axis import Zfun  # imported ONLY for comparison as instructed

mp.dps = 35


# --- Method A (all 61 points x 3 crystals): Independent Ewald in mpmath with split lambda = 1.37 ---
def build_ewald_mp_tables(crystal, n_max=55, m_max=450):
    """Build shell tables independently from crystallographic basis vectors (P=2 for NaCl & CsCl, P=4 for ZnS)."""
    if crystal == "nacl":
        P = 2
        basis = [
            ((i, j, k), 1 if (i + j + k) % 2 == 0 else -1)
            for i in range(2) for j in range(2) for k in range(2)
        ]
    elif crystal == "cscl":
        # Minimal primitive cubic period of CsCl in doubled coordinates is P = 2 (producer used supercell P = 4)
        P = 2
        basis = [((0, 0, 0), 1), ((1, 1, 1), -1)]
    elif crystal == "zns":
        P = 4
        cations = [(0, 0, 0), (0, 2, 2), (2, 0, 2), (2, 2, 0)]
        anions = [(1, 1, 1), (1, 3, 3), (3, 1, 3), (3, 3, 1)]
        basis = [(c, 1) for c in cations] + [(a, -1) for a in anions]
    else:
        raise ValueError(crystal)

    a_sh = [0] * (n_max + 1)
    R = int(n_max ** 0.5) + 1
    lim_cell = R // P + 2
    for (bx, by, bz), q in basis:
        for mx in range(-lim_cell, lim_cell + 1):
            x = bx + P * mx
            if abs(x) > R:
                continue
            for my in range(-lim_cell, lim_cell + 1):
                y = by + P * my
                if abs(y) > R:
                    continue
                for mz in range(-lim_cell, lim_cell + 1):
                    z = bz + P * mz
                    n = x * x + y * y + z * z
                    if 0 < n <= n_max:
                        a_sh[n] += q

    d_sh = [0] * (m_max + 1)
    Rm = int(m_max ** 0.5) + 1
    sf_mod = {}
    for kx in range(P):
        for ky in range(P):
            for kz in range(P):
                val = sum(
                    q * cmath.exp(2j * cmath.pi * (kx * bx + ky * by + kz * bz) / P)
                    for (bx, by, bz), q in basis
                )
                sf_mod[(kx, ky, kz)] = round(val.real)
    for kx in range(-Rm, Rm + 1):
        for ky in range(-Rm, Rm + 1):
            for kz in range(-Rm, Rm + 1):
                m = kx * kx + ky * ky + kz * kz
                if 0 < m <= m_max:
                    d_sh[m] += sf_mod[(kx % P, ky % P, kz % P)]
    return P, a_sh, d_sh


def z_ewald_mp(P, a_sh, d_sh, s_frac, lam=mpf("1.37")):
    s = mpf(s_frac.numerator) / mpf(s_frac.denominator)
    s1 = mpf(0)
    for n, an in enumerate(a_sh):
        if n > 0 and an:
            s1 += an * power(mppi * n, -s) * gammainc(s, mppi * n * lam)
    h = mpf("1.5") - s
    s2 = mpf(0)
    p2 = P * P
    for m, dm in enumerate(d_sh):
        if m > 0 and dm:
            base = mppi * m / p2
            s2 += dm * power(base, -h) * gammainc(h, base / lam)
    s2 /= P ** 3
    pole = power(lam, s) / s
    return power(mppi, s) / mpgamma(s) * (s1 + s2 - pole)


# --- Method B (7-point cross-check per crystal): Pure 1D Jacobi-theta Mellin quadrature split at lambda = 0.73 ---
def j_theta3(w, terms=12):
    # For w >= 0.34, exp(-pi * 12^2 * 0.34) < exp(-153) < 1e-66
    return 1 + 2 * sum(mpexp(-mppi * n * n * w) for n in range(1, terms))


def j_theta4(w, terms=12):
    return 1 + 2 * sum(((-1) ** n) * mpexp(-mppi * n * n * w) for n in range(1, terms))


def j_theta2(w, terms=12):
    return 2 * sum(mpexp(-mppi * (n + mpf("0.5")) ** 2 * w) for n in range(0, terms))


def theta_direct_minus_1(crystal, t):
    if crystal == "nacl":
        return j_theta4(t, 10) ** 3 - 1
    elif crystal == "cscl":
        return j_theta3(4 * t, 7) ** 3 - j_theta2(4 * t, 7) ** 3 - 1
    elif crystal == "zns":
        return mpf("0.5") * (j_theta3(4 * t, 7) ** 3 + j_theta4(4 * t, 7) ** 3 - j_theta2(4 * t, 7) ** 3) - 1
    raise ValueError(crystal)


def theta_dual_transformed(crystal, u):
    if crystal == "nacl":
        return j_theta2(u, 10) ** 3
    elif crystal == "cscl":
        return (j_theta3(u / 4, 14) ** 3 - j_theta4(u / 4, 14) ** 3) / 8
    elif crystal == "zns":
        return (j_theta3(u / 4, 14) ** 3 + j_theta2(u / 4, 14) ** 3 - j_theta4(u / 4, 14) ** 3) / 16
    raise ValueError(crystal)


def z_mellin_1d_theta(crystal, s_frac, lam=mpf("0.73")):
    s = mpf(s_frac.numerator) / mpf(s_frac.denominator)
    inv_lam = 1 / lam
    i1 = quad(lambda t: power(t, s - 1) * theta_direct_minus_1(crystal, t), [lam, 4, inf])
    i2 = quad(lambda u: power(u, mpf("0.5") - s) * theta_dual_transformed(crystal, u), [inv_lam, 12, inf])
    pole = power(lam, s) / s
    return power(mppi, s) / mpgamma(s) * (i1 + i2 - pole)


def audit_proofs_and_arb():
    print("=== TRACK E AUDIT OF PROOFS 1, 2, 3 AND ARB SEMANTICS ===", flush=True)
    ctx.prec = 110
    pi = arb.pi()

    b_test = arb("1.5") + arb(0, "1e-5")
    lo, hi = b_test.lower(), b_test.upper()
    print(f"arb.lower()/upper() test on {b_test}:")
    print(f"  lo.rad() == 0: {bool(lo.rad() == 0)}, hi.rad() == 0: {bool(hi.rad() == 0)}")
    print(f"  lo <= b_test <= hi: {bool(lo <= b_test and b_test <= hi)} (lo={lo}, hi={hi})")
    x0 = pi / 4
    g0 = x0.gamma_upper(arb(0))
    print(f"  (pi/4).gamma_upper(arb(0)) = {g0} (radius = {g0.rad()})")

    c2_step1 = arb(27) / (pi - arb(3) / 2)
    ratio_n1 = arb(2).sqrt() * (-pi).exp()
    ratio_n61 = (arb(62) / 61).sqrt() * (-pi).exp()
    geom_1 = arb(1) / (arb(1) - arb("0.062"))
    lit_prod_p2 = arb("1.07") * arb("16.5") * (-pi).exp()
    unrounded_prod_p2 = (arb(1) / (arb(1) - ratio_n1)) * c2_step1 * (-pi).exp()
    unrounded_n60_p2 = (arb(1) / (arb(1) - ratio_n61)) * c2_step1 * (-pi).exp()
    print("\nProof 2 check:")
    print(f"  27 / (pi - 3/2) = {c2_step1.str(12, radius=False)} (< 16.5? {bool(c2_step1 < arb('16.5'))})")
    print(f"  ratio sqrt((n+1)/n)*exp(-pi): at n=1 -> {ratio_n1.str(10, radius=False)}, at n=61 -> {ratio_n61.str(10, radius=False)} (< 0.062? {bool(ratio_n1 < arb('0.062'))})")
    print(f"  1 / (1 - 0.062) = {geom_1.str(10, radius=False)} (< 1.07? {bool(geom_1 < arb('1.07'))})")
    print(f"  LITERAL written product 1.07 * 16.5 * exp(-pi) = {lit_prod_p2.str(12, radius=False)} (< 0.76? {bool(lit_prod_p2 < arb('0.76'))} <-- NOTE: 0.76294 > 0.76!)")
    print(f"  Unrounded product (n>=1) = {unrounded_prod_p2.str(12, radius=False)}, (n>=61) = {unrounded_n60_p2.str(12, radius=False)} (both < 0.76, and << 2*(61)=122)")

    c3_step1 = arb(27 * 16) / pi
    ratio_m401 = (arb(402) / 401).sqrt() * (-pi / 16).exp()
    geom_2 = arb(1) / (arb(1) - arb("0.823"))
    lit_prod_p3 = arb("5.65") * arb("137.6") * (-pi / 16).exp()
    print("\nProof 3 check:")
    print(f"  27 * 16 / pi = {c3_step1.str(12, radius=False)} (< 137.6? {bool(c3_step1 < arb('137.6'))})")
    print(f"  sqrt(402/401) * exp(-pi/16) = {ratio_m401.str(12, radius=False)} (< 0.823? {bool(ratio_m401 < arb('0.823'))})")
    print(f"  1 / (1 - 0.823) = {geom_2.str(12, radius=False)} (< 5.65? {bool(geom_2 < arb('5.65'))})")
    print(f"  5.65 * 137.6 * exp(-pi/16) = {lit_prod_p3.str(12, radius=False)} (< 640? {bool(lit_prod_p3 < arb('640'))}, << 1700)")

    for cr in ("nacl", "cscl", "zns"):
        zf = Zfun(cr)
        err = zf.t1 + zf.t2
        rad_used = arb(float(err.upper()) * 1.0000001)
        print(f"  {cr}: err.upper() = {err.upper().str(10, radius=False)}, float*1.0000001 >= err.upper()? {bool(rad_used >= err.upper())}", flush=True)


def main():
    audit_proofs_and_arb()

    intervals = [
        ("nacl", Fraction(55, 100), Fraction(224, 100)),
        ("cscl", Fraction(55, 100), Fraction(2310, 1000)),
        ("zns", Fraction(55, 100), Fraction(2200, 1000)),
    ]

    print("\n=== TRACK E 61-POINT INDEPENDENT GRID COMPARISON ===", flush=True)
    for cr, lo, hi in intervals:
        pts = [lo + (hi - lo) * i / 59 for i in range(60)]
        if Fraction(3, 2) not in pts:
            pts.append(Fraction(3, 2))
        pts.sort()

        zf_prod = Zfun(cr)
        P_ew, a_ew, d_ew = build_ewald_mp_tables(cr, n_max=55, m_max=450 if cr != "zns" else 1800)

        max_gap_prod = mpf(0)
        max_gap_ab = mpf(0)
        all_neg_our = True
        all_neg_prod = True
        min_val = mpf(0)
        max_val = mpf("-1e9")
        monotone_dec = True
        prev_v = None

        idx_15 = pts.index(Fraction(3, 2))
        show_indices = sorted(list({0, 10, 22, idx_15, 42, 52, len(pts) - 1}))

        print(f"\nCrystal: {cr} on [{float(lo)}, {float(hi)}], {len(pts)} grid points:", flush=True)
        for idx, p in enumerate(pts):
            v_ew = z_ewald_mp(P_ew, a_ew, d_ew, p)
            ctx.prec = 110
            s_arb = arb(p.numerator) / arb(p.denominator)
            v_prod_ball = zf_prod(s_arb)
            v_prod_mp = mpf(v_prod_ball.mid().str(34, radius=False))

            gap_prod = abs(v_ew - v_prod_mp)
            if gap_prod > max_gap_prod:
                max_gap_prod = gap_prod

            if v_ew >= 0:
                all_neg_our = False
            if not (v_prod_ball.upper() < 0):
                all_neg_prod = False

            if v_ew > max_val:
                max_val = v_ew
            if v_ew < min_val or idx == 0:
                min_val = v_ew
            if prev_v is not None and v_ew >= prev_v:
                monotone_dec = False
            prev_v = v_ew

            if idx in show_indices:
                v_mellin = z_mellin_1d_theta(cr, p)
                gap_ab = abs(v_ew - v_mellin)
                if gap_ab > max_gap_ab:
                    max_gap_ab = gap_ab
                print(
                    f"  sigma={float(p):8.5f} ({str(p):>9s}): Ew(1.37)={nstr(v_ew, 18):>22s} | "
                    f"1D-Theta(0.73)={nstr(v_mellin, 18):>22s} | Prod(Arb)={v_prod_ball.mid().str(18, radius=False):>22s} | "
                    f"gap_prod={nstr(gap_prod, 3)} | gap_1D={nstr(gap_ab, 3)}",
                    flush=True,
                )

        print(
            f"  Summary {cr}: points={len(pts)}, all_negative(ours)={all_neg_our}, all_negative(prod)={all_neg_prod}, "
            f"strictly_decreasing_on_grid={monotone_dec}, range=[{nstr(min_val, 8)}, {nstr(max_val, 8)}], "
            f"max |Ew(1.37) - Prod| = {nstr(max_gap_prod, 3)}, max |Ew(1.37) - 1D-Theta(0.73)| = {nstr(max_gap_ab, 3)}",
            flush=True,
        )


if __name__ == "__main__":
    main()
