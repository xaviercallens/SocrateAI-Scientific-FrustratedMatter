#!/usr/bin/env python3
"""
Independent cross-family verification script for Piece 1 (Track Y).
Computes D_p = E_NaCl(p) - E_CsCl(p) at equal contact distance d = 1, unit charges q = +-1,
energy per ion = (1/2) * sum_{r != 0} q_0 * q(r) * r^(-p), using three independent methods:
  Method A: Rigorous Arb ball-arithmetic (python-flint) Jacobi-theta / Mellin representation (infinite lattice).
  Method B: High-precision mpmath (60 dps) Jacobi-theta / Mellin quadrature + exact Yukawa-theta D(k) check.
  Method C: Explicit 3D coordinate enumeration (i, j, k) (validated against naive (-12..12)^3 loop, no 1D convolution)
            at R = 400 and R = 600.
"""
import math
import mpmath as mp
import flint

flint.ctx.dps = 50
mp.mp.dps = 60


# ==============================================================================
# Method A: Rigorous Arb ball-arithmetic Jacobi-theta / Mellin representation
# ==============================================================================
def arb_theta_integrals(p_val, N_theta=14):
    """
    Certified infinite-lattice E_NaCl(p), E_CsCl(p), and D_p = E_NaCl(p) - E_CsCl(p)
    via Jacobi theta functions and Poisson summation split at t = 1.
    Valid for all real p > 0 (gives analytic continuation for 0 < p <= 3, and
    equals the absolutely convergent lattice sum for p > 3).
    """
    p = flint.arb(str(p_val)) if isinstance(p_val, (int, float, str)) else flint.arb(p_val)
    s = p / 2
    pi_acb = flint.acb.pi()
    pi_arb = flint.arb.pi()

    def th3_trunc(t):
        acc = flint.acb(0)
        for n in range(1, N_theta + 1):
            acc += (-pi_acb * (n * n) * t).exp()
        return flint.acb(1) + 2 * acc

    def th4_trunc(t):
        acc = flint.acb(0)
        for n in range(1, N_theta + 1):
            term = (-pi_acb * (n * n) * t).exp()
            acc = acc - term if (n % 2 == 1) else acc + term
        return flint.acb(1) + 2 * acc

    def th2_trunc(t):
        acc = flint.acb(0)
        for n in range(0, N_theta + 1):
            h = flint.acb(2 * n + 1) / 2
            acc += (-pi_acb * (h * h) * t).exp()
        return 2 * acc

    s_acb = flint.acb(s)
    half_minus_s = flint.acb(flint.arb("0.5") - s)

    def nacl_integrand(t, _):
        t4 = th4_trunc(t)
        t2 = th2_trunc(t)
        return (t ** (s_acb - 1)) * (t4 ** 3 - 1) + (t ** half_minus_s) * (t2 ** 3)

    def cscl_integrand(t, _):
        t3 = th3_trunc(t)
        t4 = th4_trunc(t)
        t2 = th2_trunc(t)
        return (t ** (s_acb - 1)) * (t3 ** 3 - 1 - t2 ** 3) + (t ** half_minus_s) * (t3 ** 3 - t4 ** 3)

    # Subintervals keeping Bernstein ellipses strictly inside Re(t) > 0, up to T_max = 160
    intervals = [(1, 2), (2, 5), (5, 15), (15, 50), (50, 160)]
    I_nacl = flint.arb(0)
    I_cscl = flint.arb(0)
    for a, b in intervals:
        I_nacl += flint.acb.integral(nacl_integrand, a, b).real
        I_cscl += flint.acb.integral(cscl_integrand, a, b).real

    # Rigorous error bounds for (1) theta series truncation N_theta=14 on [1, 160]
    # and (2) integral tail on [160, inf), valid for 0 < p <= 60:
    assert float(p) > 0 and float(p) <= 60.0 and N_theta >= 14
    err_theta = (flint.arb(30) / (100 * pi_arb)) * (-100 * pi_arb).exp()
    err_tail = (flint.arb(222) / pi_arb) * (flint.arb(160) ** 29) * (-120 * pi_arb).exp()
    total_int_err = err_theta + err_tail

    I_nacl = I_nacl.union(flint.arb(I_nacl.mid(), I_nacl.rad() + total_int_err.upper()))
    I_cscl = I_cscl.union(flint.arb(I_cscl.mid(), I_cscl.rad() + total_int_err.upper()))

    pref_nacl = flint.arb("0.5") * (pi_arb ** s) / s.gamma()
    pref_cscl = flint.arb("0.5") * ((flint.arb(3) * pi_arb / 4) ** s) / s.gamma()

    E_nacl = pref_nacl * (-flint.arb(1) / s + I_nacl)
    E_cscl = pref_cscl * (-flint.arb(1) / s + I_cscl)
    D_p = E_nacl - E_cscl
    return E_nacl, E_cscl, D_p


# ==============================================================================
# Method B: High-precision mpmath (60 dps) for D_p and screened Yukawa D(k)
# ==============================================================================
def mp_theta_Dp(p_val, N_theta=16):
    p = mp.mpf(str(p_val))
    s = p / 2

    def th3(t):
        return 1 + 2 * mp.fsum(mp.exp(-mp.pi * n * n * t) for n in range(1, N_theta + 1))

    def th4(t):
        return 1 + 2 * mp.fsum(((-1) ** n) * mp.exp(-mp.pi * n * n * t) for n in range(1, N_theta + 1))

    def th2(t):
        return 2 * mp.fsum(mp.exp(-mp.pi * (n + mp.mpf("0.5")) ** 2 * t) for n in range(0, N_theta + 1))

    pts = [1, 2, 5, 15, 50, 160]
    I_na = mp.quad(lambda t: t ** (s - 1) * (th4(t) ** 3 - 1) + t ** (mp.mpf("0.5") - s) * (th2(t) ** 3), pts)
    I_cs = mp.quad(
        lambda t: t ** (s - 1) * (th3(t) ** 3 - 1 - th2(t) ** 3)
        + t ** (mp.mpf("0.5") - s) * (th3(t) ** 3 - th4(t) ** 3),
        pts,
    )
    E_na = mp.mpf("0.5") * (mp.pi ** s) / mp.gamma(s) * (-1 / s + I_na)
    E_cs = mp.mpf("0.5") * ((3 * mp.pi / 4) ** s) / mp.gamma(s) * (-1 / s + I_cs)
    return E_na, E_cs, E_na - E_cs


def mp_yukawa_D(kappa_val, N_theta=16):
    """
    Exact infinite-lattice Yukawa energy difference D(k) = E_NaCl(k) - E_CsCl(k)
    via exp(-k r)/r = int_0^inf u^(-1/2) exp(-pi r^2 u - k^2 / (4 pi u)) du.
    Note: NaCl has r_NaCl = |n|, CsCl has r_CsCl = (2/sqrt(3)) |n_or_half|.
    Using t = u for NaCl and t = (4/3) u for CsCl:
      exp(-k r_CsCl)/r_CsCl = (sqrt(3)/2) * int_0^inf t^(-1/2) exp(-pi |n_or_half|^2 t - k^2 / (3 pi t)) dt.
    """
    k = mp.mpf(str(kappa_val))

    def th3(t):
        return 1 + 2 * mp.fsum(mp.exp(-mp.pi * n * n * t) for n in range(1, N_theta + 1))

    def th4(t):
        return 1 + 2 * mp.fsum(((-1) ** n) * mp.exp(-mp.pi * n * n * t) for n in range(1, N_theta + 1))

    def th2(t):
        return 2 * mp.fsum(mp.exp(-mp.pi * (n + mp.mpf("0.5")) ** 2 * t) for n in range(0, N_theta + 1))

    alpha_na = k * k / (4 * mp.pi)
    alpha_cs = k * k / (3 * mp.pi)
    pts = [1, 2, 5, 15, 60, 250]

    # Split int_0^inf at t = 1 and map t -> 1/t on (0, 1):
    # int_0^1 t^(-1/2) (th4(t)^3 - 1) exp(-alpha/t) dt
    #   = int_1^inf t^(-3/2) (t^(3/2) th2(t)^3 - 1) exp(-alpha*t) dt
    #   = int_1^inf th2(t)^3 exp(-alpha*t) dt - int_1^inf t^(-3/2) exp(-alpha*t) dt.
    # Notice int_1^inf t^(-3/2) exp(-alpha*t) dt = 2*exp(-alpha) - 2*sqrt(pi*alpha)*erfc(sqrt(alpha))!
    def self_term(alpha):
        if alpha == 0:
            return mp.mpf(2)
        sa = mp.sqrt(alpha)
        return 2 * mp.exp(-alpha) - 2 * mp.sqrt(mp.pi) * sa * mp.erfc(sa)

    I_na = mp.quad(
        lambda t: t ** (-mp.mpf("0.5")) * (th4(t) ** 3 - 1) * mp.exp(-alpha_na / t)
        + (th2(t) ** 3) * mp.exp(-alpha_na * t),
        pts,
    )
    E_na = mp.mpf("0.5") * (I_na - self_term(alpha_na))

    I_cs = mp.quad(
        lambda t: t ** (-mp.mpf("0.5")) * (th3(t) ** 3 - 1 - th2(t) ** 3) * mp.exp(-alpha_cs / t)
        + (th3(t) ** 3 - th4(t) ** 3) * mp.exp(-alpha_cs * t),
        pts,
    )
    E_cs = mp.mpf("0.5") * (mp.sqrt(3) / 2) * (I_cs - self_term(alpha_cs))
    return E_na, E_cs, E_na - E_cs


# ==============================================================================
# Method C: Explicit 3D coordinate enumeration (i, j, k) (no 1D convolution)
# ==============================================================================
def validate_wedge_against_naive(R_test=12):
    """Verify wedge symmetry multiplicities against brute-force 3D loop (-R..R)^3."""
    # Brute-force NaCl and CsCl at p = 6
    p = 6.0
    na_brute = 0.0
    for i in range(-R_test, R_test + 1):
        for j in range(-R_test, R_test + 1):
            for k in range(-R_test, R_test + 1):
                r2 = i * i + j * j + k * k
                if 0 < r2 <= R_test * R_test:
                    q = -1.0 if ((i + j + k) & 1) else 1.0
                    na_brute += 0.5 * q * (r2 ** (-0.5 * p))

    M_max = int(math.floor(math.sqrt(3.0) * R_test))
    cs_brute = 0.0
    for mi in range(-M_max, M_max + 1):
        for mj in range(-M_max, M_max + 1):
            for mk in range(-M_max, M_max + 1):
                m2 = mi * mi + mj * mj + mk * mk
                if 0 < m2 <= 3 * R_test * R_test:
                    p0, p1, p2 = mi & 1, mj & 1, mk & 1
                    if p0 == p1 == p2:
                        q = -1.0 if p0 == 1 else 1.0
                        r = math.sqrt(m2 / 3.0)
                        if r <= R_test + 1e-12:
                            cs_brute += 0.5 * q * (r ** (-p))

    na_wedge, cs_wedge = direct_3d_wedge_sums(R_test, [p])
    err_na = abs(na_brute - na_wedge[p])
    err_cs = abs(cs_brute - cs_wedge[p])
    assert err_na < 1e-13 and err_cs < 1e-13, f"Wedge mismatch: {err_na}, {err_cs}"
    return err_na, err_cs


def direct_3d_wedge_sums(R_cut, p_list):
    """
    Pure-Python explicit enumeration of ordered non-negative 3D integer triples (i >= j >= k >= 0)
    for both NaCl (Z^3, r = sqrt(i^2+j^2+k^2) <= R_cut) and CsCl (BCC doubled coords,
    i = j = k mod 2, r = sqrt((i^2+j^2+k^2)/3) <= R_cut). Zero numpy dependency.
    """
    na_sums = {p: 0.0 for p in p_list}
    cs_sums = {p: 0.0 for p in p_list}
    half_neg_p = [(p, -0.5 * p) for p in p_list]

    # 1. NaCl: i^2 + j^2 + k^2 <= R_cut^2
    R2_na = int(math.floor(R_cut * R_cut + 1e-9))
    imax_na = math.isqrt(R2_na)
    isqrt = math.isqrt
    for i in range(1, imax_na + 1):
        i2 = i * i
        rem_i = R2_na - i2
        jmax = isqrt(rem_i)
        if jmax > i:
            jmax = i
        for j in range(0, jmax + 1):
            ij2 = i2 + j * j
            kmax = isqrt(R2_na - ij2)
            if kmax > j:
                kmax = j
            nnz_ij = 1 + (1 if j > 0 else 0)
            eq_ij = (i == j)
            par_ij = (i + j) & 1
            for k in range(0, kmax + 1):
                r2 = ij2 + k * k
                nnz = nnz_ij + (1 if k > 0 else 0)
                signs = 1 << nnz
                if eq_ij and j == k:
                    perms = 1
                elif eq_ij or j == k:
                    perms = 3
                else:
                    perms = 6
                w = -0.5 * (signs * perms) if ((par_ij ^ (k & 1)) == 1) else 0.5 * (signs * perms)
                fr2 = float(r2)
                for p, hnp in half_neg_p:
                    na_sums[p] += w * (fr2 ** hnp)

    # 2. CsCl: i = j = k (mod 2), i^2 + j^2 + k^2 <= 3 * R_cut^2
    R2_cs = int(math.floor(3.0 * R_cut * R_cut + 1e-9))
    imax_cs = isqrt(R2_cs)
    for i in range(1, imax_cs + 1):
        par = i & 1
        charge_half = -0.5 if par == 1 else 0.5
        i2 = i * i
        rem_i = R2_cs - i2
        jmax = isqrt(rem_i)
        if jmax > i:
            jmax = i
        for j in range(par, jmax + 1, 2):
            ij2 = i2 + j * j
            kmax = isqrt(R2_cs - ij2)
            if kmax > j:
                kmax = j
            nnz_ij = 1 + (1 if j > 0 else 0)
            eq_ij = (i == j)
            for k in range(par, kmax + 1, 2):
                m2 = ij2 + k * k
                nnz = nnz_ij + (1 if k > 0 else 0)
                signs = 1 << nnz
                if eq_ij and j == k:
                    perms = 1
                elif eq_ij or j == k:
                    perms = 3
                else:
                    perms = 6
                w = charge_half * (signs * perms)
                fr2 = m2 / 3.0
                for p, hnp in half_neg_p:
                    cs_sums[p] += w * (fr2 ** hnp)

    return na_sums, cs_sums


if __name__ == "__main__":
    print("=== 0. Control: Brute-force 3D loop vs 3D wedge enumerator (R=12) ===")
    ena, ecs = validate_wedge_against_naive(12)
    print(f"Wedge validation PASS: err_NaCl={ena:.2e}, err_CsCl={ecs:.2e}")

    print("\n=== 1. Control: Madelung constants at p = 1 (analytic continuation) ===")
    E_na1, E_cs1, D_1 = arb_theta_integrals(1)
    print(f"M_NaCl = -2*E_NaCl(1) = {-2 * E_na1}")
    print(f"M_CsCl = -2*E_CsCl(1) = {-2 * E_cs1}")
    print(f"D(k=0) = D_1          = {D_1}")

    print("\n=== 2. Certified Infinite-Lattice D_p (Arb 50 dps) vs mpmath (60 dps) ===")
    p_all = ["3.5", 4, 5, 6, 9, 12, 24, 60]
    arb_results = {}
    for pv in p_all:
        E_na, E_cs, D_arb = arb_theta_integrals(pv)
        _, _, D_mp = mp_theta_Dp(pv)
        arb_mp_diff = abs(D_arb - flint.arb(mp.nstr(D_mp, 55))).upper()
        arb_results[float(pv)] = (E_na, E_cs, D_arb, D_mp)
        print(f"p = {str(pv):>4s}:")
        print(f"  E_NaCl(inf) [Arb] = {E_na}")
        print(f"  E_CsCl(inf) [Arb] = {E_cs}")
        print(f"  D_p(inf)    [Arb] = {D_arb}")
        print(f"  D_p(inf)   [20d]  = {mp.nstr(D_mp, 22)}  (|Arb - mp| <= {arb_mp_diff})")

    print("\n=== 3. Explicit 3D Coordinate Enumeration at R = 200 and R = 400 ===")
    p_num = [3.5, 4.0, 5.0, 6.0, 9.0, 12.0, 24.0, 60.0]
    na200, cs200 = direct_3d_wedge_sums(200.0, p_num)
    na400, cs400 = direct_3d_wedge_sums(400.0, p_num)
    print(f"{'p':>5s} | {'3D enum R=200':>16s} | {'3D enum R=400':>16s} | {'Exact D_p(inf)':>16s} | {'|R400 - inf|':>12s}")
    for pv in p_num:
        d200 = na200[pv] - cs200[pv]
        d400 = na400[pv] - cs400[pv]
        dinf = float(arb_results[pv][3])
        print(f"{pv:5.1f} | {d200:16.10f} | {d400:16.10f} | {dinf:16.10f} | {abs(d400 - dinf):12.3e}")

    print("\n=== 4. Exact Infinite-Lattice Yukawa D(k) Check (against C2 & [0,0.2] error bar) ===")
    for kv in ["0", "0.1", "0.2", "0.5", "1", "1.5", "2", "3", "5", "8", "12", "20", "40"]:
        _, _, dk = mp_yukawa_D(kv)
        ek = mp.exp(mp.mpf(kv)) * dk
        print(f"k = {kv:>4s}: D(k) = {mp.nstr(dk, 15):>18s} | exp(k)*D(k) = {mp.nstr(ek, 12):>15s}")
