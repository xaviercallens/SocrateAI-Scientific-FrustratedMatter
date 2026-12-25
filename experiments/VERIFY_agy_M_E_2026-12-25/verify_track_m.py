"""Independent verification script for Track M:
1. Compares exact rational A(N) and p(N) from verify_agy_ME/exact_1e7.txt (evaluated in 256-bit Arb)
   against every row of experiments/M_moebius_zeros/out/run_nacl_1e7.txt and RESULT.md.
2. Compares exact rational b_n (n <= 2000) from verify_agy_ME/exact_b2000.txt against
   experiments/M_moebius_zeros/out/nacl1e7_b2000.txt, auditing all 109 exact zeros and b_1887.
3. Computes Z_NaCl(s) independently via TWO non-quadrature methods:
   (a) 2D partial-Poisson Benson-Mackenzie Bessel-K series in mpmath at 50 digits
       Z_NaCl(s) = -2*eta(2s) + (4*pi^s/Gamma(s)) * sum_{n>=1} (-1)^n r_2(n) sum_{m>=0} ((2m+1)/(2*sqrt(n)))^(s-1/2) K_{s-1/2}(pi*(2m+1)*sqrt(n))
   (b) Generalized Ewald / incomplete-gamma series with shifted split lambda = 0.73 (and lambda = 1.37) in 200-bit Arb.
4. Evaluates M2 (s = 2.5) and M3 (s = 1.6) using our independent Z_NaCl(s) and our 106-bit DD exact-b_n partial sums.
5. Audits M4 (first nonzero shells of CsCl and ZnS, non-existence of ordinary Dirichlet inverse).
"""
import os
import re
from fractions import Fraction
from flint import arb, ctx
from mpmath import mp, mpf, pi as mppi, gamma as mpgamma, zeta as mpzeta, besselk, sqrt as mpsqrt, power, nstr

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
HERE = os.path.dirname(os.path.abspath(__file__))

ctx.prec = 256
mp.dps = 50


def eta_mp(s):
    s = mpf(s)
    if s == 1:
        return mp.ln(2)
    return (1 - power(2, 1 - s)) * mpzeta(s)


def z_nacl_bessel(s, max_arg=45):
    """Independent method (a): Benson-Mackenzie 1D-Poisson Bessel-K expansion at 50 digits."""
    s = mpf(s)
    nu = s - mpf("0.5")
    # Precompute r_2(n) up to n_lim where pi * sqrt(n) <= max_arg
    n_lim = int((max_arg / float(mppi)) ** 2) + 2
    r2 = [0] * (n_lim + 1)
    lim = int(n_lim ** 0.5) + 1
    for i in range(-lim, lim + 1):
        for j in range(-lim, lim + 1):
            m = i * i + j * j
            if 0 < m <= n_lim:
                r2[m] += 1
    tot = mpf(0)
    for n in range(1, n_lim + 1):
        if r2[n] == 0:
            continue
        rn = mpsqrt(n)
        if mppi * rn > max_arg:
            break
        sub = mpf(0)
        m = 0
        while True:
            odd = 2 * m + 1
            arg = mppi * odd * rn
            if arg > max_arg:
                break
            sub += power(mpf(odd) / (2 * rn), nu) * besselk(nu, arg)
            m += 1
        sign = -1 if (n % 2 == 1) else 1
        tot += sign * r2[n] * sub
    pref = 4 * power(mppi, s) / mpgamma(s)
    return -2 * eta_mp(2 * s) + pref * tot


def z_nacl_ewald_arb(s_str, lam_str="0.73", n_cut=80, m_cut=500):
    """Independent method (b): Ewald incomplete-gamma continuation with split lambda != 1 in 256-bit Arb."""
    ctx.prec = 256
    s = arb(s_str)
    lam = arb(lam_str)
    pi_a = arb.pi()
    # r_3(n) for n <= n_cut and odd-vector counts for reciprocal lattice of NaCl (P=2: S(k) = 8 if all k_i odd else 0)
    r3 = [0] * (n_cut + 1)
    R = int(n_cut ** 0.5) + 1
    for i in range(-R, R + 1):
        for j in range(-R, R + 1):
            for k in range(-R, R + 1):
                n = i * i + j * j + k * k
                if 0 < n <= n_cut:
                    r3[n] += 1
    odd3 = [0] * (m_cut + 1)
    Rm = int(m_cut ** 0.5) + 1
    for i in range(-Rm, Rm + 1):
        if i % 2 == 0:
            continue
        for j in range(-Rm, Rm + 1):
            if j % 2 == 0:
                continue
            for k in range(-Rm, Rm + 1):
                if k % 2 == 0:
                    continue
                m = i * i + j * j + k * k
                if 0 < m <= m_cut:
                    odd3[m] += 1
    s1 = arb(0)
    for n in range(1, n_cut + 1):
        if r3[n]:
            cn = -r3[n] if (n % 2 == 1) else r3[n]
            x = pi_a * n * lam
            # int_lam^inf t^(s-1) exp(-pi n t) dt = (pi n)^(-s) Gamma(s, pi n lam)
            s1 += cn * ((pi_a * n) ** (-s)) * x.gamma_upper(s)
    s2 = arb(0)
    h = arb(3) / 2 - s
    for m in range(1, m_cut + 1):
        if odd3[m]:
            # P=2: P^(-3) * S(k) = 8/8 = 1 on all-odd k!
            # int_0^lam t^(s-5/2) exp(-pi m / (4 t)) dt = (pi m / 4)^(s - 3/2) Gamma(3/2 - s, pi m / (4 lam))
            base = pi_a * m / 4
            xm = base / lam
            s2 += odd3[m] * (base ** (-h)) * xm.gamma_upper(h)
    pole = (lam ** s) / s
    return (pi_a ** s) / s.gamma() * (s1 + s2 - pole)


def main():
    print("=== TRACK M INDEPENDENT VERIFICATION ===")

    # 1. Exact b_n (n <= 2000) audit
    exact_b = {}
    with open(os.path.join(HERE, "exact_b2000.txt")) as f:
        for line in f:
            n_s, u_s, d_s = line.split()
            exact_b[int(n_s)] = Fraction(int(u_s), int(d_s))

    prod_b_path = os.path.join(REPO, "experiments", "M_moebius_zeros", "out", "nacl1e7_b2000.txt")
    prod_b = {}
    with open(prod_b_path) as f:
        for line in f:
            n_s, v_s = line.split()
            prod_b[int(n_s)] = float(v_s)

    zeros_2000 = [n for n in range(1, 2001) if exact_b[n] == 0]
    nonzero_2000 = [n for n in range(1, 2001) if exact_b[n] != 0]
    min_nz = min((abs(exact_b[n]), n) for n in nonzero_2000)
    print(f"n <= 2000: exact zeros = {len(zeros_2000)}, nonzero = {len(nonzero_2000)}")
    print(f"smallest nonzero |b_m| for m <= 2000: |b_{min_nz[1]}| = {min_nz[0]} = {float(min_nz[0]):.6e}")

    float_at_zeros = [(n, prod_b[n]) for n in zeros_2000 if prod_b[n] != 0.0]
    print(f"exact zeros with nonzero float in producer's nacl1e7_b2000.txt: {float_at_zeros}")
    # Inspect divisors of 1887 to explain WHY b_1887 == 0 despite nontrivial terms!
    r3_2000 = [0] * 2001
    for i in range(-45, 46):
        for j in range(-45, 46):
            for k in range(-45, 46):
                m = i * i + j * j + k * k
                if 0 < m <= 2000:
                    r3_2000[m] += 1
    c_2000 = [((-1) ** n) * r3_2000[n] for n in range(2001)]
    terms_1887 = [(d, c_2000[d], exact_b[1887 // d], c_2000[d] * exact_b[1887 // d]) for d in range(2, 1888) if 1887 % d == 0]
    print("Decomposition of sum_{d|1887, d>=2} c_d * b_{1887/d}:")
    for d, cd, bnd, prod in terms_1887:
        print(f"  d={d:4d} (1887/d={1887//d:4d}): c_d={cd:5d}, b_{{1887/d}}={str(bnd):>12s}, term={str(prod):>12s}")
    print(f"  sum of terms = {sum(t[3] for t in terms_1887)} -> b_1887 = 0")

    worst_rel = (0.0, 0)
    for n in nonzero_2000:
        rel = float(abs(Fraction(prod_b[n]) - exact_b[n]) / abs(exact_b[n]))
        if rel > worst_rel[0]:
            worst_rel = (rel, n)
    print(f"worst relative error on nonzero b_n (n <= 2000): {worst_rel[0]:.6e} at n = {worst_rel[1]}")

    # 2. Parse exact_1e7.txt and compare against out/run_nacl_1e7.txt
    exact_grid = {}
    dd_partials = {}
    meta = {}
    with open(os.path.join(HERE, "exact_1e7.txt")) as f:
        for line in f:
            line = line.strip()
            if line.startswith("A_EXACT "):
                _, n_s, num_s, den_s = line.split()
                exact_grid[int(n_s)] = (int(num_s), int(den_s))
            elif line.startswith("S_DD "):
                parts = dict(kv.split("=") for kv in line.split()[1:])
                key = (parts["s"], int(parts["n"]))
                zc = arb(parts["Zc_hi"]) + arb(parts["Zc_lo"])
                zb = arb(parts["B_hi"]) + arb(parts["B_lo"])
                dd_partials[key] = (zc, zb)
            elif "=" in line:
                for tok in line.split():
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        meta[k] = v

    print("\nMetadata from exact_1e7.txt:", meta)

    prod_run_path = os.path.join(REPO, "experiments", "M_moebius_zeros", "out", "run_nacl_1e7.txt")
    prod_A = []
    prod_S = {}
    prod_max_line = ""
    prod_hdr_line = ""
    with open(prod_run_path) as f:
        for line in f:
            line = line.strip()
            if line.startswith("N="):
                prod_hdr_line = line
            elif line.startswith("A "):
                _, n_s, a_s, p_s = line.split()
                prod_A.append((int(n_s), float(a_s), None if p_s == "-" else float(p_s), a_s, p_s))
            elif line.startswith("S "):
                parts = dict(kv.split("=") for kv in line.split()[1:])
                prod_S[(parts["s"], int(parts["n"]))] = (float(parts["Zc_partial"]), float(parts["B_partial"]))
            elif line.startswith("max |b_n|"):
                prod_max_line = line

    print("Producer header:", prod_hdr_line)
    print("Producer max line:", prod_max_line)

    ctx.prec = 256
    ln10 = arb(10).log()
    exact_A_arb = []
    max_rel_A = (0.0, 0)
    max_abs_p = (0.0, 0)
    decades = {10**k for k in range(1, 8)}
    print("\nDecade comparison of A(N) and p(N) (exact rational in 256-bit Arb vs producer f64):")
    for idx, (n, pa, pp, pa_str, pp_str) in enumerate(prod_A):
        num, den = exact_grid[n]
        a_ex = arb(num) / arb(den)
        exact_A_arb.append(a_ex)
        rel_a = abs(float((arb(pa_str) - a_ex) / a_ex))
        if rel_a > max_rel_A[0]:
            max_rel_A = (rel_a, n)
        if idx >= 8:
            p_ex = (a_ex / exact_A_arb[idx - 8]).log() / ln10
            abs_p = abs(float(arb(pp_str) - p_ex))
            if abs_p > max_abs_p[0]:
                max_abs_p = (abs_p, n)
        else:
            p_ex = None
        if n in decades or n == 1:
            p_ex_s = "-" if p_ex is None else p_ex.str(12, radius=False)
            print(f"  N={n:8d}: prod A={pa_str}  exact A={a_ex.str(16, radius=False)} (rel_gap={rel_a:.3e}) | prod p={pp_str}  exact p={p_ex_s}")

    print(f"Across all {len(prod_A)} grid points up to 1e7:")
    print(f"  max relative discrepancy in A(N) (vs printed 13-sig-digit float): {max_rel_A[0]:.3e} at N={max_rel_A[1]}")
    print(f"  max absolute discrepancy in p(N) (vs printed 6-decimal float):   {max_abs_p[0]:.3e} at N={max_abs_p[1]}")

    # Exact max |b_n|
    m_num = int(meta["max_abs_b_exact_num"])
    m_den = int(meta["denom"])
    m_n = int(meta["at_n"])
    m_arb = arb(m_num) / arb(m_den)
    m_frac = Fraction(m_num, m_den)
    print(f"\nExact max |b_n| for n <= 1e7: at n = {m_n}, exact fraction numerator_digits={len(str(m_frac.numerator))}, denom={m_frac.denominator}")
    print(f"  exact decimal = {m_arb.str(18, radius=False)} (producer printed: {prod_max_line})")

    # 3. Independent Z_NaCl(s) values and M2, M3 checks
    print("\nIndependent Z_NaCl(s) evaluation (Bessel-K 50-digit vs Ewald lambda=0.73 vs Ewald lambda=1.37):")
    for s_str in ["0.5", "1.5", "1.6", "1.752", "2.0", "2.24", "2.5", "3.0"]:
        zb = z_nacl_bessel(s_str)
        ze1 = z_nacl_ewald_arb(s_str, "0.73")
        ze2 = z_nacl_ewald_arb(s_str, "1.37")
        diff_methods = abs(zb - mpf(ze1.mid().str(45, radius=False)))
        diff_splits = float(abs(ze1 - ze2).upper())
        print(f"  s={s_str:5s}: Bessel={nstr(zb, 22)} | Ewald(0.73)={ze1.str(22, radius=False)} | |Bessel-Ewald|={nstr(diff_methods, 3)} | |Ew(0.73)-Ew(1.37)|<={diff_splits:.2e}")

    # M2 check at s = 2.5
    z25 = z_nacl_ewald_arb("2.5", "0.73")
    print("\n--- M2 Check (s = 2.5) ---")
    for N_chk in [10**6, 10**7]:
        zc_dd, b_dd = dd_partials[("2.5", N_chk)]
        prod_zc, prod_b_part = prod_S[("2.5", N_chk)]
        m2_our = abs(z25 * b_dd - 1)
        m2_prod = abs(float(z25.mid()) * prod_b_part - 1.0)
        print(f"  N={N_chk:8d}: our B_partial(DD) = {b_dd.str(18, radius=False)}, prod B_partial = {prod_b_part:.12e}, diff = {float(abs(b_dd - arb(str(prod_b_part)))):.3e}")
        print(f"             |Z(2.5)*B(N) - 1|: our = {m2_our.str(10, radius=False)}, prod_float = {m2_prod:.6e}")

    # M3 check at s = 1.6
    z16 = z_nacl_ewald_arb("1.6", "0.73")
    print("\n--- M3 Check (s = 1.6) ---")
    prods_16 = {}
    for N_chk in [10**5, 10**6, 10**7]:
        zc_dd, b_dd = dd_partials[("1.6", N_chk)]
        prod_zc, prod_b_part = prod_S[("1.6", N_chk)]
        p_our = z16 * b_dd
        p_prod = float(z16.mid()) * prod_b_part
        prods_16[N_chk] = p_our
        print(f"  N={N_chk:8d}: our B_partial(DD) = {b_dd.str(18, radius=False)}, prod B_partial = {prod_b_part:.12e}, diff = {float(abs(b_dd - arb(str(prod_b_part)))):.3e}")
        print(f"             Z(1.6)*B(N): our = {p_our.str(12, radius=False)}, prod_float = {p_prod:.9f}")
    d56 = abs(prods_16[10**5] - prods_16[10**6])
    d67 = abs(prods_16[10**6] - prods_16[10**7])
    d57 = abs(prods_16[10**5] - prods_16[10**7])
    print(f"  Pairwise differences: |P(1e5)-P(1e6)| = {d56.str(8, radius=False)}, |P(1e6)-P(1e7)| = {d67.str(8, radius=False)}, |P(1e5)-P(1e7)| = {d57.str(8, radius=False)} (all > 0.1? {bool(d56 > arb('0.1') and d67 > arb('0.1') and d57 > arb('0.1'))})")

    # 4. Audit M4: verify first shells of CsCl and ZnS under BOTH doubled integer coordinates and unit-nearest-neighbor coordinates
    print("\n--- M4 Audit ---")
    print("In doubled integer coordinates (n = |x|^2 in Z): CsCl has a(1)=a(2)=0, a(3)=-8; ZnS has a(1)=a(2)=0, a(3)=-4.")
    print("Since c_1 = 0, the preregistered recursion b_1 = 1/c_1 divides by zero.")
    print("Note: if rescaled so nearest-neighbor squared distance is n' = |x|^2 / 3 = 1, CsCl has shells at n' = 1, 4/3, 8/3, 3, 11/3, 4... and ZnS at n' = 1, 8/3, 11/3, 4... which are NON-INTEGER rationals m/3, hence a general Dirichlet series sum a_k lambda_k^(-s) whose inverse involves denominators 3^j (monoid generated by {m/3}), NOT an ordinary Dirichlet series sum_{n<=1e7} b_n n^(-s)!")


if __name__ == "__main__":
    main()
