#!/usr/bin/env python3
"""Independent verification script for Track C (Tasks C(b) and C(d)).
1. Computes r_3(1..N) independently via ordered triples 0 <= x <= y <= z with signed-permutation multiplicities,
   cross-checked on n <= 3000 against raw (-R..R)^3 enumeration.
2. Evaluates Z_N(s_k) at 6 points on |s - 1.8918| = 0.03 (M = 256 grid: k = 0, 40, 88, 128, 176, 217)
   using mpmath at 50 decimal digits, and compares full complex values and moduli against python-flint Arb balls.
3. Computes rigorous bounds on the dominance abscissae sigma_dom(sc) and sigma_dom(fcc) to audit RESULT.md C(d).
Usage (from <repo> root):
  python3 -I experiments/H_first_zero_height/verify_agy/verify_c_mpmath_and_dom.py
"""
import math
import sys
import mpmath as mp
from flint import arb, acb, ctx

ctx.prec = 128
mp.mp.dps = 50


def own_r3_ordered(limit: int) -> list[int]:
    """Compute r_3(0..limit) via 0 <= x <= y <= z symmetry multiplicities (independent of 2D+1D convolution)."""
    out = [0] * (limit + 1)
    rmax = math.isqrt(limit)
    for x in range(rmax + 1):
        x2 = x * x
        if 3 * x2 > limit:
            break
        sx = 1 if x == 0 else 2
        for y in range(x, rmax + 1):
            xy2 = x2 + y * y
            if xy2 + y * y > limit:
                break
            sxy = sx * (1 if y == 0 else 2)
            zmax = math.isqrt(limit - xy2)
            for z in range(y, zmax + 1):
                n = xy2 + z * z
                sxyz = sxy * (1 if z == 0 else 2)
                if x == y == z:
                    perm = 1
                elif x == y or y == z:
                    perm = 3
                else:
                    perm = 6
                out[n] += sxyz * perm
    return out


def verify_own_r3_small(r3: list[int], check_n: int = 3000) -> None:
    bf = [0] * (check_n + 1)
    rmax = math.isqrt(check_n)
    for x in range(-rmax, rmax + 1):
        for y in range(-rmax, rmax + 1):
            for z in range(-rmax, rmax + 1):
                s = x * x + y * y + z * z
                if s <= check_n:
                    bf[s] += 1
    for n in range(check_n + 1):
        if r3[n] != bf[n]:
            raise AssertionError(f"own_r3 mismatch at n={n}: {r3[n]} != {bf[n]}")


def sieve_primes_and_factors(limit: int) -> list[int]:
    spf = list(range(limit + 1))
    for i in range(2, math.isqrt(limit) + 1):
        if spf[i] == i:
            for j in range(i * i, limit + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf


def load_phases_exact_float(path: str, limit: int) -> dict[int, float]:
    tp: dict[int, float] = {}
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            p_str, t_str = line.split()
            p = int(p_str)
            if p <= limit:
                tp[p] = float(t_str)
    return tp


def eval_zn_mpmath(r3: list[int], spf: list[int], tp: dict[int, float], n_cut: int, s: mp.mpc) -> mp.mpc:
    """Independent mpmath evaluation of Z_N(s) = sum_{n<=N} r_3(n) chi(n) n^(-s) using exact float ratios."""
    chi_p: dict[int, mp.mpc] = {}
    two_pi_j = -2 * mp.pi * mp.j
    for p, t_float in tp.items():
        num, den = t_float.as_integer_ratio()
        t_exact = mp.mpf(num) / mp.mpf(den)
        chi_p[p] = mp.exp(two_pi_j * t_exact)

    chi_n = [mp.mpc(0)] * (n_cut + 1)
    chi_n[1] = mp.mpc(1)
    tot = mp.mpc(r3[1])
    for n in range(2, n_cut + 1):
        p = spf[n]
        if p == n:
            chi_n[n] = chi_p.get(n, mp.mpc(1))
        else:
            chi_n[n] = chi_n[n // p] * chi_n[p]
        c = r3[n]
        if c:
            tot += c * chi_n[n] * mp.power(mp.mpf(n), -s)
    return tot


def eval_zn_arb(r3: list[int], spf: list[int], tp: dict[int, float], n_cut: int, s: acb) -> acb:
    chi = {p: acb.exp_pi_i(acb(-2 * arb(t))) for p, t in tp.items()}
    u = [None, acb(1)] + [None] * (n_cut - 1)
    tot = acb(r3[1])
    for n in range(2, n_cut + 1):
        p = spf[n]
        if p == n:
            v = (-s * arb(n).log()).exp()
            c = chi.get(n)
            u[n] = v * c if c is not None else v
        else:
            u[n] = u[n // p] * u[p]
        if r3[n]:
            tot += r3[n] * u[n]
    return tot


def check_dominance(r3_400k: list[int]) -> None:
    print("\n=== Dominance Abscissa Audit (Task C(d)) ===")
    # sc: sum_{n>=2} r_3(n) n^(-sigma) = 6, using N = 400000 with rigorous upper and lower tail bounds
    n_sc = 400000
    d = arb(3).sqrt() / 2
    u0 = arb(n_sc).sqrt() - 2 * d
    v0 = arb(n_sc).sqrt() + 2 * d

    def sc_bounds(sig_str: str) -> tuple[arb, arb]:
        s = arb(sig_str)
        partial = arb(0)
        for n in range(2, n_sc + 1):
            if r3_400k[n]:
                partial += r3_400k[n] * (-s * arb(n).log()).exp()
        t_up = 4 * arb.pi() * (1 + d / u0) ** 2 * u0 ** (3 - 2 * s) / (2 * s - 3)
        t_lo = 4 * arb.pi() * (1 - d / v0) ** 2 * v0 ** (3 - 2 * s) / (2 * s - 3)
        return partial + t_lo, partial + t_up

    for sig_str in ("2.2895", "2.28950", "2.28952", "2.28953", "2.28955", "2.2896"):
        lo, up = sc_bounds(sig_str)
        print(
            f"sc  sigma={sig_str} (2*sigma={2*float(sig_str):.5f}): "
            f"sum_{{n>=2}} r_3(n) n^-sigma in [{float(lo.lower()):.8f}, {float(up.upper()):.8f}] vs r_3(1)=6"
        )

    # fcc: sum_{n>=2} r_3(2n) n^(-sigma) = 12, using N = 200000 (2N = 400000)
    n_fcc = 200000
    u0_f = arb(2 * n_fcc).sqrt() - 2
    v0_f = arb(2 * n_fcc).sqrt() + 2

    def fcc_bounds(sig_str: str) -> tuple[arb, arb]:
        s = arb(sig_str)
        partial = arb(0)
        for n in range(2, n_fcc + 1):
            c = r3_400k[2 * n]
            if c:
                partial += c * (-s * arb(n).log()).exp()
        t_up = arb(2) ** s * 2 * arb.pi() * (1 + 1 / u0_f) ** 2 * u0_f ** (3 - 2 * s) / (2 * s - 3)
        t_lo = arb(2) ** s * 2 * arb.pi() * (1 - 1 / v0_f) ** 2 * v0_f ** (3 - 2 * s) / (2 * s - 3)
        return partial + t_lo, partial + t_up

    for sig_str in ("2.0425", "2.04255", "2.0426", "2.04265", "2.0427"):
        lo, up = fcc_bounds(sig_str)
        print(
            f"fcc sigma={sig_str} (2*sigma={2*float(sig_str):.5f}): "
            f"sum_{{n>=2}} r_3(2n) n^-sigma in [{float(lo.lower()):.8f}, {float(up.upper()):.8f}] vs r_3(2)=12"
        )


def main() -> None:
    phases_path = "experiments/C_cubic_frontier/out/sc_1e5_best_phases.txt"
    n_cut = 100000
    print("Computing independent r_3(0..400000) via ordered-triple symmetry...")
    r3_400k = own_r3_ordered(400000)
    verify_own_r3_small(r3_400k, 3000)
    print(f"Independent r_3 verified against brute-force (-R..R)^3 for n <= 3000; sum_{{1..100000}} r_3 = {sum(r3_400k[1:n_cut+1])}")

    spf = sieve_primes_and_factors(n_cut)
    tp = load_phases_exact_float(phases_path, n_cut)
    print(f"Loaded {len(tp)} prime phases <= {n_cut} from <repo>/{phases_path}")

    sig0_mp = mp.mpf("1.8918")
    r_mp = mp.mpf("0.03")
    sig0_arb = arb("1.8918")
    r_arb = arb("0.03")
    m_pts = 256
    sample_ks = [0, 40, 88, 128, 176, 217]

    print("\n=== 6-Point Independent mpmath (50 dps) vs Arb (128-bit) Comparison ===")
    max_diff = mp.mpf(0)
    all_contained = True
    for k in sample_ks:
        theta_mp = 2 * mp.pi * mp.mpf(k) / mp.mpf(m_pts)
        s_mp = mp.mpc(sig0_mp, 0) + r_mp * mp.exp(mp.j * theta_mp)
        z_mp = eval_zn_mpmath(r3_400k, spf, tp, n_cut, s_mp)
        abs_mp = abs(z_mp)

        s_arb = acb(sig0_arb, arb(0)) + r_arb * acb.exp_pi_i(acb(arb(2 * k) / m_pts))
        z_arb = eval_zn_arb(r3_400k, spf, tp, n_cut, s_arb)
        abs_arb = abs(z_arb)

        # Check ball containment and midpoint difference using python-flint ball arithmetic directly
        mp_re_str = mp.nstr(z_mp.real, 48)
        mp_im_str = mp.nstr(z_mp.imag, 48)
        mp_re_arb = arb(mp_re_str)
        mp_im_arb = arb(mp_im_str)
        diff_val = float(abs(acb(z_arb.real.mid(), z_arb.imag.mid()) - acb(mp_re_arb, mp_im_arb)).upper())
        if mp.mpf(diff_val) > max_diff:
            max_diff = mp.mpf(diff_val)
        rad_bound = float(z_arb.real.rad()) + float(z_arb.imag.rad())
        re_in = mp_re_arb.overlaps(z_arb.real) and bool(abs(mp_re_arb - z_arb.real.mid()) <= z_arb.real.rad())
        im_in = mp_im_arb.overlaps(z_arb.imag) and bool(abs(mp_im_arb - z_arb.imag.mid()) <= z_arb.imag.rad())
        all_contained = all_contained and bool(re_in) and bool(im_in)
        print(
            f"k={k:3d}: mpmath Z_N = ({mp.nstr(z_mp.real, 16)}, {mp.nstr(z_mp.imag, 16)}), "
            f"|Z_N|_mp = {mp.nstr(abs_mp, 16)}, |Z_N|_arb = {float(abs_arb.mid()):.15e} +- {float(abs_arb.rad()):.2e}, "
            f"|diff| <= {diff_val:.3e} (rad ~ {rad_bound:.3e}), in_ball={bool(re_in and im_in)}"
        )

    print(f"Summary: all 6 points strictly inside Arb 128-bit balls = {all_contained}; max |mpmath - arb.mid| = {mp.nstr(max_diff, 4)}")
    if not all_contained:
        sys.exit(1)

    check_dominance(r3_400k)


if __name__ == "__main__":
    main()
