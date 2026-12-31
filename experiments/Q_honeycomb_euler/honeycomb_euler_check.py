#!/usr/bin/env python3
"""Track Q: certified check of the charged honeycomb factorisation (prereg/Q_honeycomb_euler_quarantine.md).

    M(s) = sum' over A of |x|^(-2s) - sum over B of |x|^(-2s) = 3 (3^(1-s) - 1) zeta(s) L(s, chi_-3),

A = (1 - w) Z[w] (charge +1, contains the origin), B = 1 + A (charge -1), nearest-neighbour distance 1, w = exp(2 pi i/3).
Written with AI assistance (Claude, Anthropic). No tier is set by an AI.

Left side: Ewald's split on exact integer shells, in Arb ball arithmetic (python-flint), with rigorous tail bounds added to
the radius. Right side: Arb zeta and two independent evaluations of L(s, chi_-3). mpmath is used only for the cross-check
K7 (the independent verifier's Ewald method, re-typed; not a certificate). Exact integer checks of the shell identity.

    python3 honeycomb_euler_check.py [--json out/honeycomb_euler_check.json] [--nmax-exact 100000]

Exit code 0 only if every frozen prediction holds and every control behaves as frozen.
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from math import isqrt

import flint
from flint import acb, arb, ctx, dirichlet_char

PREC = 320                     # working precision in bits (prereg: >= 256)
N_DIRECT = 80                  # direct-space shells n <= N_DIRECT (tail < 1e-100)
M_RECIP = 190                  # reciprocal shells m <= M_RECIP (tail < 1e-100)
RADIUS_TARGET = 1e-60          # frozen bound on the radii (Q1, Q3)
CHARGED = (1, -1, 0)           # charges on the cosets a + b = 0, 1, 2 mod 3 (A, B, hexagon centres C)
UNCHARGED = (1, 1, 0)
FULL = (1, 1, 1)               # the whole triangular lattice Z[w]

# The independent verifier's printed values (32 digits; mpmath Ewald, not certified). Q2 compares with them.
VERIFIER_32 = {
    "2": "-2.5703819109682988058350235973991",
    "5/2": "-2.7302852733169301941827456253861",
    "3": "-2.8337251345910430696316013679326",
}


def set_precision(bits: int = PREC) -> None:
    ctx.prec = bits


# ---------------------------------------------------------------- exact integer part -----------------------------------
def norm(a: int, b: int) -> int:
    """|a + b w|^2 with w = exp(2 pi i/3)."""
    return a * a - a * b + b * b


def shell_counts(nmax: int) -> list[list[int]]:
    """cnt[n][k] = #{(a, b) in Z^2 : a^2 - ab + b^2 = n, a + b = k mod 3}, 0 <= n <= nmax.

    Box: 4N = (2a - b)^2 + 3 b^2 gives |b| <= sqrt(4N/3), and by the symmetry a <-> b of the form also |a| <= sqrt(4N/3),
    so every point with N <= nmax is enumerated."""
    lim = isqrt(4 * nmax // 3) + 1
    cnt = [[0, 0, 0] for _ in range(nmax + 1)]
    for a in range(-lim, lim + 1):
        for b in range(-lim, lim + 1):
            n = norm(a, b)
            if n <= nmax:
                cnt[n][(a + b) % 3] += 1
    return cnt


def chi_m3(n: int) -> int:
    return (0, 1, -1)[n % 3]


def divisor_R(nmax: int) -> list[int]:
    """R(n) = sum over d | n of chi_-3(d), so that zeta(s) L(s, chi_-3) = sum R(n) n^(-s)."""
    R = [0] * (nmax + 1)
    for d in range(1, nmax + 1):
        c = chi_m3(d)
        if c:
            for m in range(d, nmax + 1, d):
                R[m] += c
    return R


def r_bound(n: int) -> int:
    """Elementary bound r(n) <= 2 (2 floor(sqrt(4n/3)) + 1): at most two a for each admissible b."""
    return 2 * (2 * isqrt(4 * n // 3) + 1)


def exact_checks(nmax: int) -> dict:
    """(S) 2 c(n) = 3 r(n/3)[3|n] - r(n) and (S') c(n) = 9 R(n/3)[3|n] - 3 R(n) for 1 <= n <= nmax, plus mutants K6."""
    cnt = shell_counts(nmax)
    R = divisor_R(nmax)
    r = [sum(row) for row in cnt]
    bad_S, bad_Sp, bad_C, bad_r, bad_bound = [], [], [], [], []
    mut_wrong_factor, mut_uncharged = [], []
    for n in range(1, nmax + 1):
        c = cnt[n][0] - cnt[n][1]
        r3 = r[n // 3] if n % 3 == 0 else 0
        R3 = R[n // 3] if n % 3 == 0 else 0
        if 2 * c != 3 * r3 - r[n]:
            bad_S.append(n)
        if c != 9 * R3 - 3 * R[n]:
            bad_Sp.append(n)
        if cnt[n][0] - cnt[n][2] != c:                     # positive control: C in place of B (step 3)
            bad_C.append(n)
        if r[n] != 6 * R[n]:                               # classical r(n) = 6 R(n), checked on the range only
            bad_r.append(n)
        if not (r[n] <= r_bound(n) <= 7 * n):              # the bound used by the tail estimates
            bad_bound.append(n)
        if c != 3 * R3 - 3 * R[n]:                         # mutant: coefficients of 3 (3^(-s) - 1) zeta L
            mut_wrong_factor.append(n)
        if cnt[n][0] + cnt[n][1] != 9 * R3 - 3 * R[n]:     # mutant: uncharged count against the charged formula
            mut_uncharged.append(n)
    return {
        "nmax": nmax,
        "(S) mismatches": len(bad_S), "(S) first": bad_S[:5],
        "(S') mismatches": len(bad_Sp), "(S') first": bad_Sp[:5],
        "C instead of B: mismatches (must be 0)": len(bad_C),
        "r(n) = 6 R(n) mismatches on the range": len(bad_r),
        "r(n) <= 2(2 isqrt(4n/3)+1) <= 7n violations": len(bad_bound),
        "K6 mutant 3^(-s) form: mismatches, first (must be > 0 below 100)": [len(mut_wrong_factor), mut_wrong_factor[:3]],
        "K6 mutant uncharged count: mismatches, first (must be > 0 below 100)": [len(mut_uncharged), mut_uncharged[:3]],
        "first c(n), n = 1..12": [cnt[n][0] - cnt[n][1] for n in range(1, min(nmax, 12) + 1)],
    }


# ---------------------------------------------------------------- certified Ewald sum ---------------------------------
def ewald(s: arb, weights=CHARGED, n_direct: int = N_DIRECT, m_recip: int = M_RECIP, with_tail: bool = True) -> arb:
    """Ball containing sum' over x in Z[w] of q(x) |x|^(-2s), q = weights[(a + b) mod 3], for real s >= 1 (s != 1 unless
    the total charge W = sum of weights is 0; at s = 1 with W = 0 this is the analytic continuation).

    Ewald / Riemann split at t = 1 of |x|^(-2s) pi^(-s) Gamma(s) = int_0^oo t^(s-1) exp(-pi t |x|^2) dt, Poisson on each
    coset of A = {a + b = 0 mod 3} (covolume V = 3 sqrt3 / 2, shifts 0, 1, -1; dual: |k|^2 = 4 j / 9 with
    j = m1^2 + m1 m2 + m2^2, phase exp(+-2 pi i (2 m1 + m2)/3), and 3 | j iff 3 | 2 m1 + m2):
      pi^(-s) Gamma(s) Z = sum_n c_q(n) (pi n)^(-s) Gamma(s, pi n) - q0/s + W/(V (s-1))
                           + (1/V) sum_{j>=1} r(j) phi(j) x_j^(s-1) Gamma(1-s, x_j),        x_j = 4 pi j / 9,
    phi(j) = W if 3 | j, q0 - (q1 + q2)/2 otherwise.
    Tails (real s >= 1, pi (n_direct + 1) >= 2 (s - 1)), with |c_q(n)| <= qmax r(n) <= 7 qmax n:
      Gamma(s, x) <= x^(s-1) e^(-x) / (1 - (s-1)/x) <= 2 x^(s-1) e^(-x)  =>  direct tail <= (14 qmax/pi) e^(-pi(N+1)) / (1 - e^(-pi));
      Gamma(1-s, x) <= x^(-s) e^(-x)  =>  reciprocal tail <= (63 phimax/(4 pi)) e^(-4 pi (M+1)/9) / (1 - e^(-4 pi/9)).
    (Each tail term is at most the bound term for its index, and those bound terms form geometric series.)"""
    s = arb(s)
    assert s >= 1, "tail bounds are written for real s >= 1"
    q0, q1, q2 = weights
    W = q0 + q1 + q2
    qmax = max(abs(q0), abs(q1), abs(q2))
    phi_other = arb(q0) - arb(q1 + q2) / 2
    phimax = max(abs(W), abs(float(phi_other.mid())))
    pi = arb.pi()
    V = 3 * arb(3).sqrt() / 2
    nmax = max(n_direct, m_recip)
    cnt = shell_counts(nmax)
    direct = arb(0)
    for n in range(1, n_direct + 1):
        cq = q0 * cnt[n][0] + q1 * cnt[n][1] + q2 * cnt[n][2]
        if cq:
            x = pi * n
            g = x.gamma_upper(s)
            assert g.is_finite()
            direct += cq * x ** (-s) * g
    recip = arb(0)
    for j in range(1, m_recip + 1):
        rj = sum(cnt[j])
        ph = arb(W) if j % 3 == 0 else phi_other
        if rj and ph != 0:
            x = 4 * pi * j / 9
            g = x.gamma_upper(1 - s)
            assert g.is_finite()
            recip += rj * ph * x ** (s - 1) * g
    bracket = direct - arb(q0) / s + recip / V
    if W != 0:
        bracket += arb(W) / (V * (s - 1))
    if with_tail:
        assert pi * (n_direct + 1) >= 2 * (s - 1)
        t_dir = 14 * qmax / pi * (-pi * (n_direct + 1)).exp() / (1 - (-pi).exp())
        t_rec = 63 * phimax / (4 * pi) * (-4 * pi * (m_recip + 1) / 9).exp() / (1 - (-4 * pi / 9).exp())
        bracket += arb(0, t_dir.upper()) + arb(0, (t_rec / V).upper())
    return pi ** s / s.gamma() * bracket


# ---------------------------------------------------------------- right side ------------------------------------------
def L_chi3(s: arb) -> arb:
    """L(s, chi_-3) by Arb's Dirichlet L-function (Conrey character 3.2)."""
    v = acb.dirichlet_l(acb(arb(s)), dirichlet_char(3, 2))
    assert v.imag.contains(0)
    return v.real


def L_chi3_hurwitz(s: arb) -> arb:
    """L(s, chi_-3) = 3^(-s) (zeta(s, 1/3) - zeta(s, 2/3)), Hurwitz zeta in Arb."""
    s = arb(s)
    return arb(3) ** (-s) * (s.zeta(arb(1) / 3) - s.zeta(arb(2) / 3))


def product_side(s: arb, form: str = "charged") -> arb:
    s = arb(s)
    zl = s.zeta() * L_chi3(s)
    if form == "charged":          # (F)
        return 3 * (arb(3) ** (1 - s) - 1) * zl
    if form == "wrong 3^(-s)":     # K1 mutant
        return 3 * (arb(3) ** (-s) - 1) * zl
    if form == "uncharged":        # K2 positive half: sum'_A + sum_B
        return 3 * (1 + arb(3) ** (-s)) * zl
    if form == "full":             # K3: sum' over Z[w]
        return 6 * zl
    raise ValueError(form)


def value_at_one() -> arb:
    """M(1) = -3 log 3 L(1, chi_-3) = -pi log 3 / sqrt 3 (analytic continuation)."""
    return -arb.pi() * arb(3).log() / arb(3).sqrt()


# ---------------------------------------------------------------- mpmath cross-check (K7) -----------------------------
def mpmath_charged(s_str: str, dps: int = 50) -> str:
    """Cross-check only. The Ewald method of the independent verifier's numeric_checks.py (27 Dec 2026), re-typed:
    Cartesian basis vectors of A, explicit dual basis, cos phases, square of indices, cut-off pi |x|^2 <= 140."""
    import mpmath as mp
    mp.mp.dps = dps

    def ewald_mp(e1, e2, c, s, cut=140, R=40):
        det = e1[0] * e2[1] - e1[1] * e2[0]
        V = abs(det)
        f1 = (e2[1] / det, -e2[0] / det)
        f2 = (-e1[1] / det, e1[0] / det)
        direct = mp.mpf(0)
        recip = mp.mpf(0)
        origin_in = False
        for m in range(-R, R + 1):
            for n in range(-R, R + 1):
                x = (m * e1[0] + n * e2[0] + c[0], m * e1[1] + n * e2[1] + c[1])
                r2 = x[0] ** 2 + x[1] ** 2
                if r2 < mp.mpf(10) ** (-30):
                    origin_in = True
                elif mp.pi * r2 <= cut:
                    direct += mp.gammainc(s, mp.pi * r2) * mp.power(r2, -s)
                if m == 0 and n == 0:
                    continue
                k = (m * f1[0] + n * f2[0], m * f1[1] + n * f2[1])
                k2 = k[0] ** 2 + k[1] ** 2
                if mp.pi * k2 <= cut:
                    recip += mp.cos(2 * mp.pi * (k[0] * c[0] + k[1] * c[1])) * mp.power(mp.pi * k2, s - 1) * mp.gammainc(1 - s, mp.pi * k2)
        tot = direct + mp.power(mp.pi, s) * (1 / (V * (s - 1)) - (1 / s if origin_in else 0) + recip / V)
        return tot / mp.gamma(s)

    sq3 = mp.sqrt(3)
    eA1 = (mp.mpf(3) / 2, -sq3 / 2)
    eA2 = (mp.mpf(0), sq3)
    p, _, q = s_str.partition("/")
    s = mp.mpf(int(p)) / int(q or 1)
    Z = ewald_mp(eA1, eA2, (0, 0), s) - ewald_mp(eA1, eA2, (1, 0), s)
    return mp.nstr(Z, 48)


# ---------------------------------------------------------------- driver ----------------------------------------------
S_PRIMARY = ("2", "5/2", "3")
S_SECONDARY = ("3/2",)


def parse_s(t: str) -> arb:
    if "/" in t:
        p, q = t.split("/")
        return arb(int(p)) / int(q)
    return arb(int(t))


def ball(x: arb, digits: int = 60) -> dict:
    return {"mid": x.mid().str(digits, radius=False), "rad": float(x.rad())}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--json", default=None, help="write the results as JSON to this file")
    ap.add_argument("--nmax-exact", type=int, default=100000, help="range of the exact shell checks (Q4)")
    ap.add_argument("--skip-mpmath", action="store_true", help="skip the slow mpmath cross-check K7")
    args = ap.parse_args(argv)
    set_precision(PREC)
    fails: list[str] = []
    out: dict = {"python-flint": flint.__version__, "prec_bits": PREC, "N_direct": N_DIRECT, "M_recip": M_RECIP,
                 "radius_target": RADIUS_TARGET}

    def check(name: str, ok: bool, detail: str = "") -> None:
        print(f"{name}: {'PASS' if ok else 'FAIL'} {detail}".rstrip())
        out.setdefault("verdicts", {})[name] = "PASS" if ok else "FAIL"
        if not ok:
            fails.append(name)

    rows = {}
    for t in S_PRIMARY + S_SECONDARY:
        s = parse_s(t)
        lhs = ewald(s, CHARGED)
        rhs = product_side(s, "charged")
        diff = lhs - rhs
        wrong = product_side(s, "wrong 3^(-s)")
        unch = ewald(s, UNCHARGED)
        full = ewald(s, FULL)
        L1, L2 = L_chi3(s), L_chi3_hurwitz(s)
        small_tail = ewald(s, CHARGED, n_direct=8, m_recip=20, with_tail=True)
        small_notail = ewald(s, CHARGED, n_direct=8, m_recip=20, with_tail=False)
        rows[t] = {"LHS (Ewald, Arb)": ball(lhs), "RHS 3(3^(1-s)-1) zeta L": ball(rhs), "LHS - RHS": ball(diff, 5),
                   "K1 RHS with 3^(-s)": ball(wrong, 30), "K2 uncharged Ewald": ball(unch, 30),
                   "K2 3(1+3^(-s)) zeta L": ball(product_side(s, "uncharged"), 30), "K3 Ewald Z[w]": ball(full, 30),
                   "K3 6 zeta L": ball(product_side(s, "full"), 30), "K5 L dirichlet_l": ball(L1, 30),
                   "K5 L Hurwitz": ball(L2, 30), "K4 small cut-off with tail": ball(small_tail, 30),
                   "K4 small cut-off, tail removed": ball(small_notail, 30)}
        tag = f"s={t}"
        ok_q1 = lhs.overlaps(rhs) and diff.contains(0) and float(lhs.rad()) < RADIUS_TARGET and float(rhs.rad()) < RADIUS_TARGET
        check(f"Q1 {tag}", ok_q1, f"LHS {lhs.mid().str(25, radius=False)} rad {float(lhs.rad()):.2e}; RHS rad {float(rhs.rad()):.2e}; |LHS-RHS| <= {float(abs(diff).upper()):.2e}")
        check(f"K1 {tag} (wrong factor disjoint)", not lhs.overlaps(wrong), f"gap {float(abs(lhs - wrong).lower()):.4g}")
        check(f"K2 {tag} (uncharged disjoint from (F); equal to 3(1+3^-s) zeta L)",
              (not unch.overlaps(rhs)) and unch.overlaps(product_side(s, "uncharged")), f"gap {float(abs(unch - rhs).lower()):.4g}")
        check(f"K3 {tag} (Ewald Z[w] = 6 zeta L)", full.overlaps(product_side(s, "full")) and float(full.rad()) < RADIUS_TARGET)
        check(f"K4 {tag} (tail needed)", small_tail.contains(lhs) and not small_notail.overlaps(lhs),
              f"truncation error {float(abs(small_notail - lhs).lower()):.2e}, tail radius {float(small_tail.rad()):.2e}")
        check(f"K5 {tag} (two L evaluations)", L1.overlaps(L2))
        if t in VERIFIER_32:
            v = arb(VERIFIER_32[t])
            check(f"Q2 {tag} (verifier's 32 digits)", float(abs(lhs - v).upper()) < 1e-31, f"|diff| <= {float(abs(lhs - v).upper()):.2e}")
    out["rows"] = rows

    # Q3: s = 1, analytic continuation (W = 0, so no pole term)
    m1 = ewald(arb(1), CHARGED)
    v1 = value_at_one()
    out["s=1"] = {"Ewald": ball(m1), "-pi log 3 / sqrt 3": ball(v1), "-3 log 3 L(1,chi_-3) (Arb L)": ball(-3 * arb(3).log() * L_chi3(arb(1)), 40)}
    check("Q3 s=1 (analytic continuation)", m1.overlaps(v1) and float(m1.rad()) < RADIUS_TARGET, f"value {m1.mid().str(25, radius=False)} rad {float(m1.rad()):.2e}")

    # Q4 and K6: exact shells
    ex = exact_checks(args.nmax_exact)
    out["exact"] = ex
    check(f"Q4 (S) for n <= {args.nmax_exact}", ex["(S) mismatches"] == 0)
    check(f"Q4 (S') for n <= {args.nmax_exact}", ex["(S') mismatches"] == 0)
    check("Q4 positive control: C instead of B gives the same counts", ex["C instead of B: mismatches (must be 0)"] == 0)
    check("tail bound r(n) <= 7n on the range", ex["r(n) <= 2(2 isqrt(4n/3)+1) <= 7n violations"] == 0)
    k6a = ex["K6 mutant 3^(-s) form: mismatches, first (must be > 0 below 100)"]
    k6b = ex["K6 mutant uncharged count: mismatches, first (must be > 0 below 100)"]
    check("K6 mutant 3^(-s) form refused below 100", k6a[0] > 0 and k6a[1][0] < 100, f"first {k6a[1]}")
    check("K6 mutant uncharged count refused below 100", k6b[0] > 0 and k6b[1][0] < 100, f"first {k6b[1]}")

    # K7: mpmath cross-check (not a certificate)
    if not args.skip_mpmath:
        k7 = {}
        for t in S_PRIMARY:
            mpv = mpmath_charged(t)
            lhs = arb(rows[t]["LHS (Ewald, Arb)"]["mid"])
            d = float(abs(arb(mpv) - lhs).upper())
            k7[t] = {"mpmath (verifier's method)": mpv, "|mpmath - Arb mid|": d}
            check(f"K7 s={t} (mpmath cross-check, not a certificate)", d < 1e-45, f"|diff| {d:.2e}")
        out["K7"] = k7

    out["failures"] = fails
    print("ALL PASS" if not fails else f"FAILURES: {fails}")
    if args.json:
        with open(args.json, "w") as fh:
            json.dump(out, fh, indent=1)
            fh.write("\n")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
