#!/usr/bin/env python3
"""Independent verification and mutant suite for Track W1 (D(x) = E_NaCl(x) - E_CsCl(x) > 0).
Runs with isolated python3 -I (python-flint + mpmath).
Does not modify any producer file."""
import itertools
import math
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path

from flint import arb, ctx
import mpmath as mp

ctx.prec = 200
mp.mp.dps = 55

REPO_ROOT = Path(__file__).resolve().parents[3]
W1_DIR = REPO_ROOT / "experiments" / "W_valency_followup"
sys.path.insert(0, str(W1_DIR))

print("=== 1. Truncation & Enumeration Audit (1c, 1d) ===")
PI = arb.pi()
S3 = arb(3).sqrt()
A = 2 / S3
RR, KK, RS = 10, 40, 40


def counts(gen):
    d = {}
    for key in gen:
        d[key] = d.get(key, 0) + 1
    return sorted(d.items())


def cube(n):
    return itertools.product(range(-n, n + 1), repeat=3)


# Exact integer shell counts for NaCl (r <= 10 and r <= 40)
na_exact_10 = counts(
    i * i + j * j + k * k
    for i, j, k in cube(12)
    if 0 < i * i + j * j + k * k <= 10 * 10
)
na_exact_40 = counts(
    i * i + j * j + k * k
    for i, j, k in cube(42)
    if 0 < i * i + j * j + k * k <= 40 * 40
)
NA_REAL = [
    (arb(n).sqrt(), m, 1 if n % 2 == 0 else -1)
    for n, m in counts(i * i + j * j + k * k for i, j, k in cube(RS))
    if 0 < n <= RS * RS
]
na_arb_le_10 = [(n, m) for (n, m), (r, _, _) in zip(na_exact_40, NA_REAL) if r <= RR]
print(f"NaCl shells exact (r <= 10): {len(na_exact_10)}, included by `r <= RR`: {sum(1 for r, m, s in NA_REAL if r <= RR)}")
print(f"NaCl shells exact (r <= 40): {len(na_exact_40)}, in NA_REAL: {len(NA_REAL)}")

# Exact integer shell counts for CsCl (r <= 10 => n <= 300; r <= 40 => n <= 4800)
cs_exact_10 = counts(
    (i * i + j * j + k * k, i % 2)
    for i, j, k in cube(20)
    if (i - j) % 2 == 0 and (i - k) % 2 == 0 and (i or j or k) and i * i + j * j + k * k <= 300
)
cs_exact_40 = counts(
    (i * i + j * j + k * k, i % 2)
    for i, j, k in cube(75)
    if (i - j) % 2 == 0 and (i - k) % 2 == 0 and (i or j or k) and i * i + j * j + k * k <= 4800
)


def cs_gen(R):
    W = int(R * math.sqrt(3)) + 2
    for i, j, k in cube(W):
        if (i - j) % 2 == 0 and (i - k) % 2 == 0 and (i or j or k) and i * i + j * j + k * k <= 3 * R * R:
            yield (i * i + j * j + k * k, i % 2)


CS_REAL = [(arb(n).sqrt() / S3, m, 1 if par == 0 else -1) for (n, par), m in counts(cs_gen(RS))]
cs_included_10 = sum(1 for r, m, s in CS_REAL if r <= RR)
print(f"CsCl shells exact (r <= 10): {len(cs_exact_10)}, included by `r <= RR`: {cs_included_10}")
print(f"CsCl shells exact (r <= 40): {len(cs_exact_40)}, in CS_REAL: {len(CS_REAL)}")

# Inspect n = 300 in CS_REAL (|p| = sqrt(300)/sqrt(3) = 10 exactly)
r_300 = arb(300).sqrt() / S3
m_300 = dict(cs_exact_10).get((300, 0), 0)
print(f"CsCl n=300 (exact r=10): multiplicity={m_300}, r_arb={r_300!r}, (r_arb <= 10)={r_300 <= 10}")
F_10_0 = (arb(10).erfc()) / (2 * arb(10)) * 2  # F(10, 0) at eta=1 is erfc(10)/10
print(f"Magnitude of omitted/boundary CsCl r=10 shell at x=0, eta=1: 56 * F(10,0) / 2 = {float((m_300 * F_10_0 / 2).mid()):.4e}")

# Check reciprocal cutoffs against larger cube(20) with exact arb ball check
na_rec_prod = counts(
    (2 * i + 1) ** 2 + (2 * j + 1) ** 2 + (2 * k + 1) ** 2
    for i, j, k in cube(8)
    if math.pi * math.sqrt((2 * i + 1) ** 2 + (2 * j + 1) ** 2 + (2 * k + 1) ** 2) <= KK
)
na_rec_wide = counts(
    (2 * i + 1) ** 2 + (2 * j + 1) ** 2 + (2 * k + 1) ** 2
    for i, j, k in cube(20)
    if not (PI * arb((2 * i + 1) ** 2 + (2 * j + 1) ** 2 + (2 * k + 1) ** 2).sqrt() > KK)
)
cs_rec_prod = counts(
    i * i + j * j + k * k
    for i, j, k in cube(8)
    if (i + j + k) % 2 and math.pi * math.sqrt(3 * (i * i + j * j + k * k)) <= KK
)
cs_rec_wide = counts(
    i * i + j * j + k * k
    for i, j, k in cube(20)
    if (i + j + k) % 2 and not (PI * S3 * arb(i * i + j * j + k * k).sqrt() > KK)
)
print(f"NaCl dual shells (k <= 40): cube(8) float={len(na_rec_prod)} vs cube(20) arb={len(na_rec_wide)} (equal={na_rec_prod == na_rec_wide})")
print(f"CsCl dual shells (k <= 40): cube(8) float={len(cs_rec_prod)} vs cube(20) arb={len(cs_rec_wide)} (equal={cs_rec_prod == cs_rec_wide})")

print("\n=== 2. Independent 7-Point Recomputation of D(x) in mpmath (55 dps, eta=1.15, wider cutoffs) ===")


def mp_ewald_D(x_str, eta_str="1.15", r_cut=14, k_cut=55):
    x = mp.mpf(x_str)
    eta = mp.mpf(eta_str)
    s3 = mp.sqrt(3)
    a = 2 / s3

    def F(r):
        return (
            mp.exp(-x * r) * mp.erfc(eta * r - x / (2 * eta))
            + mp.exp(x * r) * mp.erfc(eta * r + x / (2 * eta))
        ) / (2 * r)

    def G(k):
        return 4 * mp.pi * mp.exp(-(k * k + x * x) / (4 * eta * eta)) / (k * k + x * x)

    # NaCl real: Z^3 \ {0}, r <= r_cut
    na_sum = mp.mpf(0)
    for n, m in counts(i * i + j * j + k * k for i, j, k in cube(r_cut) if 0 < i * i + j * j + k * k <= r_cut * r_cut):
        sgn = 1 if n % 2 == 0 else -1
        na_sum += sgn * m * F(mp.sqrt(n))
    # NaCl rec: k = pi * sqrt(n), odd triples
    w_na_k = int(k_cut / math.pi) + 2
    for n, m in counts(
        (2 * i + 1) ** 2 + (2 * j + 1) ** 2 + (2 * k + 1) ** 2
        for i, j, k in cube(w_na_k)
    ):
        k_val = mp.pi * mp.sqrt(n)
        if k_val <= k_cut:
            na_sum += m * G(k_val)

    # CsCl real: (i,j,k) same parity, r = sqrt(n)/sqrt(3) <= r_cut <=> n <= 3 * r_cut^2
    cs_sum = mp.mpf(0)
    w_cs_r = int(r_cut * math.sqrt(3)) + 2
    for (n, par), m in counts(
        (i * i + j * j + k * k, i % 2)
        for i, j, k in cube(w_cs_r)
        if (i - j) % 2 == 0 and (i - k) % 2 == 0 and (i or j or k) and i * i + j * j + k * k <= 3 * r_cut * r_cut
    ):
        sgn = 1 if par == 0 else -1
        cs_sum += sgn * m * F(mp.sqrt(n) / s3)
    # CsCl rec: k = pi * sqrt(3 * n), i+j+k odd, prefactor 2/a^3
    w_cs_k = int(k_cut / (math.pi * math.sqrt(3))) + 2
    pref = 2 / (a ** 3)
    for n, m in counts(
        i * i + j * j + k * k
        for i, j, k in cube(w_cs_k)
        if (i + j + k) % 2 == 1
    ):
        k_val = mp.pi * s3 * mp.sqrt(n)
        if k_val <= k_cut:
            cs_sum += pref * m * G(k_val)

    # Self terms cancel identically for same eta; divide by 2 for energy per particle
    return (na_sum - cs_sum) / 2


def mp_direct_D(x_str, r_cut=42):
    x = mp.mpf(x_str)
    s3 = mp.sqrt(3)
    na = mp.mpf(0)
    for n, m in counts(i * i + j * j + k * k for i, j, k in cube(r_cut) if 0 < i * i + j * j + k * k <= r_cut * r_cut):
        r = mp.sqrt(n)
        sgn = 1 if n % 2 == 0 else -1
        na += sgn * m * mp.exp(-x * r) / r
    cs = mp.mpf(0)
    w = int(r_cut * math.sqrt(3)) + 2
    for (n, par), m in counts(
        (i * i + j * j + k * k, i % 2)
        for i, j, k in cube(w)
        if (i - j) % 2 == 0 and (i - k) % 2 == 0 and (i or j or k) and i * i + j * j + k * k <= 3 * r_cut * r_cut
    ):
        r = mp.sqrt(n) / s3
        sgn = 1 if par == 0 else -1
        cs += sgn * m * mp.exp(-x * r) / r
    return (na - cs) / 2


# Producer's D_point formula reproduced cleanly in arb for comparison without running full 4-min script on import
NA_REC = [
    (PI * arb(n).sqrt(), m)
    for n, m in counts((2 * i + 1) ** 2 + (2 * j + 1) ** 2 + (2 * k + 1) ** 2 for i, j, k in cube(8))
    if math.pi * math.sqrt(n) <= KK
]
CS_REC = [
    (PI * S3 * arb(n).sqrt(), m)
    for n, m in counts(i * i + j * j + k * k for i, j, k in cube(8) if (i + j + k) % 2)
    if math.pi * math.sqrt(3 * n) <= KK
]


def prod_ewald_D(x_str):
    x = arb(x_str)
    eta = arb(1)

    def Fr(r):
        return ((-x * r).exp() * (eta * r - x / (2 * eta)).erfc() + (x * r).exp() * (eta * r + x / (2 * eta)).erfc()) / (2 * r)

    def Gk(k):
        return 4 * PI * (-(k * k + x * x) / (4 * eta * eta)).exp() / (k * k + x * x)

    P = arb(0)
    N = arb(0)
    for r, m, s in NA_REAL:
        if r <= RR:
            if s > 0:
                P += m * Fr(r)
            else:
                N += m * Fr(r)
    for r, m, s in CS_REAL:
        if r <= RR:
            if s > 0:
                N += m * Fr(r)
            else:
                P += m * Fr(r)
    for k, m in NA_REC:
        P += m * Gk(k)
    for k, m in CS_REC:
        N += 2 / A ** 3 * m * Gk(k)
    return (P - N) / 2


def prod_shell_D(x_q):
    x = arb(x_q.numerator) / arb(x_q.denominator)
    P = arb(0)
    N = arb(0)
    for r, m, s in NA_REAL:
        t = m * (-x * (r - 1)).exp() / r
        if s > 0:
            P += t
        else:
            N += t
    for r, m, s in CS_REAL:
        t = m * (-x * (r - 1)).exp() / r
        if s > 0:
            N += t
        else:
            P += t
    return (-x).exp() * (P - N) / 2


TEST_PTS = [
    ("0", Q(0)),
    ("0.3", Q(3, 10)),
    ("1", Q(1)),
    ("2", Q(2)),
    ("5", Q(5)),
    ("8", Q(8)),
    ("10", Q(10)),
]

for xs, xq in TEST_PTS:
    d_mp_ew = mp_ewald_D(xs)
    d_prod_ew = prod_ewald_D(xs)
    diff_ew = abs(d_mp_ew - mp.mpf(d_prod_ew.mid().str(50, radius=False)))
    extra = ""
    if float(xs) >= 2.0:
        d_mp_dir = mp_direct_D(xs)
        d_prod_sh = prod_shell_D(xq)
        diff_dir = abs(d_mp_ew - d_mp_dir)
        diff_sh = abs(d_mp_ew - mp.mpf(d_prod_sh.mid().str(50, radius=False)))
        extra = f" | mp_direct diff={mp.nstr(diff_dir, 3)} | prod_shell diff={mp.nstr(diff_sh, 3)}"
    print(f"x={xs:>4}: mp_ewald={mp.nstr(d_mp_ew, 18)} | prod_ewald={d_prod_ew.str(18, radius=False)} | |diff|={mp.nstr(diff_ew, 3)}{extra}")

print("\n=== 3. Certificate Mutants vs Producer Controls ===")
src = (W1_DIR / "w1_certificate.py").read_text()
mut_dir = Path(__file__).resolve().parent / "mutants_w1"
mut_dir.mkdir(exist_ok=True)

mutants = {
    # M1: Zero out ALL tail bounds (ewald_tail = 0 and shell_tail = 0)
    "M1_zero_tails.py": src.replace(
        "return t", "return arb(0)"
    ).replace(
        "return (lattice_tail(arb(1), S3, arb(RS), f) + 2 * lattice_tail(A ** 3, A * S3, arb(RS), f)) / 2",
        "return arb(0)",
    ),
    # M2: Drop NaCl r = sqrt(2) shell (n = 2, 12 like-charge neighbours) from NA_REAL
    "M2_drop_nacl_r_sqrt2_shell.py": src.replace(
        "if 0 < n <= RS * RS]",
        "if 0 < n <= RS * RS and n != 2]",
    ),
    # M3: Drop NaCl r = sqrt(3) shell (n = 3, 8 opposite-charge neighbours) ONLY in Piece 2 & 3 shell_groups
    "M3_drop_shell_piece23_only.py": src.replace(
        "    for r, m, s in NA_REAL:\n        t = m * (-x * (r - 1)).exp() / r",
        "    for r, m, s in NA_REAL:\n        if abs(float(r.mid()) - math.sqrt(3)) < 1e-9: continue\n        t = m * (-x * (r - 1)).exp() / r",
    ),
    # M4: Flip box lower bound to UPPER bound in certify(): P(x1) - N(x2) instead of P(x2) - N(x1)
    "M4_upper_bound_instead_of_lower_bound.py": src.replace(
        "P2, _ = g(x2); _, N1 = g(x1); low = lo((P2 - N1) / 2)",
        "P1, _ = g(x1); _, N2 = g(x2); low = lo((P1 - N2) / 2)",
    ),
}

for name, code in mutants.items():
    p = mut_dir / name
    p.write_text(code)
    res = subprocess.run(
        [sys.executable, "-I", str(p), "controls"],
        capture_output=True,
        text=True,
        timeout=120,
    )
    status = "CAUGHT (exit != 0)" if res.returncode != 0 else "SURVIVED CONTROLS (exit == 0)"
    last_line = [ln for ln in res.stdout.strip().splitlines() if ln][-1] if res.stdout.strip() else ""
    print(f"Mutant {name}: {status} | {last_line}")
    for ln in res.stdout.strip().splitlines():
        if "FAIL" in ln or "planted sign change" in ln or "without the reciprocal" in ln:
            print(f"   {ln}")
