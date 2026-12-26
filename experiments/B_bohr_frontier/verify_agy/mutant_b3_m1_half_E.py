#!/usr/bin/env python3
"""Track B, B3: data of one strip [s1, s2] for the grouped-bound certificate (Arb). Written with AI assistance.
For every chi and every sigma in [s1, s2]:  |Z_chi(sigma)| >= |A(theta)| - sum_{1<k<=K0} |B_k(theta)| - C - E - T - (Lipschitz terms),
n = k m, m 5-smooth, k coprime to 30;  A = B_1;  B_k(theta) = sum_m c_{km} (km)^(-sigma_m) e^{-i <e(m), theta>}, sigma_m = (s1+s2)/2.
C = sum over n <= N with k > K0 of |c_n| n^(-s1);  E = (s2-s1)/2 * sum over grouped n of |c_n| log n n^(-s1);  T = tail(N, s1).
Output: constants rounded up, the terms (k, e2, e3, e5, weight as an exact binary float), and a table of cos, sin(2 pi a/2^q).
Usage: g3_prepare.py COEFFS N K0 s1 s2 q OUT"""
import sys, math
from flint import arb, ctx
ctx.prec = 100
coef, N, K0, s1s, s2s, q, out = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5], int(sys.argv[6]), sys.argv[7]
r3 = [0] + [int(x) for x in open(coef).read().split()[:N]]; assert len(r3) == N + 1
s1, s2 = arb(s1s), arb(s2s); sm = (s1 + s2) / 2
def up(x):
    v = float((x.mid() + x.rad()).upper()) if hasattr(x, "upper") else float(x); return math.nextafter(v, math.inf)
C = arb(0); Esum = arb(0); L = [arb(0)] * 3; terms = []; W = arb(0)
for n in range(1, N + 1):
    if not r3[n]: continue
    m = n; e = [0, 0, 0]
    for j, p in enumerate((2, 3, 5)):
        while m % p == 0: m //= p; e[j] += 1
    ln = arb(n).log(); w1 = r3[n] * (-s1 * ln).exp()
    if m > K0: C += w1; continue
    wm = r3[n] * (-sm * ln).exp(); Esum += w1 * ln; W += wm
    for j in range(3): L[j] = L[j] + wm * e[j]
    wf = float(wm.mid()); assert abs(wf - float(wm.mid())) == 0
    terms.append((m, e[0], e[1], e[2], (wf if n % 2 == 0 else -wf)))
d = arb(3).sqrt() / 2; u0 = arb(N).sqrt() - 2 * d; T = 4 * arb.pi() * (1 + d / u0) ** 2 * u0 ** (3 - 2 * s1) / (2 * s1 - 3)
E = (s2 - s1) / 4 * Esum  # MUTANT B3-M1
# rounding allowance: every weight and every table entry is within 2^-52 relative of the true value; the sums have at most
# len(terms) additions. delta = 8 * 2^-52 * len(terms) * W bounds all of it with room (see RESULT.md)
delta = arb(8) * arb(2) ** -52 * len(terms) * W + arb("1e-12")
with open(out, "w") as fo:
    fo.write(f"{s1s} {s2s} {N} {K0} {q} {len(terms)}\n")
    fo.write(" ".join(float(up(x)).hex() for x in (C, E, T, delta, L[0], L[1], L[2])) + "\n")
    for t in terms: fo.write(f"{t[0]} {t[1]} {t[2]} {t[3]} {t[4].hex()}\n")
    M = 1 << q
    for a in range(M):
        z = arb(2 * a) / M; fo.write(f"{float(arb.cos_pi(z).mid()).hex()} {float(arb.sin_pi(z).mid()).hex()}\n")
print(f"strip [{s1s}, {s2s}] N = {N} K0 = {K0}: {len(terms)} grouped terms, C <= {up(C):.6f}, E <= {up(E):.6f}, T <= {up(T):.6f}, delta <= {up(delta):.2e}, L = {up(L[0]):.4f} {up(L[1]):.4f} {up(L[2]):.4f}")
