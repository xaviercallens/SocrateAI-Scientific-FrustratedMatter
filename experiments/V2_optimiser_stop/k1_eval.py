#!/usr/bin/env python3
"""V2b control K1: Arb value of the truncated sum at (sigma, 0) with a phase file. Written with AI assistance.
Usage: k1_eval.py LATTICE(nacl|sc) R3FILE PHASES N sigma"""
import sys, math
from flint import arb, acb, ctx
ctx.prec = 128
lat, N = sys.argv[1], int(sys.argv[4]); s = arb(sys.argv[5])
r3 = [0] + [int(x) for x in open(sys.argv[2]).read().split()[:N]]
tp = {int(l.split()[0]): l.split()[1] for l in open(sys.argv[3]) if not l.startswith("#")}
spf = list(range(N + 1))
for i in range(2, math.isqrt(N) + 1):
    if spf[i] == i:
        for j in range(i * i, N + 1, i):
            if spf[j] == j: spf[j] = i
u = [None, acb(1)] + [None] * (N - 1); tot = acb((-1 if lat == "nacl" else 1) * r3[1])
for n in range(2, N + 1):
    p = spf[n]
    u[n] = (-s * arb(n).log()).exp() * (acb.exp_pi_i(acb(-2 * arb(tp[n]))) if n in tp else 1) if p == n else u[n // p] * u[p]
    tot += (-1 if (lat == "nacl" and n % 2) else 1) * r3[n] * u[n]
a = abs(tot); print(f"{lat} N = {N} sigma = {sys.argv[5]}: |Z_N| = {float(a.mid()):.3e} -> {'PASS' if bool(a < arb('1e-6')) else 'FAIL'}")
