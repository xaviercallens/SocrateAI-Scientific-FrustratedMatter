#!/usr/bin/env python3
"""Track B, controls K6 of the grouped bound and an Arb re-check of sampled leaves. Written with AI assistance.
Usage: g3_controls.py COEFFS N K0 [STRIPFILE SAMPLEFILE]      (python-flint)"""
import sys, math, random
from flint import arb, acb, ctx
ctx.prec = 100
coef, N, K0 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
r3 = [0] + [int(x) for x in open(coef).read().split()[:N]]
fails = []
def check(name, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)
    if not ok: fails.append(name)
def split(n):
    m = n; e = [0, 0, 0]
    for j, p in enumerate((2, 3, 5)):
        while m % p == 0: m //= p; e[j] += 1
    return m, e
def groups(sig, drop=None):
    g = {}; C = 0.0; plain = 0.0
    for n in range(1, N + 1):
        if not r3[n]: continue
        k, e = split(n); w = (1 if n % 2 == 0 else -1) * r3[n] * n ** -sig
        if k > 1: plain += abs(w)
        if k == drop: continue
        if k > K0: C += abs(w)
        else: g.setdefault(k, []).append((w, e))
    return g, C, plain
# (a) assembly identity at chi = 1: A + sum_k B_k + (signed rest) = sum_{n<=N} c_n n^(-sigma)
sig = 2.5; g, C, plain = groups(sig); direct = math.fsum((1 if n % 2 == 0 else -1) * r3[n] * n ** -sig for n in range(1, N + 1))
rest = math.fsum((1 if n % 2 == 0 else -1) * r3[n] * n ** -sig for n in range(1, N + 1) if r3[n] and split(n)[0] > K0)
tot = math.fsum(w for v in g.values() for w, e in v) + rest
check("K6a identity A + sum B_k + rest = partial sum at chi = 1, sigma = 2.5", abs(tot - direct) < 1e-10, f"{tot:.12f} vs {direct:.12f}")
gm, _, _ = groups(sig, drop=11); totm = math.fsum(w for v in gm.values() for w, e in v) + rest
check("K6a mutant: dropping the group k = 11 breaks the identity", abs(totm - direct) > 1e-6, f"difference {totm - direct:+.6f}")
# (b) the grouped bound is at least the plain bound of article 1 (term-by-term absolute values) on random theta
random.seed(20261226); worst = 1e9
for _ in range(1000):
    th = [random.uniform(0, 2 * math.pi) for _ in range(3)]; a1 = 0.0; s = 0.0
    for k, v in g.items():
        z = sum(w * complex(math.cos(e[0] * th[0] + e[1] * th[1] + e[2] * th[2]), -math.sin(e[0] * th[0] + e[1] * th[1] + e[2] * th[2])) for w, e in v)
        if k == 1: a1 = abs(z)
        else: s += abs(z)
    worst = min(worst, (a1 - s - C) - (a1 - plain))
check("K6b grouped bound >= plain bound on 1000 random theta, sigma = 2.5", worst >= -1e-12, f"least gain {worst:.6f}")
# (c) Arb re-evaluation of sampled leaves of one strip
if len(sys.argv) > 5:
    L = open(sys.argv[4]).read().split("\n"); hd = L[0].split(); q = int(hd[4]); nt = int(hd[5]); s1, s2 = arb(hd[0]), arb(hd[1]); sm = (s1 + s2) / 2
    cs = [float.fromhex(x) for x in L[1].split()]; slack = arb(cs[0]) + arb(cs[1]) + arb(cs[2]); lip = cs[4:7]
    # recompute everything from the coefficient table, not from the file's weights
    gr = {}; C2 = arb(0); E2 = arb(0); L2 = [arb(0)] * 3
    for n in range(1, N + 1):
        if not r3[n]: continue
        k, e = split(n); ln = arb(n).log()
        if k > K0: C2 += r3[n] * (-s1 * ln).exp(); continue
        w = (1 if n % 2 == 0 else -1) * r3[n] * (-sm * ln).exp(); gr.setdefault(k, []).append((w, e)); E2 += r3[n] * ln * (-s1 * ln).exp()
        for j in range(3): L2[j] = L2[j] + abs(w) * e[j]
    d = arb(3).sqrt() / 2; u0 = arb(N).sqrt() - 2 * d; T2 = 4 * arb.pi() * (1 + d / u0) ** 2 * u0 ** (3 - 2 * s1) / (2 * s1 - 3)
    sl2 = C2 + (s2 - s1) / 2 * E2 + T2
    check("K6c constants of the strip file dominate the Arb values", bool(arb(cs[0]) >= C2) and bool(arb(cs[1]) >= (s2 - s1) / 2 * E2) and bool(arb(cs[2]) >= T2) and all(bool(arb(lip[j]) >= L2[j]) for j in range(3)), f"C {cs[0]:.6f} >= {float(C2.mid()):.6f}, E {cs[1]:.6f}, T {cs[2]:.6f}")
    nbad = 0; ns = 0; least = None
    for line in open(sys.argv[5]).read().split("\n")[:60]:
        if not line.strip(): continue
        v = line.split(); ix = [int(x) for x in v[:3]]; dp = [int(x) for x in v[3:6]]; rust_lb = float(v[6])
        th = [arb(2 * ix[j] + 1) / (1 << (dp[j] + 1)) * 2 for j in range(3)]            # in units of pi
        a1 = arb(0); s = arb(0)
        for k, vv in gr.items():
            z = acb(0)
            for w, e in vv: z += w * acb.exp_pi_i(acb(-(e[0] * th[0] + e[1] * th[1] + e[2] * th[2])))
            if k == 1: a1 = abs(z)
            else: s += abs(z)
        var = sum(L2[j] * arb.pi() / (1 << dp[j]) for j in range(3)); lb = a1 - s - var - sl2; ns += 1
        if not bool(lb > 0): nbad += 1
        least = lb if least is None or bool(lb < least) else least
    check(f"K6c Arb lower bound positive on {ns} sampled leaves", nbad == 0 and ns > 0, f"least Arb bound {float(least.mid()):.3e}")
print("failed:", fails); sys.exit(1 if fails else 0)
