#!/usr/bin/env python3
"""Track D: Rouché certificate (Arb) for a Bohr-equivalent series of f(s) = sum a(n) n^(-s), a(n) = 1, tau, -tau, -1, 0 for
n = 1, 2, 3, 4, 0 mod 5, tau = -(2 + sqrt(10 - 2 sqrt 5))/(sqrt 5 - 1). Same structure as C_cubic_frontier/rouche_lattice.py.
Tail (N a multiple of 5), by blocks of five: with c = 2 + 2|tau|,
  c (N+5)^(1-s)/(5(s-1)) <= sum_{n>N} |a(n)| n^(-s) <= c [N^(-s) + N^(1-s)/(5(s-1))].
Written with AI assistance. Usage: rouche_dh.py PHASES N sigma0 t0 r M [mutant: notail]"""
import sys, math
from flint import arb, acb, ctx
ctx.prec = 128
phases, N, sig0, t0, r, M = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5], int(sys.argv[6])
mut = sys.argv[7] if len(sys.argv) > 7 else ""
assert N % 50 == 0
tau = -(2 + (10 - 2 * arb(5).sqrt()).sqrt()) / (arb(5).sqrt() - 1); at = -tau
def coef(n): return (arb(0), arb(1), tau, -tau, arb(-1))[n % 5]
def mod(n): return (arb(0), arb(1), at, at, arb(1))[n % 5]
spf = list(range(N + 1))
for i in range(2, math.isqrt(N) + 1):
    if spf[i] == i:
        for j in range(i * i, N + 1, i):
            if spf[j] == j: spf[j] = i
tp = {}
for l in open(phases):
    if l.startswith("#"): continue
    p, t = l.split(); p = int(p)
    if p <= N: tp[p] = float(t)
sigma0, tt0, rr = arb(sig0), arb(t0), arb(r)
chi = {p: acb.exp_pi_i(acb(-2 * arb(t))) for p, t in tp.items()}
def zn(s):
    u = [None, acb(1)] + [None] * (N - 1); tot = acb(1)
    for n in range(2, N + 1):
        p = spf[n]
        if p == n:
            v = (-s * arb(n).log()).exp(); c = chi.get(n); u[n] = v * c if c is not None else v
        else: u[n] = u[n // p] * u[p]
        if n % 5: tot += coef(n) * u[n]
    return tot
sl = sigma0 - rr; c5 = 2 + 2 * at
def tail(Nc, s): return c5 * (arb(Nc) ** (-s) + arb(Nc) ** (1 - s) / (5 * (s - 1)))
def tail_lower(Nc, s): return c5 * arb(Nc + 5) ** (1 - s) / (5 * (s - 1))
L = arb(0); cum = [arb(0)] * 2; cuts = [N // 10, N // 2]
for n in range(2, N + 1):
    if n % 5:
        w = mod(n) * (-sl * arb(n).log()).exp(); L += w * arb(n).log()
        for i, c in enumerate(cuts):
            if n > c: cum[i] = cum[i] + w
T = tail(N, sl); okt = True
for i, c in enumerate(cuts):
    Tc = tail(c, sl) if mut != "notail" else arb(0); need = cum[i] + tail_lower(N, sl)
    good = bool(Tc > need) and bool(Tc < need * arb("1.10") + (T - tail_lower(N, sl)))
    okt = okt and good
    print(f"tail control N0 = {c}: bound {float(Tc.mid()):.6e} >= absolute sum over (N0, N] + lower bound beyond N = {float(need.mid()):.6e}, and within 10 % -> {'PASS' if good else 'FAIL'}")
if not okt: sys.exit(1)
arcerr = L * rr * arb.pi() / M
print(f"N = {N}, primes with a phase: {len(tp)}, centre {sig0} + {t0} i, radius {r}, M = {M}")
print(f"L = {float(L.mid()):.6f}, tail T = {float(T.mid()):.6e}, arc term L r pi/M = {float(arcerr.mid()):.6e}", flush=True)
vals = []; least = None
for k in range(M):
    s = acb(sigma0, tt0) + rr * acb.exp_pi_i(acb(arb(2 * k) / M)); v = zn(s); vals.append(v)
    if not bool(s.real > sl - rr * arb("1e-20")):           # edge control (V3): L and the tail must be taken at the left edge
        print(f"FAIL at sample {k}: the sample lies left of the abscissa where L and the tail are evaluated"); sys.exit(1)
    a = abs(v); least = a if least is None or bool(a < least) else least
    if not bool(a - arcerr > T):
        print(f"FAIL at sample {k}: |Z_N| = {float(a.mid()):.6e} does not exceed arc term + tail"); sys.exit(1)
    if k % 8 == 0: print(f"  sample {k}: |Z_N| = {float(a.mid()):.6e}", flush=True)
wind = arb(0)
for k in range(M):
    q = vals[(k + 1) % M] / vals[k]
    if not bool(q.real > 0) and not (bool(q.imag > 0) or bool(q.imag < 0)):
        print("FAIL: ambiguous argument step"); sys.exit(1)
    wind += q.arg()
w = wind / (2 * arb.pi()); wi = round(float(w.mid()))
if not w.contains(wi) or float(w.rad()) > 0.1: print("FAIL: winding number not an integer ball"); sys.exit(1)
margin = least - arcerr - T
print(f"least |Z_N| on the samples = {float(least.mid()):.6e}; margin least - arc - tail >= {float(margin.lower()):.6e}")
print(f"winding number of Z_N = {wi}")
if wi >= 1: print(f"CERTIFIED: f_chi has exactly {wi} zero(s) in |s - ({sig0} + {t0} i)| < {r}; real part > {float((sigma0 - rr).lower()):.6f}")
else: print("NO ZERO in this disc (winding number 0)"); sys.exit(3)
