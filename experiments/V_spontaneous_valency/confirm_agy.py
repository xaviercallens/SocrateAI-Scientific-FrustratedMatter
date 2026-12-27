#!/usr/bin/env python3
"""Track V: the producer's own check of three findings of the cross-family verifier (verify_agy/REPORT.md).
Complete sums with EQUAL potentials; three-shell share of the CsCl energy at 0.2 mM; like/opposite weight excess.
Written with AI assistance. Usage: confirm_agy.py"""
import math, numpy as np
def shells(kind, R):
    N = R * R; acc = np.zeros(N + 1, dtype=np.int64); ax = np.arange(-R, R + 1); Y, Z = np.meshgrid(ax, ax, indexing="ij"); yz = Y * Y + Z * Z
    for x in range(-R, R + 1):
        n = x * x + yz; m = n <= N
        if kind == "nacl": w = 1 - 2 * ((x + Y + Z) & 1)
        else:
            ev = (x % 2 == 0) & (Y % 2 == 0) & (Z % 2 == 0); od = (x % 2 == 1) & (Y % 2 == 1) & (Z % 2 == 1); w = ev.astype(np.int64) - od.astype(np.int64)
        acc += np.bincount(n[m], weights=w[m], minlength=N + 1).astype(np.int64)
    acc[0] = 0; i = np.nonzero(acc)[0]; return np.sqrt(i.astype(float)), acc[i].astype(float)
# low salt needs a large radius: kappa = 0.0033/nm at 0.001 mM is out of reach of shell sums; go down to 0.01 mM only
LAT = {"nacl": shells("nacl", 400), "cscl": shells("cscl", 700)}; LAT["cscl"] = (LAT["cscl"][0] / math.sqrt(3), LAT["cscl"][1])
kTe, lB, Rc, L, sig = 25.69, 0.7135, 8.4, 23.0, 0.7; a = Rc + L
def vadg(r):
    h = r - 2 * Rc; out = np.zeros_like(r); m = (h > 0) & (h < 2 * L); u = h[m] / (2 * L)
    out[m] = 16 * math.pi * Rc * L * L * sig ** 1.5 / 35 * (28 * (u ** -0.25 - 1) + 20 / 11 * (1 - u ** 2.75) + 12 * (u - 1)); out[h <= 0] = np.inf; return out
def elat(k, d, c_mM, pp, pm, ns=None):
    r, c = LAT[k]
    if ns: r, c = r[:ns], c[:ns]
    rr = r * d; kap = math.sqrt(c_mM * 1e-3) / 0.3040; opp = c < 0; n = np.abs(c); es = a * a / lB * np.exp(-kap * (rr - 2 * a)) / rr; br = vadg(rr)
    return 0.25 * (math.fsum(n * np.where(opp, pp * pm, pp * pp) * es + n * br) + math.fsum(n * np.where(opp, pp * pm, pm * pm) * es + n * br))
def best(k, c, pp, pm, ns=None):
    dg = np.linspace(55, 70, 601); return min(elat(k, d, c, pp, pm, ns) for d in dg)
print("like/opposite weight excess: %.4f %%" % (100 * ((12.3 ** 2 + 14.5 ** 2) / 2 / (12.3 * 14.5) - 1)))
for label, pp, pm in (("measured 12.3 / -14.5 mV", 12.3 / kTe, -14.5 / kTe), ("equal 13.4 / -13.4 mV", 13.4 / kTe, -13.4 / kTe)):
    print(label + ", complete sums, NaCl - CsCl [kT]: " + "  ".join(f"{c:g} mM: {best('nacl', c, pp, pm) - best('cscl', c, pp, pm):+.4f}" for c in (4.0, 0.2, 0.05, 0.03, 0.01)), flush=True)
pp, pm = 12.3 / kTe, -14.5 / kTe
print("CsCl at 0.2 mM: three shells %.3f kT, complete %.3f kT, share %.1f %%" % (best("cscl", 0.2, pp, pm, 3), best("cscl", 0.2, pp, pm), 100 * best("cscl", 0.2, pp, pm, 3) / best("cscl", 0.2, pp, pm)))
