#!/usr/bin/env python3
"""Track V, EXPLORATORY (written after the verdicts; proves nothing by itself): the V2 computation with the lattice sums
cut after three shells, as the paper says it did, and with equal potentials. Written with AI assistance."""
import math, numpy as np
SH = {"nacl": [(1.0, -6), (math.sqrt(2), 12), (math.sqrt(3), -8), (2.0, 6), (math.sqrt(5), -24), (math.sqrt(6), 24)],
      "cscl": [(1.0, -8), (2 / math.sqrt(3), 6), (math.sqrt(8 / 3), 12), (math.sqrt(11 / 3), -24), (2.0, 8), (4 / math.sqrt(3), 6)]}
kTe, lB, Rc, L, sig = 25.69, 0.7135, 8.4, 23.0, 0.7; a = Rc + L
def vadg(r):
    h = r - 2 * Rc
    if h <= 0: return float("inf")
    if h >= 2 * L: return 0.0
    u = h / (2 * L); return 16 * math.pi * Rc * L * L * sig ** 1.5 / 35 * (28 * (u ** -0.25 - 1) + 20 / 11 * (1 - u ** 2.75) + 12 * (u - 1))
def elat(k, d, c_mM, ns, pp, pm):
    kap = math.sqrt(c_mM * 1e-3) / 0.3040; e = 0.0
    for r, c in SH[k][:ns]:
        rr = r * d; es = a * a / lB * math.exp(-kap * (rr - 2 * a)) / rr; n = abs(c)
        e += n * ((pp * pm) if c < 0 else 0.5 * (pp * pp + pm * pm)) * es + n * vadg(rr)
    return 0.5 * e
def best(k, c, ns, pp, pm): return min(elat(k, d, c, ns, pp, pm) for d in np.linspace(40, 90, 2001))
for label, pp, pm in (("measured potentials 12.3 / -14.5 mV", 12.3 / kTe, -14.5 / kTe), ("equal potentials 13.4 / -13.4 mV", 13.4 / kTe, -13.4 / kTe)):
    for ns in (3, 6):
        row = []
        for c in (4.0, 1.0, 0.6, 0.4, 0.3, 0.2, 0.15, 0.1, 0.05, 0.03, 0.01):
            row.append(f"{c:g}: {best('nacl', c, ns, pp, pm) - best('cscl', c, ns, pp, pm):+.3f}")
        print(f"{label}, {ns} shells, NaCl - CsCl [kT] by salt [mM]: " + "  ".join(row))
