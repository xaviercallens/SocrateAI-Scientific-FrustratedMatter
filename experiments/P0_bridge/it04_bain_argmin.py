"""P0 it04 [X]: on the Bain arc, argmin over tau of W_{a,lam,u}(BCT(tau)) versus the tropical prediction tau*(lam, s).

Usage: python -I it04_bain_argmin.py
W(tau) = (theta_L(a) - 1) + u (theta_{L*}(lam a) - 1), L = BCT(tau) at covolume one, u = 1 (s = 0).
log W by log-sum-exp over |x_i| <= 4 (BCT Gram is well conditioned on [1, 2]; terms beyond are < e^{-pi a 3}).
Minimisation: grid of 2001 tau values in [1, 2] then golden-section refinement in the best cell.
Prints tau_a, the tropical tau*, and a (tau_a - tau*) to show the O(1/a) approach. Also the direction in density:
lam = pi^2 s1^2 s2^2 rho^(4/3) increases with rho (DICTIONARY), so this table gives the T = 0 lattice ground state ON
THE ARC (lattices restricted to the arc) as the density grows at large a.
"""
import itertools
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import logsumexp

V = np.array([x for x in itertools.product(range(-4, 5), repeat=3) if x != (0, 0, 0)], float)


def grams(tau):
    G0 = np.array([[1, 0, .5], [0, 1, .5], [.5, .5, (2 + tau) / 4]])
    D = tau / 4
    G = G0 / D ** (1 / 3)
    Gd = np.linalg.inv(G0) * D ** (1 / 3)
    return np.einsum('ij,jk,ik->i', V, G, V), np.einsum('ij,jk,ik->i', V, Gd, V)


def logW(tau, a, lam, u=1.0):
    q, qd = grams(tau)
    return logsumexp(np.r_[-np.pi * a * q, np.log(u) - np.pi * lam * a * qd])


def Narc(t): return ((2 + t) ** 3 / (16 * t)) ** (1 / 3)
def Ndarc(t): return ((t + 1) ** 3 / (4 * t * t)) ** (1 / 3)


def tau_star(lam, s=0.0):
    h = lambda t: Narc(t) - (lam * Ndarc(t) - s)
    if h(2) <= 0: return 2.0
    if h(1) >= 0: return 1.0
    return brentq(h, 1, 2, xtol=1e-15)


# sanity: grams reproduce the arc formulas
for t in (1.0, 1.3, np.sqrt(2), 1.8, 2.0):
    q, qd = grams(t)
    assert abs(q.min() - Narc(t)) < 1e-12 and abs(qd.min() - Ndarc(t)) < 1e-12

grid = np.linspace(1, 2, 2001)
print(f"thresholds: BCC for lam <= {(27/32)**(1/3):.6f}, FCC for lam >= {(32/27)**(1/3):.6f} (s = 0)")
for lam in (0.93, 0.96, 0.98, 1.0, 1.01, 1.02, 1.04, 1.07):
    ts = tau_star(lam)
    out = []
    for a in (40, 80, 160, 320, 640, 1280):
        vals = np.array([logW(t, a, lam) for t in grid])
        k = int(np.argmin(vals))
        lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
        r = minimize_scalar(lambda t: logW(t, a, lam), bounds=(lo, hi), method='bounded', options={'xatol': 1e-12})
        ta = r.x if r.fun <= vals[k] else grid[k]
        out.append((a, ta))
    print(f"lam={lam:5.2f} tau*={ts:.6f} | " + "  ".join(f"a={a}: {ta:.5f} (a*dtau={a*(ta-ts):+.2f})" for a, ta in out),
          flush=True)
