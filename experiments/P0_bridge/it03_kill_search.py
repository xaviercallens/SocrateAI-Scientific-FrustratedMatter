"""P0 it03 [X]: kill search for the weighted max-min problem.

Usage: python -I it03_kill_search.py SEED NRANDOM NSTARTS
F_{lam,s}(L) = min(N(L), lam N(L*) - s) over covolume-one lattices in R^3. Prediction (RESULT.md, Theorem W): the
maximum is F*(lam, s), attained only on the Bain arc at tau*(lam, s). Kill: some L with F(L) > F* + 1e-9 off the arc.
Lattices: reduced parameters P = (t2, t3, a, b, c) of F12-H1 Lemma 1 (Gram G(P)), N and N* by enumeration
|x_i| <= 3 (LLL-reduced first; radius from the smallest eigenvalue), plus random-basis lattices for the sampling stage.
Search: uniform sampling + SLSQP epigraph ascent (max t s.t. x^T G x / D^(1/3) >= t, lam y^T G^-1 y D^(1/3) - s >= t,
for |x_i|, |y_i| <= 2), then exact re-evaluation.
"""
import sys, itertools
import numpy as np
from scipy.optimize import minimize, brentq

seed, nrand, nstarts = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(seed)


def vecs(R):
    v = np.array([x for x in itertools.product(range(-R, R + 1), repeat=3) if x > (0, 0, 0)], float)
    return v


V3, V2, V6 = vecs(3), vecs(2), vecs(6)


def gram(P):
    t2, t3, a, b, c = P
    return np.array([[1, t2, t3], [t2, a + t2 * t2, c + t2 * t3], [t3, c + t2 * t3, b + t3 * t3]])


def lll(B, delta=0.99):
    """LLL reduction of the rows of B (float, 3x3)."""
    B = B.copy(); n = 3
    def gso(B):
        Bs = np.zeros_like(B); mu = np.zeros((n, n))
        for i in range(n):
            Bs[i] = B[i]
            for j in range(i):
                mu[i, j] = B[i] @ Bs[j] / (Bs[j] @ Bs[j]); Bs[i] -= mu[i, j] * Bs[j]
        return Bs, mu
    k = 1; it = 0
    while k < n and it < 10000:
        it += 1
        Bs, mu = gso(B)
        for j in range(k - 1, -1, -1):
            q = round(mu[k, j])
            if q:
                B[k] -= q * B[j]; Bs, mu = gso(B)
        if Bs[k] @ Bs[k] >= (delta - mu[k, k - 1] ** 2) * (Bs[k - 1] @ Bs[k - 1]):
            k += 1
        else:
            B[[k, k - 1]] = B[[k - 1, k]]; k = max(k - 1, 1)
    return B


def minnorm(G):
    """Exact (float) minimal squared norm of the form G: LLL, then enumeration with radius from lambda_min."""
    C = np.linalg.cholesky(G).T            # G = C^T C, rows of C^T are basis vectors
    B = lll(C.T.copy())
    Gr = B @ B.T
    lmin = np.linalg.eigvalsh(Gr)[0]
    m0 = min(Gr[0, 0], Gr[1, 1], Gr[2, 2])
    R = int(np.floor(np.sqrt(m0 / lmin))) + 1
    V = V6 if R > 3 else V3
    if R > 6:
        V = vecs(R)
    return np.min(np.einsum('ij,jk,ik->i', V, Gr, V))


def NN(G, V=None):
    D = np.linalg.det(G)
    return minnorm(G) / D ** (1 / 3), minnorm(np.linalg.inv(G)) * D ** (1 / 3)


# Bain arc (F12-H1 / F13-T3 formulas, checked in it02 against exact enumeration)
def Narc(t): return ((2 + t) ** 3 / (16 * t)) ** (1 / 3)
def Ndarc(t): return ((t + 1) ** 3 / (4 * t * t)) ** (1 / 3)


def arc_opt(lam, s):
    h = lambda t: Narc(t) - (lam * Ndarc(t) - s)    # strictly increasing in t on [1, 2]
    if h(2) <= 0:
        return 2.0, Narc(2)
    if h(1) >= 0:
        return 1.0, lam * Ndarc(1) - s
    t = brentq(h, 1, 2, xtol=1e-15)
    return t, Narc(t)


def F(G, lam, s, V=V3):
    n, nd = NN(G, V)
    return min(n, lam * nd - s)


def ascent(P0, lam, s):
    x0 = np.r_[P0, F(gram(P0), lam, s)]

    def cons(z):
        G = gram(z[:5]); D = np.linalg.det(G)
        if D <= 1e-9:
            return -np.ones(2 * len(V2))
        Gi = np.linalg.inv(G)
        p = np.einsum('ij,jk,ik->i', V2, G, V2) / D ** (1 / 3) - z[5]
        d = lam * np.einsum('ij,jk,ik->i', V2, Gi, V2) * D ** (1 / 3) - s - z[5]
        return np.r_[p, d]
    bnds = [(0, 0.5), (0, 0.5), (0.5, 3), (0.5, 3), (-1.5, 1.5), (None, None)]
    r = minimize(lambda z: -z[5], x0, constraints=[{'type': 'ineq', 'fun': cons}], bounds=bnds, method='SLSQP',
                 options={'maxiter': 400, 'ftol': 1e-14})
    return r.x[:5]


combos = [(lam, s) for lam in (0.9, 0.95, 1.0, 1.03, 1.06, 1.1, 1.3) for s in (0.0, 0.03, -0.03)]
worst = -np.inf
for lam, s in combos:
    tstar, Fstar = arc_opt(lam, s)
    best = -np.inf; bestP = None
    # stage 1: uniform sampling, random bases (covolume normalised inside NN)
    B = rng.normal(size=(nrand, 3, 3))
    for k in range(nrand):
        G = B[k] @ B[k].T
        f = F(G, lam, s)
        if f > best:
            best, bestP = f, ('basis', B[k])
    # stage 2: SLSQP ascents from random reduced parameters
    for k in range(nstarts):
        a = rng.uniform(0.75, 1.2); b = rng.uniform(a, 1.4)
        P0 = np.array([rng.uniform(0, 0.5), rng.uniform(0, 0.5), a, b, rng.uniform(-a / 2, a / 2)])
        try:
            P = ascent(P0, lam, s)
        except Exception as e:  # logged, not hidden
            print("  ascent error", repr(e)); continue
        G = gram(P)
        if np.linalg.det(G) <= 0:
            continue
        f = F(G, lam, s)
        if f > best:
            best, bestP = f, ('P', P)
    # re-check best with |x| <= 6
    G = gram(bestP[1]) if bestP[0] == 'P' else bestP[1] @ bestP[1].T
    f6 = F(G, lam, s)
    n, nd = NN(G)
    assert n <= 2 ** (1 / 3) + 1e-9 and nd <= 2 ** (1 / 3) + 1e-9, 'Hermite bound violated: enumeration bug'
    excess = f6 - Fstar
    worst = max(worst, excess)
    flag = "CANDIDATE" if excess > 1e-9 else ""
    print(f"lam={lam:5.2f} s={s:+.2f}  tau*={tstar:.6f} F*={Fstar:.10f}  best found={f6:.10f}  excess={excess:+.2e} "
          f"(N={n:.6f}, N*={nd:.6f}; arc N(tau*)={Narc(tstar):.6f} N*(tau*)={Ndarc(tstar):.6f}) {flag}", flush=True)
print(f"SUMMARY combos={len(combos)} max excess (best F - F*) = {worst:+.3e}; kill threshold +1e-9 -> "
      f"{'KILL CANDIDATE' if worst > 1e-9 else 'not triggered'}")
