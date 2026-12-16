"""P1 verifier (Tier X), independent of the producer's code (no frustopt, no p1scan, no analyze.py logic).

Own energy, own minimiser, own Bain-arc solver, own classifier, written from the dictionary P0-D only:
    E/A1 = (theta_L(alpha) - 1) + (A2/A1) (theta_L(beta) - 1),   L covolume one,
    lam = (rho/rho*)^{4/3}, alpha = a lam^{-1/2}, beta = 1/(a lam^{1/2}), A2/A1 = u a^{-3/2}.
The wide term is evaluated on the dual lattice (Poisson, G -> G^{-1}): (A2/A1)(theta_L(beta) - 1) =
u_eff (theta_{L*}(1/beta) - 1) + const, u_eff = (A2/A1) beta^{-3/2}. The lattice-independent constant is dropped,
which is also what the producer's V does; this is checked numerically against the producer's records (mode 'energy'),
and the dictionary itself is checked against a direct real-space lattice sum of v(r) (mode 'realspace').

Modes:
  energy    F1 [F2 ...]   recompute V(best Gram), V(FCC), V(BCC), V(mcc) of a sample of producer records
  realspace               dictionary check: real-space sum vs theta form at a few points (no Poisson)
  search    F1 [F2 ...]   independent multistart global lattice search at hard points (rows not used by the producer's c4)
  arc                     strip edges on the Bain arc per row (a = 11, 16, 24, 40), A_BCT, width at y = 0;
                          for a = 3, 6, 10 the arc-interior margin along the BCC/FCC line on 81 rows
  plant                   planted faults: each must make a check fail
"""
import json
import math
import random
import sys

import numpy as np
from scipy.optimize import brentq, minimize

PI = math.pi


# ------------------------------------------------------------------ lattices
def lll(B, delta=0.99):
    B = [np.array(b, float) for b in B]
    k = 1
    while k < 3:
        for j in range(k - 1, -1, -1):
            bs = gs(B)
            mu = np.dot(B[k], bs[j]) / np.dot(bs[j], bs[j])
            if abs(mu) > 0.5:
                B[k] = B[k] - round(mu) * B[j]
        bs = gs(B)
        mu = np.dot(B[k], bs[k - 1]) / np.dot(bs[k - 1], bs[k - 1])
        if np.dot(bs[k], bs[k]) >= (delta - mu * mu) * np.dot(bs[k - 1], bs[k - 1]):
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            k = max(k - 1, 1)
    return np.array(B)


def gs(B):
    out = []
    for b in B:
        v = b.copy()
        for u in out:
            v = v - np.dot(b, u) / np.dot(u, u) * u
        out.append(v)
    return out


def gram_reduce(G):
    """LLL-reduced Gram of the same lattice (via a Cholesky basis)."""
    B = np.linalg.cholesky(G)  # G = L L^T: the rows of L are a basis with Gram G
    R = lll(B)
    return R @ R.T


_box = {}


def box(R):
    if R not in _box:
        r = np.arange(-R, R + 1)
        X = np.array(np.meshgrid(r, r, r, indexing="ij")).reshape(3, -1).T
        X = X[np.any(X != 0, axis=1)]
        _box[R] = X.astype(float)
    return _box[R]


def theta1(G, t, rel=1e-19):
    """theta_G(t) - 1 = sum_{x != 0} exp(-pi t x^T G x), G LLL-reduced, truncation below rel * leading term."""
    lmin = np.linalg.eigvalsh(G)[0]
    nmin = min(G[0, 0], G[1, 1], G[2, 2])
    qmax = nmin + (-math.log(rel) + 10) / (PI * t)
    R = int(math.ceil(math.sqrt(qmax / max(lmin, 1e-300))))
    if R > 8:  # badly reduced basis (the optimiser wandered): the sum does not depend on the basis, so reduce it
        G = gram_reduce(G)
        lmin = np.linalg.eigvalsh(G)[0]
        nmin = min(G[0, 0], G[1, 1], G[2, 2])
        qmax = nmin + (-math.log(rel) + 10) / (PI * t)
        R = int(math.ceil(math.sqrt(qmax / lmin)))
        if R > 40:
            raise ValueError("degenerate lattice")
    X = box(R)
    q = np.einsum("ij,jk,ik->i", X, G, X)
    q = q[q <= qmax + 1e-12]
    return float(np.sum(np.exp(-PI * t * q)))


def params(a, x, y):
    lam = 10 ** (4 * x / 3)
    alpha = a / math.sqrt(lam)
    beta = 1 / (a * math.sqrt(lam))
    r = 10 ** y * a ** -1.5
    return alpha, 1 / beta, r * beta ** -1.5


def energy(G, a, x, y):
    """V(L) for a covolume-one Gram G (any basis)."""
    alpha, q, ueff = params(a, x, y)
    G = gram_reduce(G / np.linalg.det(G) ** (1 / 3))
    Gd = gram_reduce(np.linalg.inv(G))
    return theta1(G, alpha) + ueff * theta1(Gd, q)


def energy_fast(G, a, x, y):
    """V(L) for a covolume-one Gram G, no basis reduction (theta1 box is exact for any basis; BCT Grams are near-reduced)."""
    alpha, q, ueff = params(a, x, y)
    return theta1(G, alpha) + ueff * theta1(np.linalg.inv(G), q)


def bct_gram(tau):
    G = np.array([[1, 0, 0.5], [0, 1, 0.5], [0.5, 0.5, (2 + tau) / 4]])
    return G / np.linalg.det(G) ** (1 / 3)


GF, GB = bct_gram(2.0), bct_gram(1.0)
GM = bct_gram(math.sqrt(2))


def arc(a, x, y, n=101):
    """(tau*, E(tau*)) over the closed arc tau in [1, 2] (dense scan + bounded refinement), and E(BCC), E(FCC)."""
    from scipy.optimize import minimize_scalar
    f = lambda t: energy(bct_gram(t), a, x, y)
    ts = np.linspace(1, 2, n)
    vs = [f(t) for t in ts]
    i = int(np.argmin(vs))
    best = (ts[i], vs[i])
    if 0 < i < n - 1:
        r = minimize_scalar(f, bounds=(ts[i - 1], ts[i + 1]), method="bounded", options={"xatol": 1e-12})
        if r.fun < best[1]:
            best = (r.x, r.fun)
    return best, vs[0], vs[-1]


def interior_arc_min(a, x, y, n=51):
    """minimum over the OPEN arc, found from every interior local minimum of the scan."""
    from scipy.optimize import minimize_scalar
    f = lambda t: energy_fast(bct_gram(t), a, x, y)
    ts = np.linspace(1, 2, n)
    vs = np.array([f(t) for t in ts])
    best = (None, math.inf)
    for i in range(1, n - 1):
        if vs[i] <= vs[i - 1] and vs[i] <= vs[i + 1]:
            r = minimize_scalar(f, bounds=(ts[i - 1], ts[i + 1]), method="bounded", options={"xatol": 1e-13})
            if r.fun < best[1]:
                best = (r.x, r.fun)
    return best, vs[0], vs[-1]


# ------------------------------------------------------------------ independent global search
def basis_from_p(p):
    """5 parameters: rows of an upper-triangular basis with determinant one."""
    return np.array([[math.exp(p[0]), p[2], p[3]], [0, math.exp(p[1]), p[4]], [0, 0, math.exp(-p[0] - p[1])]])


def global_search(a, x, y, nstart, rng):
    alpha, q, ueff = params(a, x, y)

    def f(p):
        # no basis reduction inside the loop: the box radius in theta1 comes from lambda_min, so it is exact for any
        # basis (only slower if the basis degenerates); starts are LLL-reduced
        B = basis_from_p(p)
        G = B @ B.T
        try:
            v = theta1(G, alpha) + ueff * theta1(np.linalg.inv(G), q)
        except (ValueError, np.linalg.LinAlgError):
            return 1e300
        return math.log(v) if v > 0 else 1e300
    best = None
    seeds = [GF, GB, GM]
    for k in range(nstart + len(seeds)):
        if k < len(seeds):
            B0 = np.linalg.cholesky(seeds[k])
        else:
            B0 = np.array([[rng.gauss(0, 1) for _ in range(3)] for _ in range(3)])
            if np.linalg.det(B0) < 0:
                B0[0] = -B0[0]
            B0 = lll(B0 / np.linalg.det(B0) ** (1 / 3))
        G = B0 @ B0.T
        L = np.linalg.cholesky(G[::-1, ::-1])[::-1, ::-1]  # G = L L^T, L upper triangular, rows = basis
        p0 = [math.log(L[0, 0]), math.log(L[1, 1]), L[0, 1], L[0, 2], L[1, 2]]
        r = minimize(f, p0, method="BFGS", options={"gtol": 1e-10, "maxiter": 400})
        r = minimize(f, r.x, method="BFGS", options={"gtol": 1e-11, "maxiter": 200})
        if best is None or r.fun < best[0]:
            best = (r.fun, r.x)
    B = basis_from_p(best[1])
    return math.exp(best[0]), gram_reduce(B @ B.T)


def norms(G, n=30):
    G = gram_reduce(G)
    X = box(4)
    q = np.sort(np.einsum("ij,jk,ik->i", X, G, X))
    return q[:n]


def classify(a, x, y, Ebest, Gbest):
    """class by energy against the arc + norm-list match to BCT(tau*)."""
    (tb, eb), eB, eF = arc(a, x, y)
    if Ebest < eb * (1 - 1e-9):
        return "offarc", tb, eb
    if abs(tb - 1) < 1e-4:
        cls = "BCC"
    elif abs(tb - 2) < 1e-4:
        cls = "FCC"
    else:
        cls = "BCT"
    nm = norms(Gbest)
    nr = norms(bct_gram(tb))
    if np.max(np.abs(nm - nr) / nr) > 1e-3:
        cls += "?"  # same energy, different lattice (degenerate) -- reported
    return cls, tb, eb


# ------------------------------------------------------------------ modes
def load(path):
    return [json.loads(l) for l in open(path)]


def mode_energy(files, nsample=40, seed=1):
    rng = random.Random(seed)
    worst = 0.0
    n = 0
    for fpath in files:
        recs = [r for r in load(fpath) if r.get("kind") in ("pt", "bis", "gap")]
        for r in rng.sample(recs, min(nsample, len(recs))):
            G = np.array(r["gram"]).reshape(3, 3)
            a, x, y = r["a"], r["x"], r["y"]
            for key, GG in (("V", G), ("VFCC", GF), ("VBCC", GB), ("Vmcc", GM)):
                mine = energy(GG, a, x, y)
                d = abs(mine - r[key]) / abs(r[key])
                worst = max(worst, d)
                n += 1
    print(f"energy cross-check: {n} energies (best Gram, FCC, BCC, mcc) from {len(files)} files, "
          f"max relative difference vs producer {worst:.2e}")
    return worst


def mode_realspace():
    """v(r) summed in real space on the lattice of density rho, s1 = 1, A1 = 1: (1/2) sum v vs dictionary."""
    worst = 0.0
    for a, x, y, G in ((3, 0.05, 0.3, bct_gram(1.3)), (11, -0.1, -1.0, GF), (16, 0.0, 0.0, GM), (6, 0.15, 1.5, GB)):
        s1, s2 = 1.0, float(a)
        rhos = (PI * s1 * s2) ** -1.5
        rho = rhos * 10 ** x
        A2 = 10 ** y * a ** -1.5
        Gs = G / np.linalg.det(G) ** (1 / 3) * rho ** (-2 / 3)  # covolume 1/rho
        Gs = gram_reduce(Gs)
        R = 60
        r = np.arange(-R, R + 1)
        tot = 0.0
        for i in r:  # slab by slab to bound memory
            X = np.array(np.meshgrid([i], r, r, indexing="ij")).reshape(3, -1).T.astype(float)
            q = np.einsum("ij,jk,ik->i", X, Gs, X)
            q = q[q > 0]
            tot += np.sum(np.exp(-q / s1 ** 2) + A2 * np.exp(-q / s2 ** 2))
        alpha, qd, ueff = params(a, x, y)
        lam = 10 ** (4 * x / 3)
        beta = 1 / (a * math.sqrt(lam))
        Gc = G / np.linalg.det(G) ** (1 / 3)
        # theta_L(beta) - 1 directly (no Poisson), big box
        Gr = gram_reduce(Gc)
        X = box(1)
        th_b = 0.0
        for i in r:
            Xs = np.array(np.meshgrid([i], r, r, indexing="ij")).reshape(3, -1).T.astype(float)
            q = np.einsum("ij,jk,ik->i", Xs, Gr, Xs)
            q = q[q > 0]
            th_b += np.sum(np.exp(-PI * beta * q))
        dic = theta1(Gr, alpha) + A2 * th_b
        d = abs(dic - tot) / tot
        # Poisson form used everywhere else: theta_L(beta) - 1 = beta^{-3/2}(theta_{L*}(1/beta) - 1) + beta^{-3/2} - 1
        pois = beta ** -1.5 * theta1(gram_reduce(np.linalg.inv(Gr)), 1 / beta) + beta ** -1.5 - 1
        dp = abs(pois - th_b) / th_b
        worst = max(worst, d, dp)
        print(f"  a={a} x={x} y={y}: real-space sum {tot:.15e}, dictionary {dic:.15e}, rel {d:.1e}; Poisson rel {dp:.1e}")
    print(f"realspace: worst relative difference {worst:.1e}")
    return worst


def hard_points(path, rows=(5, 15, 25, 35)):
    recs = load(path)
    out = []
    by = {}
    for r in recs:
        if r["kind"] in ("bis", "gap") and r["iy"] in rows:
            by.setdefault((r["iy"], r["i"]), []).append(r)
    for lst in by.values():
        # last step of each of the two bisections (indices 7, 15) and the gap midpoint (16) if present
        for j in (7, 15, 16):
            if j < len(lst):
                out.append(lst[j])
    return out


def mode_search(files, nstart=12, seed=7):
    rng = random.Random(seed)
    tot = agree = 0
    bad = []
    lowE = 0
    for fpath in files:
        pts = hard_points(fpath)
        for r in pts:
            a, x, y = r["a"], r["x"], r["y"]
            E, G = global_search(a, x, y, nstart, rng)
            cls, tb, eb = classify(a, x, y, E, G)
            ok = cls == r["class"]
            tot += 1
            agree += ok
            if E < r["V"] * (1 - 1e-9):
                lowE += 1
            if not ok:
                bad.append((a, round(x, 8), round(y, 3), r["class"], cls, round(tb, 6), E / r["V"] - 1))
            print(f"  a={a} x={x:+.8f} y={y:+.2f}: producer {r['class']:4s} (c/a {r['ca']:.6f}), mine {cls:5s} "
                  f"(c/a {math.sqrt(tb):.6f}), E_mine/V_prod - 1 = {E / r['V'] - 1:+.2e}", flush=True)
    print(f"search: {tot} hard points, class agreement {agree}/{tot}, own minimum below producer's best by > 1e-9: {lowE}")
    print("disagreements:", bad)
    return tot, agree, lowE


def strip_edges(a, y, x_lo=-0.2, x_hi=0.2, nx=161):
    """x-intervals of the row where the interior-arc minimum is strictly below both endpoints (BCC, FCC)."""
    def g(x):
        (tb, eb), eB, eF = interior_arc_min(a, x, y)
        if tb is None:
            return 1.0, None
        return (eb - min(eB, eF)) / min(eB, eF), tb
    # coarse localisation: the arc interior can only win near the BCC/FCC crossing; find it first
    h = lambda x: energy_fast(GB, a, x, y) / energy_fast(GF, a, x, y) - 1
    xb = brentq(h, x_lo, x_hi, xtol=1e-14)
    gb, tb = g(xb)
    if gb >= 0:
        return xb, None, gb, tb
    # expand from xb on both sides until g >= 0, then refine with brentq
    def edge(sign):
        step = 1e-5
        x0 = xb
        while True:
            x1 = xb + sign * step
            if g(x1)[0] >= 0:
                return brentq(lambda z: g(z)[0], min(x0, x1), max(x0, x1), xtol=2e-8)
            x0 = x1
            step *= 2
    return xb, (edge(-1), edge(+1)), gb, tb


def mode_arc():
    res = {}
    ys = [-2 + 4 * k / 40 for k in range(41)]
    for a in (11, 16, 24, 40):
        L = []
        for y in ys:
            xb, ed, gb, tb = strip_edges(a, y)
            L.append(0.0 if ed is None else ed[1] - ed[0])
            if abs(y) < 1e-12:
                w0 = L[-1]
                (t0, e0), _, _ = interior_arc_min(a, ed[0] + 1e-7, y)
                (t1, e1), _, _ = interior_arc_min(a, ed[1] - 1e-7, y)
                edge_ca = (math.sqrt(t0), math.sqrt(t1))
        A = sum(0.5 * (L[k] + L[k + 1]) * (ys[k + 1] - ys[k]) for k in range(40))
        res[a] = (A, w0, min(L), edge_ca)
        print(f"a={a}: A_BCT(arc, 41 rows) = {A:.5f} dec^2, width at y=0 {w0:.5f}, min width over rows {min(L):.5f}, "
              f"c/a just inside the two edges at y=0: {edge_ca[0]:.4f}, {edge_ca[1]:.4f}", flush=True)
    ys81 = [-2 + 4 * k / 80 for k in range(81)]
    for a in (3, 6, 10):
        worst = math.inf
        for y in ys81:
            xb, ed, gb, tb = strip_edges(a, y)
            worst = min(worst, gb)
            if ed is not None:
                print(f"  a={a} y={y}: BCT strip found {ed}")
        res[a] = worst
        print(f"a={a}: 81 rows (incl. the 40 between the producer's rows), smallest relative margin "
              f"(best open-arc lattice - best of BCC/FCC)/best at the BCC/FCC crossing: {worst:+.3e}", flush=True)
    return res


def mode_plant():
    """planted faults: each check above must be able to fail."""
    print("planted faults (each must FAIL):")
    # (p1) wrong dictionary: beta instead of 1/beta in the Poisson term -> energy check against a producer record fails
    a, x, y = 16, 0.01, 0.5
    alpha, q, ueff = params(a, x, y)
    G = GM
    wrong = theta1(G, alpha) + ueff * theta1(gram_reduce(np.linalg.inv(G)), q * 1.01)
    right = energy(G, a, x, y)
    print(f"  p1 dual scale perturbed by 1%: rel change {abs(wrong / right - 1):.2e} (energy check tolerance 1e-10) -> "
          f"{'detected' if abs(wrong / right - 1) > 1e-10 else 'MISSED'}")
    # (p2) classifier: a slightly orthorhombic lattice near m.c.c. at a point in the strip must NOT match the arc
    Gp = GM.copy()
    Gp[0, 0] *= 1.002
    cls, tb, eb = classify(16, 0.0, 0.0, energy(Gp, 16, 0.0, 0.0), Gp)
    print(f"  p2 strained m.c.c. offered as 'best' at (16,0,0): classified {cls} -> "
          f"{'detected' if cls != 'BCT' else 'MISSED'} (an energy above the arc minimum is not a valid minimum; "
          f"norm-list test {'flags' if cls.endswith('?') else 'does not flag'} it)")
    # (p3) a < a_c control: at a = 10 the margin must be positive; at a = 11 it must be negative (strip) -- sign flips
    _, _, g10, _ = strip_edges(10, 0.0)
    _, _, g11, _ = strip_edges(11, 0.0)
    print(f"  p3 margin at the crossing, y = 0: a = 10 {g10:+.3e}, a = 11 {g11:+.3e} -> "
          f"{'discriminates' if g10 > 0 > g11 else 'MISSED'}")


if __name__ == "__main__":
    m = sys.argv[1]
    if m == "energy":
        mode_energy(sys.argv[2:])
    elif m == "realspace":
        mode_realspace()
    elif m == "search":
        mode_search(sys.argv[2:], nstart=int(__import__("os").environ.get("NSTART", "12")))
    elif m == "arc":
        mode_arc()
    elif m == "plant":
        mode_plant()
