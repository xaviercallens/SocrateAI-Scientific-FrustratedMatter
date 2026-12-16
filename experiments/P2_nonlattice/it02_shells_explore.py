"""P2 it02 (float exploration, tier X, sizing only): shell lower bound for region B on r in [r1, r2]:
LB = sum_xi 4pi^2 e^{-pi a|xi|^2} (xi.w)^2 (e^{-pi a r2^2} cosh(2 pi a r1 xi.qh) - 1)
   + sum_l e^{-pi a|l|^2} [4pi^2 a^2 (l.w)^2 m_l - 2 pi a M_l]
(m_l lower and M_l upper bound of 1 - cos(2 pi r qh.l) on the shell), units e^{-pi a N}; min over an angle grid.
Also region A margin (best triple, log10) versus distance to the dual lattice on a finer grid.
Usage: python it02_shells_explore.py a"""
import sys, itertools, math
import numpy as np
a = float(sys.argv[1]) if len(sys.argv) > 1 else 16.0
A4 = 2 ** 0.25; S2 = 2 ** 0.5
B = np.array([[A4, 0, 0], [0, A4, 0], [A4 / 2, A4 / 2, S2 / 2]])
BS = np.linalg.inv(B).T
N = (1 + S2) / 2; R2 = 6.0
def pts(M, box=6):
    out = []
    for n in itertools.product(range(-box, box + 1), repeat=3):
        if any(n):
            x = np.array(n) @ M
            if x @ x < R2: out.append(x)
    return np.array(out)
L = pts(B); X = pts(BS)
wl = np.exp(-np.pi * a * (np.einsum('ij,ij->i', L, L) - N)); wx = np.exp(-np.pi * a * (np.einsum('ij,ij->i', X, X) - N))

def lb(qh, w, r1, r2):
    xw = X @ w; xq = X @ qh; lw = L @ w; lq = L @ qh
    dual = 4 * np.pi ** 2 * np.sum(wx * xw ** 2 * (math.exp(-np.pi * a * r2 ** 2) * np.cosh(2 * np.pi * a * r1 * xq) - 1))
    x1 = 2 * np.pi * r1 * lq; x2 = 2 * np.pi * r2 * lq
    m = np.where(x2 ** 2 <= 6, x1 ** 2 / 2 - x1 ** 4 / 24, 0.0)
    M = np.minimum(2.0, x2 ** 2 / 2)
    narrow = np.sum(wl * (4 * np.pi ** 2 * a ** 2 * lw ** 2 * m - 2 * np.pi * a * M))
    return dual + narrow

def frame(th, ph):
    qh = np.array([math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)])
    e1 = np.array([math.cos(th) * math.cos(ph), math.cos(th) * math.sin(ph), -math.sin(th)])
    e2 = np.array([-math.sin(ph), math.cos(ph), 0.0])
    return qh, e1, e2
grid = []
for i in range(40):
    th = math.pi * (i + 0.5) / 40
    for j in range(80):
        qh, e1, e2 = frame(th, 2 * math.pi * j / 80)
        for k in range(24):
            ps = math.pi * k / 24
            grid.append((qh, math.cos(ps) * e1 + math.sin(ps) * e2))
for (r1, r2) in [(0.1, 0.12), (0.12, 0.14), (0.14, 0.16), (0.16, 0.18), (0.18, 0.2), (0.2, 0.22), (0.22, 0.24),
                 (0.24, 0.26), (0.26, 0.28), (0.28, 0.3), (0.3, 0.32), (0.1, 0.15), (0.15, 0.2), (0.2, 0.25), (0.25, 0.3)]:
    v = min(lb(qh, w, r1, r2) for qh, w in grid)
    print(f"shell [{r1}, {r2}]: min LB (units e^-piaN) = {v:.5g}", flush=True)

th1 = np.sum(np.exp(-np.pi * a * np.einsum('ij,ij->i', L, L)))
trS0 = np.sum(np.einsum('ij,ij->i', X, X) * np.exp(-np.pi * a * np.einsum('ij,ij->i', X, X)))
eps = 4 * np.pi * a * th1 + 4 * np.pi ** 2 * trS0
Xall = np.vstack([np.zeros(3), X])
n = 40; rows = []
for t in itertools.product(range(n // 2 + 1), repeat=3):   # one octant of t-space suffices for sizing (D(q) = D(-q))
    q = (np.array(t) / n) @ BS
    Y = Xall - q; yy = np.einsum('ij,ij->i', Y, Y)
    d2 = yy.min()
    if d2 < 0.01: continue
    idx = np.argsort(yy)[:10]; best = -1e300
    for c3 in itertools.combinations(idx, 3):
        c3 = list(c3); det = np.linalg.det(Y[c3])
        if det == 0: continue
        best = max(best, -np.pi * a * yy[c3].max() + math.log(4 * det ** 2 / yy[c3].sum() ** 2) + math.log(4 * np.pi ** 2 / eps))
    rows.append((math.sqrt(d2), best / math.log(10)))
for d in (0.2, 0.22, 0.24, 0.25, 0.26, 0.28, 0.3):
    sel = [r[1] for r in rows if r[0] >= d]
    print(f"region A, distance >= {d}: min log10 margin = {min(sel):.3f} over {len(sel)} grid points")
