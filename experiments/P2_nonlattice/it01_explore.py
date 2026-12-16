"""P2 it01 (float exploration, tier X, sizing only): for m.c.c. at a,
(1) Psi(q_hat, w) of the region-B lower bound, in units of e^{-pi a N}, minimised over a fine grid, for several r0;
    sanity: Psi <= exact w^T R(q) w / |q|^2 at |q| = r0 (the bound must be below the truth);
(2) region A: on a grid of the reciprocal cell, the best triple bound log10( 4 pi^2 lam_triple / eps ) as a function of
    the distance of q to the dual lattice -> smallest distance where the bound is > 0.
Usage: python it01_explore.py a"""
import sys, itertools, math
import numpy as np

a = float(sys.argv[1]) if len(sys.argv) > 1 else 16.0
A4 = 2 ** 0.25; S2 = 2 ** 0.5
B = np.array([[A4, 0, 0], [0, A4, 0], [A4 / 2, A4 / 2, S2 / 2]])
BS = np.linalg.inv(B).T
N = (1 + S2) / 2
R2 = 6.0

def pts(M, box=6):
    out = []
    for n in itertools.product(range(-box, box + 1), repeat=3):
        if any(n):
            x = np.array(n) @ M
            if x @ x < R2:
                out.append(x)
    return np.array(out)

L = pts(B); X = pts(BS)
wl = np.exp(-np.pi * a * (np.einsum('ij,ij->i', L, L) - N))   # scaled weights e^{-pi a (|l|^2 - N)}
wx = np.exp(-np.pi * a * (np.einsum('ij,ij->i', X, X) - N))
print("min |l|^2", min(np.einsum('ij,ij->i', L, L)), "min |xi|^2", min(np.einsum('ij,ij->i', X, X)))

def psi(qh, w, r0):
    xw = X @ w; xq = X @ qh; lw = L @ w; lq = L @ qh
    dual = 4 * np.pi ** 2 * np.sum(wx * xw ** 2 * (2 * np.pi ** 2 * a ** 2 * np.exp(-np.pi * a * r0 ** 2) * xq ** 2 - np.pi * a))
    pos = 4 * np.pi ** 2 * lq ** 2 * np.maximum(0.0, 0.5 - 4 * np.pi ** 2 * r0 ** 2 * lq ** 2 / 24)
    narrow = np.sum(wl * (4 * np.pi ** 2 * a ** 2 * lw ** 2 * pos - 4 * np.pi ** 3 * a * lq ** 2))
    return dual + narrow

def exactR(q, w):
    r2 = q @ q; c = math.exp(-np.pi * a * r2)
    s = 2 * np.pi * a * (X @ q)
    xw = X @ w
    dual = 4 * np.pi ** 2 * np.sum(wx * xw ** 2 * (c * np.cosh(s) - 1))
    lq = L @ q; lw = L @ w
    narrow = np.sum(wl * (1 - np.cos(2 * np.pi * lq)) * (4 * np.pi ** 2 * a ** 2 * lw ** 2 - 2 * np.pi * a))
    return dual + narrow

def frame(th, ph):
    qh = np.array([math.sin(th) * math.cos(ph), math.sin(th) * math.sin(ph), math.cos(th)])
    e1 = np.array([math.cos(th) * math.cos(ph), math.cos(th) * math.sin(ph), -math.sin(th)])
    e2 = np.array([-math.sin(ph), math.cos(ph), 0.0])
    return qh, e1, e2

nth, nph, nps = 60, 120, 36
for r0 in (0.05, 0.1, 0.15, 0.2, 0.25, 0.3):
    best = (1e300, None); viol = 0; ratio_min = 1e300
    for i in range(nth):
        th = math.pi * (i + 0.5) / nth
        for j in range(nph):
            ph = 2 * math.pi * j / nph
            qh, e1, e2 = frame(th, ph)
            for k in range(nps):
                ps = math.pi * k / nps
                w = math.cos(ps) * e1 + math.sin(ps) * e2
                v = psi(qh, w, r0)
                if v < best[0]:
                    best = (v, (th, ph, ps))
                if k % 6 == 0 and j % 6 == 0:
                    ex = exactR(r0 * qh, w) / r0 ** 2
                    if v > ex + 1e-9 * abs(ex):
                        viol += 1
                    ratio_min = min(ratio_min, ex)
    print(f"r0={r0}: min Psi (units e^-piaN) = {best[0]:.6g} at {tuple(round(x, 3) for x in best[1])}; "
          f"bound violations vs exact = {viol}; min exact w^TRw/r0^2 sampled = {ratio_min:.6g}", flush=True)

# region A
th1 = np.sum(np.exp(-np.pi * a * np.einsum('ij,ij->i', L, L)))
trS0 = np.sum(np.einsum('ij,ij->i', X, X) * np.exp(-np.pi * a * np.einsum('ij,ij->i', X, X)))
eps = 4 * np.pi * a * th1 + 4 * np.pi ** 2 * trS0
print("eps / e^{-pi a N} =", eps / math.exp(-np.pi * a * N))
Xall = np.vstack([np.zeros(3), X])
n = 24
rows = []
for t in itertools.product(range(n + 1), repeat=3):
    q = (np.array(t) / n) @ BS
    d2 = np.min(np.einsum('ij,ij->i', Xall - q, Xall - q))
    if d2 < 1e-12:
        continue
    Y = Xall - q; yy = np.einsum('ij,ij->i', Y, Y)
    idx = np.argsort(yy)[:10]
    best = -1e300
    for c3 in itertools.combinations(idx, 3):
        Yt = Y[list(c3)]
        det = np.linalg.det(Yt); s = sum(yy[list(c3)])
        if det == 0:
            continue
        val = -np.pi * a * max(yy[list(c3)]) + math.log(4 * det ** 2 / s ** 2) + math.log(4 * np.pi ** 2 / eps)
        best = max(best, val)
    rows.append((math.sqrt(d2), best / math.log(10)))
rows.sort()
fail = [r for r in rows if r[1] <= 0]
print("region A: grid points", len(rows), "; failing", len(fail), "; largest failing distance",
      max((r[0] for r in fail), default=0), "; min log10 margin at distance >= 0.15:",
      min(r[1] for r in rows if r[0] >= 0.15), "; >= 0.2:", min(r[1] for r in rows if r[0] >= 0.2))
