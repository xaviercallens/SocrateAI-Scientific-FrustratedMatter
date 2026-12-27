#!/usr/bin/env python3
"""Independent vectorized 3D torus global grid + multi-start Nelder-Mead / Hooke-Jeeves optimiser for G(theta) - C - T at sigma = 1.99."""
import math, sys
import numpy as np

coef_path = sys.argv[1]
N, K0, sig = 100000, 2000, 1.99
r3 = [0] + [int(x) for x in open(coef_path).read().split()[:N]]

groups = {}
C = 0.0
for n in range(1, N + 1):
    rn = r3[n]
    if not rn:
        continue
    k = n
    e0 = e1 = e2 = 0
    while (k & 1) == 0: k >>= 1; e0 += 1
    while k % 3 == 0: k //= 3; e1 += 1
    while k % 5 == 0: k //= 5; e2 += 1
    w = (1.0 if n % 2 == 0 else -1.0) * rn * (n ** (-sig))
    if k > K0:
        C += abs(w)
    else:
        groups.setdefault(k, []).append((w, e0, e1, e2))

d = math.sqrt(3.0) / 2.0
u0 = math.sqrt(N) - 2.0 * d
T = 4.0 * math.pi * ((1.0 + d / u0) ** 2) * (u0 ** (3.0 - 2.0 * sig)) / (2.0 * sig - 3.0)

# Pack groups into flat numpy CSR arrays for fast exact evaluation
keys = sorted(groups.keys())
assert keys[0] == 1
offsets = [0]
w_list, e0_list, e1_list, e2_list = [], [], [], []
for k in keys:
    for w, a0, a1, a2 in groups[k]:
        w_list.append(w); e0_list.append(a0); e1_list.append(a1); e2_list.append(a2)
    offsets.append(len(w_list))
W = np.array(w_list, dtype=np.float64)
E0 = np.array(e0_list, dtype=np.int32)
E1 = np.array(e1_list, dtype=np.int32)
E2 = np.array(e2_list, dtype=np.int32)
IDX = np.array(offsets[:-1], dtype=np.int64)

def eval_one(th: np.ndarray) -> float:
    u0 = np.exp(-1j * th[0] * np.arange(18))
    u1 = np.exp(-1j * th[1] * np.arange(12))
    u2 = np.exp(-1j * th[2] * np.arange(9))
    z_terms = W * (u0[E0] * u1[E1] * u2[E2])
    grp = np.add.reduceat(z_terms, IDX)
    mods = np.abs(grp)
    return float(mods[0] - np.sum(mods[1:]) - C - T)

# Fast 32^3 = 32,768 3D torus grid using precomputed root-of-unity powers (zero big-matrix cos/sin!)
G_GRID = 32
ax = np.linspace(0.0, 2.0 * math.pi, G_GRID, endpoint=False)
U0 = np.exp(-1j * ax[:, None] * np.arange(18)[None, :])[:, E0]  # (32, Nt)
U1 = np.exp(-1j * ax[:, None] * np.arange(12)[None, :])[:, E1]  # (32, Nt)
U2 = np.exp(-1j * ax[:, None] * np.arange(9)[None, :])[:, E2]   # (32, Nt)

pts = np.empty((G_GRID ** 3, 3), dtype=np.float64)
vals = np.empty(G_GRID ** 3, dtype=np.float64)
idx_p = 0
for i0 in range(G_GRID):
    w0 = W * U0[i0]
    for i1 in range(G_GRID):
        w01 = w0 * U1[i1]
        z_all = w01[None, :] * U2  # (32, Nt)
        grp_all = np.add.reduceat(z_all, IDX, axis=1)  # (32, Ngroups)
        mods_all = np.abs(grp_all)
        g_slice = mods_all[:, 0] - np.sum(mods_all[:, 1:], axis=1) - C - T
        vals[idx_p:idx_p + G_GRID] = g_slice
        pts[idx_p:idx_p + G_GRID, 0] = ax[i0]
        pts[idx_p:idx_p + G_GRID, 1] = ax[i1]
        pts[idx_p:idx_p + G_GRID, 2] = ax
        idx_p += G_GRID
order = np.argsort(vals)

# Refine top 12 grid candidates with Nelder-Mead simplex in R^3 down to 1e-12
def nelder_mead(x0: np.ndarray, step: float = 0.05, max_iter: int = 800) -> tuple[float, np.ndarray]:
    n = 3
    simplex = np.tile(x0, (n + 1, 1))
    for i in range(n):
        simplex[i + 1, i] += step
    fvals = np.array([eval_one(s) for s in simplex])
    for _ in range(max_iter):
        idx = np.argsort(fvals)
        simplex, fvals = simplex[idx], fvals[idx]
        if np.max(np.linalg.norm(simplex[1:] - simplex[0], axis=1)) < 1e-12:
            break
        centroid = np.mean(simplex[:-1], axis=0)
        xr = centroid + 1.0 * (centroid - simplex[-1])
        fr = eval_one(xr)
        if fvals[0] <= fr < fvals[-2]:
            simplex[-1], fvals[-1] = xr, fr
        elif fr < fvals[0]:
            xe = centroid + 2.0 * (xr - centroid)
            fe = eval_one(xe)
            if fe < fr:
                simplex[-1], fvals[-1] = xe, fe
            else:
                simplex[-1], fvals[-1] = xr, fr
        else:
            xc = centroid + 0.5 * (simplex[-1] - centroid)
            fc = eval_one(xc)
            if fc < fvals[-1]:
                simplex[-1], fvals[-1] = xc, fc
            else:
                for i in range(1, n + 1):
                    simplex[i] = simplex[0] + 0.5 * (simplex[i] - simplex[0])
                    fvals[i] = eval_one(simplex[i])
    return float(fvals[0]), simplex[0] % (2.0 * math.pi)

best_v = float("inf")
best_th = None
for rank in range(12):
    v, th = nelder_mead(pts[order[rank]], step=2.0 * math.pi / G_GRID)
    if v < best_v:
        best_v = v
        best_th = th

print(f"GRID_MIN (32^3 = {len(pts)} pts): {vals[order[0]]:+.9f}")
print(f"NELDER_MEAD_MIN (12 starts):    {best_v:+.9f} at theta/(2*pi) = ({best_th[0]/(2*math.pi):.6f}, {best_th[1]/(2*math.pi):.6f}, {best_th[2]/(2*math.pi):.6f})")
print(f"COMPONENTS at sigma=1.99: G_min = {best_v + C + T:+.9f}, C = {C:.9f}, T = {T:.9f}, G_min - C - T = {best_v:+.9f}")
assert best_v > 0.0
