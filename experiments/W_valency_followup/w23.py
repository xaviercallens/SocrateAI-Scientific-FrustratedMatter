#!/usr/bin/env python3
"""Track W, leads W2 and W3 (PREREG.md). Screened sums for lattices with a basis; ligand-budget grid search.
Written with AI assistance. Usage: w23.py"""
import math, itertools, numpy as np
F = lambda *a: np.array(a, dtype=float)
def structure(name, c_over_a=1.08, u=1 / 12):
    """returns (cell matrix rows, list of (frac position, charge))"""
    I = np.eye(3)
    if name == "cscl": return I, [(F(0, 0, 0), 1), (F(.5, .5, .5), -1)]
    if name == "nacl":
        fcc = [F(0, 0, 0), F(0, .5, .5), F(.5, 0, .5), F(.5, .5, 0)]
        return I, [(p, 1) for p in fcc] + [((p + F(.5, .5, .5)) % 1, -1) for p in fcc]
    if name == "zns":
        fcc = [F(0, 0, 0), F(0, .5, .5), F(.5, 0, .5), F(.5, .5, 0)]
        return I, [(p, 1) for p in fcc] + [((p + F(.25, .25, .25)) % 1, -1) for p in fcc]
    if name == "caf2":
        fcc = [F(0, 0, 0), F(0, .5, .5), F(.5, 0, .5), F(.5, .5, 0)]
        return I, [(p, 1) for p in fcc] + [((p + s) % 1, -1) for p in fcc for s in (F(.25, .25, .25), F(.75, .75, .75))]
    if name == "alb2":
        cell = np.array([[1, 0, 0], [.5, math.sqrt(3) / 2, 0], [0, 0, c_over_a]])
        return cell, [(F(0, 0, 0), 1), (F(1 / 3, 1 / 3, .5), -1), (F(2 / 3, 2 / 3, .5), -1)]
    if name == "th3p4":
        a12 = [F(3 / 8, 0, 1 / 4), F(1 / 8, 0, 3 / 4), F(1 / 4, 3 / 8, 0), F(3 / 4, 1 / 8, 0), F(0, 1 / 4, 3 / 8), F(0, 3 / 4, 1 / 8)]
        x = u
        c16 = [F(x, x, x), F(-x + .5, -x, x + .5), F(-x, x + .5, -x + .5), F(x + .5, -x + .5, -x),
               F(x + .25, x + .25, x + .25), F(-x + .25, -x + .75, x + .75), F(x + .75, -x + .25, -x + .75), F(-x + .75, x + .75, -x + .25)]
        bc = F(.5, .5, .5)
        return I, [(q % 1, 1) for p in a12 for q in (p, p + bc)] + [(q % 1, -1) for p in c16 for q in (p, p + bc)]
    raise ValueError(name)
def analyse(name, xs, **kw):
    cell, sites = structure(name, **kw); pos = np.array([p @ cell for p, _ in sites]); q = np.array([c for _, c in sites])
    # contact distance: nearest opposite neighbours
    rng = range(-1, 2); sh = np.array([F(i, j, k) @ cell for i in rng for j in rng for k in rng])
    dmin = min(np.linalg.norm(pos[j] + s - pos[i]) for i in range(len(q)) for j in range(len(q)) if q[i] * q[j] < 0 for s in sh)
    vol = abs(np.linalg.det(cell)); Rmax = 9.0 * dmin
    n = [int(Rmax / np.linalg.norm(np.cross(cell[(i + 1) % 3], cell[(i + 2) % 3])) * np.linalg.norm(cell[i]) / np.linalg.norm(cell[i]) * 1) + 0 for i in range(3)]
    n = [int(math.ceil(Rmax * np.linalg.norm(np.cross(cell[(i + 1) % 3], cell[(i + 2) % 3])) / vol)) + 1 for i in range(3)]
    T = np.array([F(i, j, k) @ cell for i in range(-n[0], n[0] + 1) for j in range(-n[1], n[1] + 1) for k in range(-n[2], n[2] + 1)])
    out = {x: [0.0, 0.0] for x in xs}; Z = []; nlike_close = []
    for i in range(len(q)):
        zi = 0; lc = 0
        for j in range(len(q)):
            r = np.linalg.norm(pos[j] + T - pos[i], axis=1) / dmin; m = (r > 1e-9) & (r <= 9.0); r = r[m]
            if q[i] * q[j] < 0: zi += int(np.sum(r < 1 + 1e-6))
            else: lc += int(np.sum(r < 1 - 1e-6))
            for x in xs:
                s = float(np.sum(np.exp(-x * r) / r)); out[x][0 if q[i] * q[j] < 0 else 1] += s
        Z.append(zi); nlike_close.append(lc)
    N = len(q); res = {x: (0.5 * (-out[x][0] + out[x][1]) / N, 0.5 * out[x][1] / N) for x in xs}   # (energy, like part) per particle
    zp = sorted(set(Z[i] for i in range(N) if q[i] > 0)); zm = sorted(set(Z[i] for i in range(N) if q[i] < 0))
    return dict(name=name, N=N, npos=int(np.sum(q > 0)), nneg=int(np.sum(q < 0)), Zpos=zp, Zneg=zm, Z=Z, like_closer=max(nlike_close), E=res)
XS = (6.0, 8.0, 10.0, 12.0, 14.0, 16.0); fails = []
def check(name, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)
    if not ok: fails.append(name)
A = {k: analyse(k, XS) for k in ("cscl", "nacl", "zns", "th3p4", "caf2")}
for ca in (1.08, 1.0, 0.9): A[f"alb2 c/a={ca}"] = analyse("alb2", XS, c_over_a=ca)
print("== controls ==")
check("generic code against track V at x = 12", abs(A["nacl"]["E"][12.0][0] / -1.825387e-05 - 1) < 1e-6 and abs(A["cscl"]["E"][12.0][0] / -2.207212e-05 - 1) < 1e-6 and abs(A["zns"]["E"][12.0][0] / -1.227741e-05 - 1) < 1e-6,
      f"NaCl {A['nacl']['E'][12.0][0]:.6e}, CsCl {A['cscl']['E'][12.0][0]:.6e}, ZnS {A['zns']['E'][12.0][0]:.6e}")
t = A["th3p4"]; check("Th3P4 coordinates", t["npos"] == 12 and t["nneg"] == 16 and t["Zpos"] == [8] and t["Zneg"] == [6], f"{t['npos']} Th with Z in {t['Zpos']}, {t['nneg']} P with Z in {t['Zneg']}")
c = A["caf2"]; check("fluorite coordination 8:4", c["Zpos"] == [8] and c["Zneg"] == [4], f"{c['Zpos']}:{c['Zneg']}")
for k in A:
    if k.startswith("alb2"): check(f"{k} coordination 12:6", A[k]["Zpos"] == [12] and A[k]["Zneg"] == [6], f"{A[k]['Zpos']}:{A[k]['Zneg']}; like neighbours closer than contact: {A[k]['like_closer']}")
tm = analyse("th3p4", (12.0,), u=0.10); check("mutant: Th3P4 with u = 0.10 loses the 8:6 coordination", not (tm["Zpos"] == [8] and tm["Zneg"] == [6]), f"Z {tm['Zpos']}:{tm['Zneg']}")
print("\n== W2: energy per particle at equal contact ==")
print("x      " + "  ".join(f"{k:>16s}" for k in A))
for x in XS: print(f"{x:<6g} " + "  ".join(f"{A[k]['E'][x][0]:+16.6e}" for k in A))
if "Th3P4 coordinates" not in fails:
    print("W2-a (CsCl < Th3P4 < NaCl at every x):", "held" if all(A["cscl"]["E"][x][0] < A["th3p4"]["E"][x][0] < A["nacl"]["E"][x][0] for x in XS) else "refuted")
for k in A:
    if k.startswith("alb2"): print(f"W2-b with {k} (CaF2 < AlB2 at every x):", "held" if all(A["caf2"]["E"][x][0] < A[k]["E"][x][0] for x in XS) else "refuted at x = " + str([x for x in XS if not A["caf2"]["E"][x][0] < A[k]["E"][x][0]]))
print("\n== W3: ligand-budget model ==")
LATS = ("cscl", "th3p4", "nacl", "zns"); OBS = ("cscl", "th3p4", "nacl")
def winner(f, lam, rho, x):
    best = None
    for k in LATS:
        e = -float(np.mean([min(1.0, z * lam * f) for z in A[k]["Z"]])) + rho * A[k]["E"][x][1]
        if best is None or e < best[0] - 1e-12: best = (e, k)
    return best[1]
lams = [0.5 + 0.01 * i for i in range(101)]; rhos = [0.0] + [10 ** (-3 + 0.01 * i) for i in range(int(round((math.log10(50) + 3) / 0.01)) + 1)]
for label, fs in (("measured f = 0.11, 0.17, 0.21", (0.11, 0.17, 0.21)), ("variant f = 1/8, 1/7, 1/6", (1 / 8, 1 / 7, 1 / 6))):
    for x in (12.0, 8.0, 16.0):
        like = {k: A[k]["E"][x][1] for k in LATS}
        hits = [(l, r) for l in lams for r in rhos if tuple(winner(f, l, r, x) for f in fs) == OBS]
        seqs = {}
        for l in lams:
            for r in rhos[::20]:
                s = tuple(winner(f, l, r, x) for f in fs); seqs[s] = seqs.get(s, 0) + 1
        top = sorted(seqs.items(), key=lambda t: -t[1])[:4]
        print(f"{label}, x = {x:g}: pairs reproducing (CsCl, Th3P4, NaCl): {len(hits)} of {len(lams) * len(rhos)}" + (f"; lambda in [{min(h[0] for h in hits):.2f}, {max(h[0] for h in hits):.2f}], rho in [{min(h[1] for h in hits):.3g}, {max(h[1] for h in hits):.3g}]" if hits else "") + f" | like parts: " + ", ".join(f"{k} {like[k]:.3e}" for k in LATS))
        print("      most frequent sequences on a coarse grid:", "; ".join("-".join(s) + f" ({n})" for s, n in top))
print("\nfailed checks:", fails if fails else "none")
