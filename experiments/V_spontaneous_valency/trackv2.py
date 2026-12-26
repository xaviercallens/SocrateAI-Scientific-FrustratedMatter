#!/usr/bin/env python3
"""Track V, second round (PREREG.md + ADDENDUM_2026-12-25.md): screened-Coulomb lattice energies of CsCl, NaCl, ZnS; leads V1, V2, V3.
Written with AI assistance. Usage: trackv.py [half]   (half: radii divided by 2, for the convergence control)"""
import sys, math, numpy as np
HALF = len(sys.argv) > 1 and sys.argv[1] == "half"
def shells(kind, R):
    """signed counts c(n) = sum of q q' over sites with |v|^2 = n (integer coordinates), origin excluded"""
    N = R * R; acc = np.zeros(N + 1, dtype=np.int64); ax = np.arange(-R, R + 1)
    Y, Z = np.meshgrid(ax, ax, indexing="ij"); yz = Y * Y + Z * Z
    for x in range(-R, R + 1):
        n = x * x + yz; m = n <= N
        if kind == "nacl":
            w = 1 - 2 * ((x + Y + Z) & 1)
        elif kind == "cscl":                      # doubled coordinates: all even (like) or all odd (opposite)
            ev = (x % 2 == 0) & (Y % 2 == 0) & (Z % 2 == 0); od = (x % 2 == 1) & (Y % 2 == 1) & (Z % 2 == 1)
            w = ev.astype(np.int64) - od.astype(np.int64)
        else:                                     # zns, quadrupled: fcc (like) and fcc + (1,1,1) (opposite)
            ev = (x % 2 == 0) & (Y % 2 == 0) & (Z % 2 == 0) & ((x + Y + Z) % 4 == 0)
            od = (x % 2 == 1) & (Y % 2 == 1) & (Z % 2 == 1) & ((x + Y + Z - 3) % 4 == 0)
            w = ev.astype(np.int64) - od.astype(np.int64)
        acc += np.bincount(n[m], weights=w[m], minlength=N + 1).astype(np.int64)
    acc[0] = 0; idx = np.nonzero(acc)[0]
    return idx.astype(float), acc[idx].astype(float)
SPEC = {"nacl": (160, 1.0, 1.0), "cscl": (280, math.sqrt(3), 1.2990381), "zns": (280, math.sqrt(3), 0.6495191)}  # R, unit of d, sites per d^3
LAT = {}
for k, (R, u, rho) in SPEC.items():
    if HALF: R //= 2
    n, c = shells(k, R); LAT[k] = (np.sqrt(n) / u, -c if k != "nacl" else c, R / u, rho)   # c>0 means like charges
    # for nacl w = +1 for like (even parity); for cscl/zns w = +1 like as well: undo the sign flip
    if k != "nacl": LAT[k] = (np.sqrt(n) / u, c, R / u, rho)
    r, cc = LAT[k][0], LAT[k][1]; print(f"{k}: {len(r)} shells to r = {R / u:.1f} d; first shells:", [(round(float(a), 4), int(b)) for a, b in zip(r[:4], cc[:4])], flush=True)
def E(k, x, scale=1.0, flip2=False, nshell=None):
    """energy per particle, contact distance = scale (in units of d), x = kappa * d"""
    r, c, Rd, rho = LAT[k]; c = c.copy()
    if flip2: c[1] = -c[1]
    if nshell: r, c = r[:nshell], c[:nshell]
    return 0.5 * math.fsum(c * np.exp(-x * r * scale) / (r * scale))
def tail(k, x):
    r, c, Rd, rho = LAT[k]; return 2 * math.pi * rho * math.exp(-x * Rd) * (Rd / x + 1 / x ** 2)
D = lambda x, **kw: E("nacl", x) - E("cscl", x, **kw)
fails = []
def check(name, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)
    if not ok: fails.append(name)
if HALF:
    for x in (0.3, 1.0, 2.7, 12.0): print(f"half-radius x = {x}: " + " ".join(f"{k} {E(k, x):+.12f}" for k in LAT))
    sys.exit(0)
M = {"cscl": 1.762675, "nacl": 1.747565, "zns": 1.638055}
def cube(kind, x, H=30):
    """K1: plain triple loop, contact distance 1"""
    tot = 0.0
    if kind == "nacl":
        for i in range(-H, H + 1):
            for j in range(-H, H + 1):
                for k in range(-H, H + 1):
                    if i or j or k:
                        r = math.sqrt(i * i + j * j + k * k); tot += (1 if (i + j + k) % 2 == 0 else -1) * math.exp(-x * r) / r
        return 0.5 * tot
    u = math.sqrt(3); G = int(H * u) + 1
    for i in range(-G, G + 1):
        for j in range(-G, G + 1):
            if (i - j) % 2: continue
            for k in range(-G, G + 1):
                if (i - k) % 2 or not (i or j or k): continue
                if kind == "cscl": q = 1 if i % 2 == 0 else -1
                else:
                    if i % 2 == 0:
                        if (i + j + k) % 4: continue
                        q = 1
                    else:
                        if (i + j + k - 3) % 4: continue
                        q = -1
                r = math.sqrt(i * i + j * j + k * k) / u; tot += q * math.exp(-x * r) / r
    return 0.5 * tot
print("\n== controls (addendum) ==")
for k in LAT:
    for x in (1.0, 2.7):
        e, c = E(k, x), cube(k, x); check(f"K1 triple loop, {k}, x = {x}", abs(e - c) < 1e-10, f"{e:+.13f} vs {c:+.13f}")
    e = E(k, 0.3); check(f"K3 small x, {k}", abs(e - (-M[k] / 2 + 0.15)) < 0.03, f"E(0.3) = {e:+.6f}, -M/2 + 0.15 = {-M[k] / 2 + 0.15:+.6f}")
    e = E(k, 12.0); f = E(k, 12.0, nshell=2); check(f"K4 large x, {k}", abs(e / f - 1) < 0.01, f"E(12) = {e:.6e}, first two shells {f:.6e}")
print("\n== V1 ==")
check("mutant: second shell of CsCl with the wrong sign moves D(2.7) by > 0.05", abs(D(2.7, flip2=True) - D(2.7)) > 0.05, f"{D(2.7):+.6f} -> {D(2.7, flip2=True):+.6f}")
if fails: print("STOP"); sys.exit(1)
xs = [0.05 * i for i in range(6, 401)]; ds = [D(x) for x in xs]
ch = [i for i in range(len(xs) - 1) if ds[i] * ds[i + 1] < 0]
def bis(f, a, b):
    fa = f(a)
    for _ in range(80):
        m = (a + b) / 2; fm = f(m)
        if fa * fm <= 0: b = m
        else: a, fa = m, fm
    return (a + b) / 2
roots = [bis(D, xs[i], xs[i + 1]) for i in ch]
print("D(x) = E_NaCl - E_CsCl at equal contact:", " ".join(f"{x:g}: {D(x):+.3e}" for x in (0.3, 0.5, 1, 1.5, 2, 2.7, 3.5, 5, 8, 12, 20)))
print("sign changes of D on [0.3, 20]:", len(roots), "at x =", [round(r, 6) for r in roots])
if roots:
    xm = min(xs, key=D); print(f"most negative D on the grid: {D(xm):+.5e} at x = {xm:g}  (E_NaCl = {E('nacl', xm):+.5f}, E_CsCl = {E('cscl', xm):+.5f})")
ok = len(roots) == 2 and 0 < roots[0] <= 1.5 and 2.5 <= roots[1] <= 6 and ds[0] > 0 and ds[-1] > 0
print("V1-b:", "held" if ok else "refuted")
zl = [x for x in xs if E("zns", x) < min(E("nacl", x), E("cscl", x))]
print("V1-c (ZnS never lowest at equal contact):", "held" if not zl else f"refuted, ZnS lowest at {len(zl)} grid points from x = {zl[0]:g} to {zl[-1]:g}")
for x in (12.0, 2.7):
    for k in ("nacl", "cscl"):
        full, three = E(k, x), E(k, x, nshell=3); print(f"V1-d x = {x}: {k} three shells / full = {three / full:.6f} -> {'within' if abs(three / full - 1) <= 1e-3 else 'NOT within'} 0.1 %")
print("\n== V3 (equal density; x with the NaCl contact distance) ==")
SC = {"cscl": 1.0911236, "nacl": 1.0, "zns": 0.8660254}
exc = []
for x in xs:
    e = {k: E(k, x, scale=SC[k]) for k in LAT}
    if not (e["zns"] < e["nacl"] < e["cscl"]): exc.append((x, e))
for x in (0.3, 0.5, 1, 2, 3, 5, 8, 12, 20):
    e = {k: E(k, x, scale=SC[k]) for k in LAT}; print(f"   x = {x:g}: ZnS {e['zns']:+.5e}  NaCl {e['nacl']:+.5e}  CsCl {e['cscl']:+.5e}")
print("V3-a:", "held" if not exc else f"refuted: {len(exc)} grid points, first at x = {exc[0][0]:g}, last at x = {exc[-1][0]:g}; orders there: " + "; ".join(f"{x:g}: " + " < ".join(sorted(e, key=e.get)) for x, e in (exc[0], exc[len(exc) // 2], exc[-1])))
print("\n== V2 (their SI 7, complete sums) ==")
kTe, lB, Rc, L, sig = 25.69, 0.7135, 8.4, 23.0, 0.7; a = Rc + L; pp, pm = 12.3 / kTe, -14.5 / kTe
def vadg(r):
    h = r - 2 * Rc; out = np.zeros_like(r); m = (h > 0) & (h < 2 * L); u = h[m] / (2 * L)
    out[m] = 16 * math.pi * Rc * L * L * sig ** 1.5 / 35 * (28 * (u ** -0.25 - 1) + 20 / 11 * (1 - u ** 2.75) + 12 * (u - 1)); out[h <= 0] = np.inf
    return out
def kap(c_mM): return math.sqrt(c_mM * 1e-3) / 0.3040
def pair(r, c_mM, s1, s2): k = kap(c_mM); return s1 * s2 * a * a / lB * np.exp(-k * (r - 2 * a)) / r + vadg(r)
def elat(kname, dnm, c_mM):
    r, c, Rd, rho = LAT[kname]; rr = r * dnm; k = kap(c_mM); opp = c < 0; n = np.abs(c)
    es = a * a / lB * np.exp(-k * (rr - 2 * a)) / rr; br = vadg(rr)
    eplus = math.fsum(n * np.where(opp, pp * pm, pp * pp) * es + n * br); eminus = math.fsum(n * np.where(opp, pp * pm, pm * pm) * es + n * br)
    return 0.25 * (eplus + eminus)
rg = np.linspace(40, 75, 3501); v = pair(rg, 4.0, pp, pm); i = int(np.argmin(v))
check("V2-a pair potential at 4 mM", 58 <= rg[i] <= 62.4 and -12 <= v[i] <= -4, f"minimum {v[i]:+.2f} kT at {rg[i]:.2f} nm (paper: about -8 kT at 60.4 nm; brush contact at {2 * a:.1f} nm here, 62.4 in the paper); kappa R = {kap(4.0) * Rc:.2f} (paper 1.73)")
def best(kname, c_mM):
    dg = np.linspace(40, 90, 2001); ev = [elat(kname, d, c_mM) for d in dg]; j = int(np.argmin(ev)); return ev[j], dg[j]
if "V2-a pair potential at 4 mM" not in fails:
    res = {}
    for cm in (4.0, 2.0, 1.0, 0.6, 0.4, 0.3, 0.2, 0.15, 0.1, 0.07, 0.05, 0.03, 0.02, 0.01):
        en, dn = best("nacl", cm); ec, dc = best("cscl", cm); res[cm] = en - ec
        print(f"   {cm:5.2f} mM (kappa R = {kap(cm) * Rc:.2f}): NaCl {en:+9.3f} kT at {dn:.1f} nm | CsCl {ec:+9.3f} kT at {dc:.1f} nm | NaCl - CsCl = {en - ec:+.3f}")
    print("V2-b (CsCl lower at 4 mM):", "held" if res[4.0] > 0 else "refuted")
    cs = sorted(res); cr = [(cs[i], cs[i + 1]) for i in range(len(cs) - 1) if res[cs[i]] * res[cs[i + 1]] < 0]
    print("V2-c: sign changes of (NaCl - CsCl) between", cr if cr else "none down to 0.01 mM", "->", ("held" if cr and any(0.07 <= lo and hi <= 0.6 for lo, hi in cr) else ("outside the frozen range" if cr else "not reproduced under my assumptions")))
print("\nfailed checks:", fails if fails else "none")
