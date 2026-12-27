#!/usr/bin/env python3
"""Track Z: four quick bets on pair potentials (B1, B6, B2, B5). See prereg/Z_four_bets.md.
Written with AI assistance. Floating point on a grid (numpy); not a certificate. Exit code non-zero if a control fails.
Usage: z_bets.py [mutant]"""
import sys, math
import numpy as np
MUT = len(sys.argv) > 1 and sys.argv[1] == "mutant"
R = 120.0; fails = []
def check(name, ok, detail=""):
    print(f"{name}: {'PASS' if ok else 'FAIL'} {detail}")
    if not ok: fails.append(name)
def shells(c2, weight):
    """direct enumeration of integer points; weight(x, Y, Z) -> array of q0*q (0 if not a site); contact^2 = c2"""
    H = int(math.ceil(R*math.sqrt(c2))); nmax = int(c2*R*R)
    ax = np.arange(-H, H+1); Y, Z = np.meshgrid(ax, ax, indexing="ij"); yz = Y*Y + Z*Z
    acc = np.zeros(nmax+1)
    for x in ax:
        n = x*x + yz; w = weight(int(x), Y, Z); m = (n <= nmax) & (n > 0) & (w != 0)
        acc += np.bincount(n[m], weights=w[m].astype(float), minlength=nmax+1)
    idx = np.nonzero(acc)[0]
    return np.sqrt(idx/c2), acc[idx]
def w_nacl(x, Y, Z): return np.where((x+Y+Z) % 2 == 0, 1, -1)
def w_cscl(x, Y, Z):
    ev = (x % 2 == 0) & (Y % 2 == 0) & (Z % 2 == 0); od = (x % 2 == 1) & (Y % 2 == 1) & (Z % 2 == 1)
    return np.where(ev, 1, 0) - np.where(od, 1, 0)
def w_zns(x, Y, Z):
    s = (x+Y+Z) % 4
    ev = (x % 2 == 0) & (Y % 2 == 0) & (Z % 2 == 0) & (s == 0); od = (x % 2 == 1) & (Y % 2 == 1) & (Z % 2 == 1) & (s == 3)
    return np.where(ev, 1, 0) - np.where(od, 1, 0)
def w_cuau(x, Y, Z): return np.where((x+Y+Z) % 2 == 0, np.where(Z % 2 == 0, 1, -1), 0)
S = {"NaCl": shells(1, w_nacl), "CsCl": shells(3, w_cscl), "ZnS": shells(3, w_zns), "CuAu": shells(2, w_cuau)}
if MUT:
    r, w = S["ZnS"]; w = w.copy(); w[1] = -w[1]; S["ZnS"] = (r, w)
def first(X, k): return [(round(float(r), 6), int(round(w))) for r, w in zip(S[X][0][:k], S[X][1][:k])]
check("shells NaCl", first("NaCl", 3) == [(1.0, -6), (round(math.sqrt(2), 6), 12), (round(math.sqrt(3), 6), -8)], str(first("NaCl", 3)))
check("shells CsCl", first("CsCl", 3) == [(1.0, -8), (round(2/math.sqrt(3), 6), 6), (round(2*math.sqrt(2/3), 6), 12)], str(first("CsCl", 3)))
check("shells ZnS", first("ZnS", 2) == [(1.0, -4), (round(math.sqrt(8/3), 6), 12)], str(first("ZnS", 2)))
check("shells CuAu (8 opposite and 4 like at 1: net -4)", first("CuAu", 1) == [(1.0, -4)], str(first("CuAu", 2)))
def e(X, x): r, w = S[X]; return 0.5*float(np.sum(w*np.exp(-x*r)/r))
def epow(X, p): r, w = S[X]; return 0.5*float(np.sum(w*r**(-p)))
D = lambda x: e("NaCl", x) - e("CsCl", x)
refY = {0.2: 0.00752876, 1: 0.00692836, 2: 0.00538609}
check("D(x) of track Y", all(abs(D(x)-v) < 1e-7 for x, v in refY.items()) and abs(math.exp(8)*D(8) - 0.37461) < 1e-5, " ".join(f"D({x})={D(x):.8f}" for x in refY))
grid = [round(0.2 + 0.05*i, 2) for i in range(197)] + [10.5 + 0.5*i for i in range(100)]
def scan(f, name, limit=None):
    v = [f(x) for x in grid]; bad = [x for x, y in zip(grid, v) if y <= 0]
    i = int(np.argmin([y*math.exp(x) for x, y in zip(grid, v)]))
    print(f"{name}: {len(grid)} grid points, wrong sign at {len(bad)}" + (f" (first {bad[0]}, last {bad[-1]})" if bad else "") +
          f"; value at 0.2: {v[0]:.6f}; min of exp(x)*difference: {v[i]*math.exp(grid[i]):.5f} at x={grid[i]}; exp(x)*difference at 60: {v[-1]*math.exp(60):.5f}")
    return bad, v
print("\n== B1: NaCl below ZnS at equal contact")
bad, _ = scan(lambda x: e("ZnS", x) - e("NaCl", x), "e_ZnS - e_NaCl"); print("B1:", "HELD" if not bad else "FAILED")
print("\n== B6: CsCl below CuAu at equal contact; NaCl against CuAu")
bad, _ = scan(lambda x: e("CuAu", x) - e("CsCl", x), "e_CuAu - e_CsCl"); print("B6 first part:", "HELD" if not bad else "FAILED")
bad2, v2 = scan(lambda x: e("CuAu", x) - e("NaCl", x), "e_CuAu - e_NaCl")
print("B6 second part (NaCl below CuAu at large x, above it somewhere at small x):", "HELD" if (bad2 and v2[-1] > 0) else "FAILED", f"; sign changes at x near {[grid[i] for i in range(1, len(grid)) if (v2[i] > 0) != (v2[i-1] > 0)]}")
print("\n== B2: equal density, contact distances 1.0911 : 1 : 0.8660")
dC, dZ = math.sqrt(3)/2*2**(1/3), math.sqrt(3)/2
EC = lambda x: e("CsCl", x*dC)/dC; EZ = lambda x: e("ZnS", x*dZ)/dZ; EN = lambda x: e("NaCl", x)
b1, _ = scan(lambda x: EN(x) - EZ(x), "E_NaCl - E_ZnS (equal density)"); b2, _ = scan(lambda x: EC(x) - EN(x), "E_CsCl - E_NaCl (equal density)")
okp = True
for p in (4, 6, 9, 12):
    a, b, c = epow("ZnS", p)*dZ**(-p), epow("NaCl", p), epow("CsCl", p)*dC**(-p); okp &= a < b < c
    print(f"p={p}: E_ZnS={a:.6f} E_NaCl={b:.6f} E_CsCl={c:.6f} ordered: {a < b < c}")
print("B2:", "HELD" if not b1 and not b2 and okp else "FAILED")
print("\n== B5: D_p increasing in p")
gx, gw = np.polynomial.legendre.leggauss(16); K0 = 0.2; D0 = 0.00755508921890; cq = (D0 - D(K0))/K0**2
kn = []; kw = []
x = K0
while x < 140 - 1e-12:
    y = min(x+0.25, 140.0); kn += list(0.5*(y-x)*gx + 0.5*(x+y)); kw += list(0.5*(y-x)*gw); x = y
kn = np.array(kn); kw = np.array(kw); Dk = np.array([D(k) for k in kn])
def Dp(p):
    head = D0*K0**(p-1)/math.gamma(p) - cq*K0**(p+1)/((p+1)*math.gamma(p-1))
    return head + float(np.sum(kw*Dk*np.exp((p-2)*np.log(kn))))/math.gamma(p-1)
check("B5 control: D_3.5 and D_4 against the verifier's ball arithmetic", abs(Dp(3.5)-0.0684934274) < 1e-6 and abs(Dp(4)-0.0883511909) < 1e-6, f"D_3.5={Dp(3.5):.10f} D_4={Dp(4):.10f}")
ps = [1.05, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2, 2.2, 2.4, 2.6, 2.8, 3, 3.25, 3.5, 3.75, 4, 4.5, 5, 5.5, 6, 6.5, 7, 7.5, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 20, 22, 23, 24]
vals = [Dp(p) for p in ps]; dec = [ps[i] for i in range(1, len(ps)) if vals[i] <= vals[i-1]]
print(len(ps), "values of p; D_p:", " ".join(f"{p}:{v:.5f}" for p, v in zip(ps, vals)))
print("B5:", "HELD" if not dec else f"FAILED (decrease at p = {dec})")
print("\nfailed controls:", fails); sys.exit(1 if fails else 0)
