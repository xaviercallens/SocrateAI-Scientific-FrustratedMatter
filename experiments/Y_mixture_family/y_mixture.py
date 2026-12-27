#!/usr/bin/env python3
"""Track Y: D_p by direct lattice sums against the integral of D(k) k^(p-2)/Gamma(p-1). See prereg/Y_mixture_family.md.
Written with AI assistance. Floating point (numpy); not a certificate. Exit code non-zero if a control fails."""
import sys, math
import numpy as np
fails = []
def check(name, ok, detail=""):
    print(f"{name}: {'PASS' if ok else 'FAIL'} {detail}"); 
    if not ok: fails.append(name)
def rep3(ind, n):
    """number of ways to write m <= n as a sum of three squares of integers taken from the set described by ind
    (ind[j] = number of integers x with x^2 = j)."""
    idx = np.nonzero(ind)[0]
    two = np.zeros(n+1)
    for j in idx: two[j:] += ind[j]*ind[:n+1-j]
    three = np.zeros(n+1)
    for j in idx: three[j:] += ind[j]*two[:n+1-j]
    return three
R = 400.0
# NaCl: sites Z^3, charge (-1)^(x+y+z) = (-1)^n, contact distance 1
N1 = int(R*R)
ind = np.zeros(N1+1); k = np.arange(1, int(math.isqrt(N1))+1); ind[k*k] = 2; ind[0] = 1
r3 = rep3(ind, N1); n = np.arange(1, N1+1)
na_r = np.sqrt(n); na_w = np.where(n % 2 == 0, 1.0, -1.0)*r3[1:]          # w = q0*q_v * multiplicity
# CsCl in doubled coordinates y = 2x/a: like charges at even vectors (m = 4n), opposite at odd-odd-odd; contact = sqrt(3)
M = int((R*math.sqrt(3))**2)
ev = np.zeros(M+1); k = np.arange(1, int(math.isqrt(M))//2+1); ev[(2*k)**2] = 2; ev[0] = 1
od = np.zeros(M+1); k = np.arange(1, int(math.isqrt(M))+1, 2); od[k*k] = 2
like = rep3(ev, M); opp = rep3(od, M); m = np.arange(1, M+1)
cs_w = like[1:] - opp[1:]; sel = cs_w != 0; cs_r = np.sqrt(m[sel]/3.0); cs_w = cs_w[sel]
sel = na_w != 0; na_r, na_w = na_r[sel], na_w[sel]
def shell(rr, ww, r0):
    i = np.argmin(abs(rr-r0)); return (round(float(abs(ww[i]))), float(np.sign(ww[i])), abs(rr[i]-r0) < 1e-12)
check("C3 NaCl shells", [shell(na_r, na_w, x) for x in (1, math.sqrt(2), math.sqrt(3))] == [(6, -1.0, True), (12, 1.0, True), (8, -1.0, True)])
check("C3 CsCl shells", [shell(cs_r, cs_w, x) for x in (1, 2/math.sqrt(3), 2*math.sqrt(2/3), math.sqrt(11/3))] == [(8, -1.0, True), (6, 1.0, True), (12, 1.0, True), (24, -1.0, True)])
def E(rr, ww, f): return 0.5*float(np.sum(ww*f(rr)))
def D_yuk(kk, rmax=None):
    f = lambda r: np.exp(-kk*r)/r
    return E(na_r, na_w, f) - E(cs_r, cs_w, f)
def D_pow(p):
    f = lambda r: r**(-p)
    return E(na_r, na_w, f) - E(cs_r, cs_w, f)
# C2
c2 = all(D_yuk(x) >= 5.10e-3 for x in (0.2, 0.5, 1, 1.5, 2)) and all(math.exp(x)*D_yuk(x) >= 3.64e-2 for x in (2, 3, 5, 8)) \
     and all(math.exp(x)*D_yuk(x) >= 0.2155 for x in (8, 12, 20, 40))
check("C2 published bounds", c2, " ".join(f"D({x})={D_yuk(x):.6g}" for x in (0.2, 0.5, 1, 2)) + " | " + " ".join(f"e^xD({x})={math.exp(x)*D_yuk(x):.5f}" for x in (2, 8, 20, 40)))
# quadrature
gx, gw = np.polynomial.legendre.leggauss(16)
def integral(fun, a, b, h=0.25):
    tot = 0.0; x = a
    while x < b - 1e-12:
        y = min(x+h, b); tot += 0.5*(y-x)*sum(w*fun(0.5*(y-x)*t+0.5*(x+y)) for t, w in zip(gx, gw)); x = y
    return tot
K0, KMAX = 0.2, 140.0
c1 = integral(lambda kk: math.exp(-kk*1.3)/1.3*kk**4/math.gamma(5), 0, KMAX)
check("C1 single-pair identity", abs(c1/1.3**-6 - 1) < 1e-8, f"rel {c1/1.3**-6-1:.2e}")
Dcache = {}
def Dk(kk):
    if kk not in Dcache: Dcache[kk] = D_yuk(kk)
    return Dcache[kk]
D0 = Dk(K0)
def D_int(p, shift=1):
    g = math.gamma(p-shift)
    head = D0*K0**(p-1)/(p-1)/g
    err = 0.0076*K0**(p-1)/((p-1)*g)
    return head + integral(lambda kk: Dk(kk)*math.exp((p-2)*math.log(kk))/g, K0, KMAX), err
print("\np | D_p direct (R=400) | D_p integral | error bar of the [0,0.2] piece | relative difference")
y1 = True; y1m = True
for p in (6, 9, 12):
    d, (q, e) = D_pow(p), D_int(p); rel = abs(q-d)/abs(d); y1 &= rel < 5e-6
    qm, _ = D_int(p, shift=0); y1m &= abs(qm-d)/abs(d) < 5e-6
    print(f"{p} | {d:.10f} | {q:.10f} | {e:.1e} | {rel:.2e}")
print("Y1:", "HELD" if y1 else "FAILED")
check("C4 mutant Gamma(p): Y1 fails", not y1m)
print("\np | D_p integral | D_p direct (absolutely convergent for p > 3; tail not bounded here)")
y2 = True
for p in (3.5, 4, 5, 6, 9, 12, 24):
    q, e = D_int(p); y2 &= q - e > 0
    print(f"{p} | {q:.8f} +- {e:.1e} | {D_pow(p):.8f}")
print("Y2:", "HELD" if y2 else "FAILED")
d60 = D_pow(60); check("C5 large p", abs(d60-1) < 1e-3, f"D_60={d60:.6f}")
print("estimates: D_6 in [0.15,0.25]:", 0.15 <= D_pow(6) <= 0.25, "; D_12 in [0.50,0.58]:", 0.50 <= D_pow(12) <= 0.58, f"; D_24={D_pow(24):.4f} (estimate 0.90)")
print("failed controls:", fails); sys.exit(1 if fails else 0)
