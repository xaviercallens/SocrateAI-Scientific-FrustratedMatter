#!/usr/bin/env python3
"""Track W, lead W1 (PREREG.md): ball-arithmetic certificate that D(x) = E_NaCl(x) - E_CsCl(x) > 0 for every x >= 0
(point charges, pair energy q q' exp(-x r)/r, contact distance 1). python-flint Arb. Written with AI assistance.
Usage: w1_certificate_v2.py [controls]
Version 2 (26 Dec 2026), after the cross-family review: boundary shell |p| = 10 kept, comments on u^2 h(u) corrected,
controls added on the shell sums and on the tail bounds (C6, C7). The mathematics of the three pieces is unchanged."""
import sys, math, itertools
from flint import arb, ctx
ctx.prec = 200
PI = arb.pi(); S3 = arb(3).sqrt(); A = 2 / S3                      # CsCl cube side
def counts(gen):
    d = {}
    for key in gen: d[key] = d.get(key, 0) + 1
    return sorted(d.items())
def cube(n): return itertools.product(range(-n, n + 1), repeat=3)
RR, KK, RS = 10, 40, 40                                           # real cut, reciprocal cut, shell cut (units of d)
# real-space shells: (r, multiplicity, sign) sign +1 like / -1 opposite
NA_REAL = [(arb(n).sqrt(), m, 1 if n % 2 == 0 else -1) for n, m in counts(i * i + j * j + k * k for i, j, k in cube(RS)) if 0 < n <= RS * RS]
def cs_gen(R):
    W = int(R * math.sqrt(3)) + 2
    for i, j, k in cube(W):
        if (i - j) % 2 == 0 and (i - k) % 2 == 0 and (i or j or k) and i * i + j * j + k * k <= 3 * R * R: yield (i * i + j * j + k * k, i % 2)
CS_REAL = [(arb(n).sqrt() / S3, m, 1 if par == 0 else -1) for (n, par), m in counts(cs_gen(RS))]
# reciprocal points: NaCl k = pi |o|, o odd vector; CsCl k = pi sqrt(3) |m|, m1+m2+m3 odd, prefactor 2/a^3
NA_REC = [(PI * arb(n).sqrt(), m) for n, m in counts((2 * i + 1) ** 2 + (2 * j + 1) ** 2 + (2 * k + 1) ** 2 for i, j, k in cube(8)) if math.pi * math.sqrt(n) <= KK]
CS_REC = [(PI * S3 * arb(n).sqrt(), m) for n, m in counts(i * i + j * j + k * k for i, j, k in cube(8) if (i + j + k) % 2) if math.pi * math.sqrt(3 * n) <= KK]
def lattice_tail(vcell, delta, R, integral):
    """sum over lattice points with |p| > R of h(|p|) <= (4 pi / vcell) (1 + delta/u0)^2 * integral(u0), u0 = R - 2 delta,
    where integral(u0) bounds int_{u0}^inf u^2 h(u) du for the decreasing h (see PREREG)"""
    u0 = R - 2 * delta; assert u0 > 0
    return 4 * PI / vcell * (1 + delta / u0) ** 2 * integral(u0)
def ewald_groups(x, eta, drop_rec=False, rcut=RR):
    """returns (P, N): D = (P - N)/2 with P, N sums of positive terms decreasing in x"""
    def Fr(r): return ((-x * r).exp() * (eta * r - x / (2 * eta)).erfc() + (x * r).exp() * (eta * r + x / (2 * eta)).erfc()) / (2 * r)
    def Gk(k): return 4 * PI * (-(k * k + x * x) / (4 * eta * eta)).exp() / (k * k + x * x)
    P = arb(0); N = arb(0)
    for r, m, s in NA_REAL:
        if not (r > rcut):
            if s > 0: P += m * Fr(r)
            else: N += m * Fr(r)
    for r, m, s in CS_REAL:
        if not (r > rcut):
            if s > 0: N += m * Fr(r)
            else: P += m * Fr(r)
    if not drop_rec:
        for k, m in NA_REC: P += m * Gk(k)
        for k, m in CS_REC: N += 2 / A ** 3 * m * Gk(k)
    return P, N
def ewald_tail(eta, R=RR):
    real = lambda u0: (-(eta * u0) ** 2).exp() / (2 * eta * eta)                 # int u^2 * exp(-eta^2 u^2)/u du
    rec = lambda u0: 4 * PI * (2 * eta * eta / u0) * (-(u0 * u0) / (4 * eta * eta)).exp()   # int u^2 * 4 pi exp(-u^2/4eta^2)/u^2 du <= this, u >= u0 > 1
    t = lattice_tail(arb(1), S3, arb(R), real) + 2 * lattice_tail(A ** 3, A * S3, arb(R), real)
    t += lattice_tail((2 * PI) ** 3, 2 * PI * S3, arb(KK), rec) + 2 / A ** 3 * lattice_tail((2 * PI / A) ** 3, 2 * PI / A * S3, arb(KK), rec)
    return t
def D_point(x, eta=arb(1), **kw): P, N = ewald_groups(arb(x), eta, **kw); return (P - N) / 2
def lo(b): return b.mid() - b.rad()
def hi(b): return b.mid() + b.rad()
def certify(groups, tail, a, b, w, shift=None, maxdepth=3):
    """every box of [a, b] of width w: lower bound (P(x2) - N(x1))/2 - tail - shift > 0, bisecting up to maxdepth"""
    n = int(round((b - a) / w)); cache = {}
    def g(xq):
        if xq not in cache: cache[xq] = groups(xq)
        return cache[xq]
    worst = None; undecided = []; nb = 0; maxd = 0
    def box(x1, x2, depth):
        nonlocal worst, nb, maxd
        P2, _ = g(x2); _, N1 = g(x1); low = lo((P2 - N1) / 2) - hi(tail) - (hi(shift) if shift is not None else 0)
        if low > 0:
            nb += 1; maxd = max(maxd, depth); worst = low if worst is None or low < worst else worst; return
        if depth == maxdepth: undecided.append((float(x1), float(x2), float(low))); return
        m = (x1 + x2) / 2; box(x1, m, depth + 1); box(m, x2, depth + 1)
    from fractions import Fraction as Q
    grid = [Q(a) + Q(w) * i for i in range(n + 1)]
    for i in range(n): box(grid[i], grid[i + 1], 0)
    return nb, maxd, worst, undecided
def qarb(q): return arb(q.numerator) / arb(q.denominator)
fails = []
def check(name, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)
    if not ok: fails.append(name)
print(f"terms: NaCl real {sum(1 for r, m, s in NA_REAL if not (r > RR))}, CsCl real {sum(1 for r, m, s in CS_REAL if not (r > RR))}, NaCl dual {len(NA_REC)}, CsCl dual {len(CS_REC)}; shells to r = {RS}: {len(NA_REAL)}, {len(CS_REAL)}")
T1 = ewald_tail(arb(1)); print("Ewald tail bound (eta = 1):", T1.str(5, radius=False))
REF = {"0.3": 0.007495996848, "1": 0.0069283596375, "2.7": 0.0041366085542}     # from track V outputs (12-13 digits printed)
for xs, ref in REF.items():
    d = D_point(xs); check(f"Ewald against track V at x = {xs}", abs(float(d.mid()) / ref - 1) < 1e-6, f"{d.str(15, radius=False)} vs {ref}")
d0 = D_point("0"); check("D(0) against the Madelung constants", abs(float(d0.mid()) / ((1.762675 - 1.747565) / 2) - 1) < 1e-4, f"{d0.str(12, radius=False)} vs {(1.762675 - 1.747565) / 2:.7f} (constants known to 7 digits only)")
for xs in ("0", "1", "2"):
    da, db = D_point(xs), D_point(xs, eta=arb("1.3")); check(f"eta 1.0 against 1.3 at x = {xs}", abs(float((da - db).mid())) < 1e-12, f"difference {float((da - db).mid()):.2e}")
dm = D_point("1", drop_rec=True); check("mutant: without the reciprocal sums the comparison with track V fails", abs(float(dm.mid()) / REF["1"] - 1) > 1e-6, f"{dm.str(8, radius=False)}")
def shell_groups(xq, rmin=0, rmax=RS):
    x = qarb(xq); P = arb(0); N = arb(0)
    for r, m, s in NA_REAL:
        if not (r > rmin) or r > rmax or (r > 1.7 and r < 1.74): continue
        t = m * (-x * (r - 1)).exp() / r
        if s > 0: P += t
        else: N += t
    for r, m, s in CS_REAL:
        if not (r > rmin) or r > rmax: continue
        t = m * (-x * (r - 1)).exp() / r
        if s > 0: N += t
        else: P += t
    return P, N
def shell_tail(x, R=RS):
    x = arb(x); f = lambda u0: (-x * (u0 - 1)).exp() * (u0 / x + 1 / (x * x))
    return (lattice_tail(arb(1), S3, arb(R), f) + 2 * lattice_tail(A ** 3, A * S3, arb(R), f)) / 2
from fractions import Fraction as Q
# C6 (added in version 2): the shell sums of pieces 2 and 3 against the Ewald sums of piece 1, two independent routes
for xs in (2, 5, 8):
    P, N = shell_groups(Q(xs)); dsh = (-arb(xs)).exp() * (P - N) / 2; dew = D_point(str(xs)); gap = abs(dsh - dew)
    check(f"C6 shell sum against Ewald at x = {xs}", bool(gap < T1 + (-arb(xs)).exp() * shell_tail(xs) + arb("1e-40")), f"|difference| = {float(gap.mid()):.2e}, allowed {float((T1 + (-arb(xs)).exp() * shell_tail(xs)).mid()):.2e}")
# C7 (added in version 2): each tail bound against an actual remainder; a tail set to zero fails here
P8, N8 = ewald_groups(arb(1), arb(1), drop_rec=True, rcut=8); P10, N10 = ewald_groups(arb(1), arb(1), drop_rec=True, rcut=RR)
rem = (P10 - P8) + (N10 - N8); tr = lattice_tail(arb(1), S3, arb(8), lambda u0: (-(u0) ** 2).exp() / 2) + 2 * lattice_tail(A ** 3, A * S3, arb(8), lambda u0: (-(u0) ** 2).exp() / 2)
check("C7 real-space tail at R = 8 dominates the terms 8 < r <= 10 (and is used: ewald_tail > 0)", bool(tr > rem) and bool(rem > 0) and bool(ewald_tail(arb(1)) > 0) and bool(ewald_tail(arb(1), R=8) > rem), f"remainder {float(rem.mid()):.3e}, bound {float(tr.mid()):.3e}")
Pa, Na = shell_groups(Q(2), rmin=30, rmax=RS); rem2 = (Pa + Na) / 2; ts = shell_tail(2, R=30)
check("C7 shell tail at R = 30 dominates the terms 30 < r <= 40 at x = 2", bool(ts > rem2) and bool(rem2 > 0) and bool(shell_tail(2) > 0), f"remainder {float(rem2.mid()):.3e}, bound {float(ts.mid()):.3e}")
grp = lambda xq: ewald_groups(qarb(xq), arb(1))
nb, md, worst, und = certify(grp, T1, Q(9, 10), Q(11, 10), Q(1, 1000), shift=D_point("1"))
check("mutant: planted sign change (D - D(1)) is NOT certified on [0.9, 1.1]", len(und) > 0, f"{len(und)} boxes undecided after 3 bisections, {nb} certified")
if fails or (len(sys.argv) > 1 and sys.argv[1] == "controls"): print("failed:", fails); sys.exit(1 if fails else 0)
print("\n== piece 1: [0, 2], Ewald ==")
nb, md, worst, und = certify(grp, T1, Q(0), Q(2), Q(1, 1000))
print(f"boxes certified {nb}, deepest bisection {md}, smallest lower bound of D {float(worst):.4e}, undecided {len(und)} {und[:3]}", flush=True)
ok1 = not und
print("\n== piece 2: [2, 8], shell sums of g(x) = exp(x) D(x) ==")
T2 = shell_tail(2); print("shell tail bound at x = 2 (decreasing in x):", T2.str(5, radius=False))
nb, md, worst, und = certify(shell_groups, T2, Q(2), Q(8), Q(1, 1000))
print(f"boxes certified {nb}, deepest bisection {md}, smallest lower bound of g {float(worst):.4e}, undecided {len(und)} {und[:3]}", flush=True)
ok2 = not und
print("\n== piece 3: [8, inf) ==")
P8, N8 = shell_groups(Q(8)); neg_rest = N8 - 6                     # N contains the 6 nearest neighbours of NaCl (r = 1, constant term)
bound = 1 - neg_rest / 2 - shell_tail(8)
print(f"g(x) >= 1 - (negative terms with r > 1 at x = 8)/2 - tail(8) = 1 - {float(neg_rest.mid()) / 2:.6f} - {float(shell_tail(8).mid()):.2e} >= {float(lo(bound)):.6f}")
ok3 = lo(bound) > 0
print("\nW1-P:", "held — the certificate closes on [0, 2], [2, 8] and [8, inf)" if ok1 and ok2 and ok3 else f"NOT closed (pieces: {ok1}, {ok2}, {ok3})")
