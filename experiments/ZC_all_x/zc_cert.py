#!/usr/bin/env python3
"""Track ZC (prereg/ZC_all_x.md): ball-arithmetic certificate that F(x) = e_A(x) - e_B(x) > 0 for every x >= 0, for
(A, B) = (ZnS, NaCl) and (CuAu, NaCl). Point charges, pair energy q q' exp(-x r)/r, contact distance 1. python-flint Arb.
Generalises experiments/W_valency_followup/w1_certificate_v2.py (same three pieces, same tail bounds).
Written with AI assistance. Usage: zc_cert.py [controls]   (exit 1 if a control fails or a certificate does not close)"""
import sys, math, itertools
from fractions import Fraction as Q
from flint import arb, ctx
ctx.prec = 200
PI = arb.pi(); S3 = arb(3).sqrt()
RR, KK, RS = 14, 40, 40                       # Ewald real cut (10 in the first, failed, run), reciprocal cut, shell cut
def cube(n): return itertools.product(range(-n, n + 1), repeat=3)
def counts(gen):
    d = {}
    for key in gen: d[key] = d.get(key, 0) + 1
    return sorted(d.items())
def real_shells(gen, scale):
    """gen yields (n, like) with r^2 = n/scale; returns [(n, r, mult, sign)], r exactly 1 on the first shell"""
    out = []
    for (n, like), m in counts(gen):
        if 0 < n <= scale * RS * RS: out.append((n, arb(1) if n == scale else (arb(n) / scale).sqrt(), m, 1 if like else -1))
    return out
def na_gen():
    for i, j, k in cube(RS): yield (i*i + j*j + k*k, (i + j + k) % 2 == 0)
def cs_gen():
    W = int(RS * math.sqrt(3)) + 2
    for i, j, k in cube(W):
        if (i - j) % 2 == 0 and (i - k) % 2 == 0: yield (i*i + j*j + k*k, i % 2 == 0)
def zn_gen():
    W = int(RS * math.sqrt(3)) + 2
    for i, j, k in cube(W):
        if i % 2 == 0 and j % 2 == 0 and k % 2 == 0 and (i + j + k) % 4 == 0: yield (i*i + j*j + k*k, True)
        elif i % 2 and j % 2 and k % 2 and (i + j + k) % 4 == 3: yield (i*i + j*j + k*k, False)
def cu_gen():
    W = int(RS * math.sqrt(2)) + 2
    for i, j, k in cube(W):
        if (i + j + k) % 2 == 0: yield (i*i + j*j + k*k, k % 2 == 0)
A_CS = 2 / S3; A_ZN = 4 / S3; A_CU = arb(2).sqrt()
def rec_list(gen, unit, weight):
    """gen yields (n, wint): k = unit sqrt(n), weight = weight * wint; keeps k <= KK"""
    out = []
    for (n, w), m in counts(gen):
        k = unit * arb(n).sqrt()
        if w and not (k > KK): out.append((k, weight * w * m))
    return out
def na_rec():
    for i, j, k in cube(8): yield ((2*i+1)**2 + (2*j+1)**2 + (2*k+1)**2, 1)
def cs_rec():
    for i, j, k in cube(8):
        if (i + j + k) % 2: yield (i*i + j*j + k*k, 1)
def zn_rec():
    for i, j, k in cube(16):
        if i % 2 == j % 2 == k % 2: yield (i*i + j*j + k*k, {0: 0, 1: 1, 2: 2, 3: 1}[(i + j + k) % 4])
def cu_rec():
    for i, j, k in cube(10):
        if i % 2 == j % 2 and k % 2 != i % 2: yield (i*i + j*j + k*k, 1)
# name: scale, real shells, reciprocal list, (number of translates, cell volume, cell diameter) for the real tail,
#       (largest weight, reciprocal cell volume, diameter) for the reciprocal tail
ST = {
 "NaCl": dict(scale=1, real=real_shells(na_gen(), 1), rec=rec_list(na_rec(), PI, arb(1)), rt=(1, arb(1), S3), kt=(arb(1), (2*PI)**3, 2*PI*S3)),
 "CsCl": dict(scale=3, real=real_shells(cs_gen(), 3), rec=rec_list(cs_rec(), 2*PI/A_CS, 2/A_CS**3), rt=(2, A_CS**3, A_CS*S3), kt=(2/A_CS**3, (2*PI/A_CS)**3, 2*PI/A_CS*S3)),
 "ZnS": dict(scale=3, real=real_shells(zn_gen(), 3), rec=rec_list(zn_rec(), 2*PI/A_ZN, 4/A_ZN**3), rt=(8, A_ZN**3, A_ZN*S3), kt=(8/A_ZN**3, (2*PI/A_ZN)**3, 2*PI/A_ZN*S3)),
 "CuAu": dict(scale=2, real=real_shells(cu_gen(), 2), rec=rec_list(cu_rec(), 2*PI/A_CU, 4/A_CU**3), rt=(4, A_CU**3, A_CU*S3), kt=(4/A_CU**3, (2*PI/A_CU)**3, 2*PI/A_CU*S3)),
}
def lattice_tail(vcell, delta, R, integral):
    u0 = R - 2 * delta; assert u0 > 0
    return 4 * PI / vcell * (1 + delta / u0) ** 2 * integral(u0)
def Fr(x, eta, r): return ((-x*r).exp() * (eta*r - x/(2*eta)).erfc() + (x*r).exp() * (eta*r + x/(2*eta)).erfc()) / (2*r)
def Gk(x, eta, k): return 4 * PI * (-(k*k + x*x) / (4*eta*eta)).exp() / (k*k + x*x)
def ewald_groups(A, B, x, eta, drop_rec=False, rcut=RR, rmin=0):
    """F = (P - N)/2, P and N sums of positive terms decreasing in x (the self terms cancel: same eta, same unit)"""
    P = arb(0); N = arb(0)
    for name, flip in ((A, 1), (B, -1)):
        S = ST[name]
        for n, r, m, s in S["real"]:
            if S["scale"] * rmin * rmin < n <= S["scale"] * rcut * rcut:
                if s * flip > 0: P += m * Fr(x, eta, r)
                else: N += m * Fr(x, eta, r)
        if not drop_rec:
            for k, w in S["rec"]:
                if flip > 0: P += w * Gk(x, eta, k)
                else: N += w * Gk(x, eta, k)
    return P, N
def ewald_tail(A, B, eta, R=RR):
    real = lambda u0: (-(eta*u0)**2).exp() / (2*eta*eta)
    rec = lambda u0: 4 * PI * (2*eta*eta/u0) * (-(u0*u0)/(4*eta*eta)).exp()
    t = arb(0)
    for name in (A, B):
        nt, v, d = ST[name]["rt"]; t += nt * lattice_tail(v, d, arb(R), real)
        w, vk, dk = ST[name]["kt"]; t += w * lattice_tail(vk, dk, arb(KK), rec)
    return t
def F_point(A, B, x, eta=arb(1), **kw): P, N = ewald_groups(A, B, arb(x), eta, **kw); return (P - N) / 2
def shell_groups(A, B, x, rmin=0, rmax=RS):
    """exp(x) F(x) = (P - N)/2 with terms m exp(-x (r - 1))/r ; rmin < r <= rmax (exact integer tests)"""
    P = arb(0); N = arb(0)
    for name, flip in ((A, 1), (B, -1)):
        S = ST[name]; sc = S["scale"]
        for n, r, m, s in S["real"]:
            if not (Q(n, sc) > Q(rmin) ** 2) or Q(n, sc) > Q(rmax) ** 2: continue
            t = m * (-x * (r - 1)).exp() / r
            if s * flip > 0: P += t
            else: N += t
    return P, N
def shell_tail(A, B, x, R=RS):
    x = arb(x); f = lambda u0: (-x*(u0 - 1)).exp() * (u0/x + 1/(x*x)); t = arb(0)
    for name in (A, B):
        nt, v, d = ST[name]["rt"]; t += nt * lattice_tail(v, d, arb(R), f)
    return t / 2
def lo(b): return b.mid() - b.rad()
def hi(b): return b.mid() + b.rad()
def qarb(q): return arb(q.numerator) / arb(q.denominator)
def certify(groups, tail, a, b, w, shift=None, maxdepth=3):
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
    grid = [Q(a) + Q(w) * i for i in range(n + 1)]
    for i in range(n): box(grid[i], grid[i + 1], 0)
    return nb, maxd, worst, undecided
fails = []
def check(name, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}", flush=True)
    if not ok: fails.append(name)
for name, S in ST.items(): print(f"{name}: {sum(1 for n, r, m, s in S['real'] if n <= S['scale']*RR*RR)} real shells to r = {RR}, {len(S['real'])} to r = {RS}, {len(S['rec'])} reciprocal radii")
def first(name, k=3): return [(round(math.sqrt(n / ST[name]["scale"]), 6), m, s) for n, r, m, s in ST[name]["real"][:k]]
check("C1 first shells of ZnS", first("ZnS", 2) == [(1.0, 4, -1), (round(math.sqrt(8/3), 6), 12, 1)], str(first("ZnS", 2)))
check("C1 first shells of CuAu", first("CuAu") == [(1.0, 8, -1), (1.0, 4, 1), (round(math.sqrt(2), 6), 6, 1)], str(first("CuAu")))
PAIRS = [("ZnS", "NaCl", 0.054754771), ("CuAu", "NaCl", 0.076598616)]
d0 = F_point("NaCl", "CsCl", "0"); d1 = F_point("NaCl", "CsCl", "1")
check("C7 pair NaCl/CsCl reproduces track W", abs(float(d0.mid()) - 0.00755508921890) < 1e-13 and abs(float(d1.mid()) - 0.00692835963747821) < 1e-15, f"D(0) = {d0.str(14, radius=False)}, D(1) = {d1.str(17, radius=False)}")
for A, B, ref in PAIRS:
    T1 = ewald_tail(A, B, arb(1)); f0 = F_point(A, B, "0")
    check(f"C1 {A}-{B} at x = 0 against the verifier", abs(float(f0.mid()) - ref) < 6e-10, f"{f0.str(12, radius=False)} vs {ref}; Ewald tail bound {T1.str(4, radius=False)}")
    for xs in ("0", "1", "2"):
        df = F_point(A, B, xs) - F_point(A, B, xs, eta=arb("1.3")); check(f"C2 {A}-{B} eta 1.0 against 1.3 at x = {xs}", abs(float(df.mid())) < 1e-12, f"difference {float(df.mid()):.2e}")
    for xs in (2, 5, 8):
        P, N = shell_groups(A, B, arb(xs)); dsh = (-arb(xs)).exp() * (P - N) / 2; dew = F_point(A, B, str(xs)); gap = abs(dsh - dew)
        allowed = T1 + (-arb(xs)).exp() * shell_tail(A, B, xs) + arb("1e-40")
        check(f"C3 {A}-{B} shell sum against Ewald at x = {xs}", bool(gap < allowed), f"|difference| = {float(gap.mid()):.2e}, allowed {float(allowed.mid()):.2e}; F = {dew.str(12, radius=False)}")
    Pr, Nr = ewald_groups(A, B, arb(1), arb(1), drop_rec=True, rmin=12)     # terms 12 < r <= 14 summed directly (run 2 subtracted two sums and lost them in the rounding)
    rem = Pr + Nr; real1 = lambda u0: (-(u0)**2).exp() / 2
    tr = sum((ST[n_]["rt"][0] * lattice_tail(ST[n_]["rt"][1], ST[n_]["rt"][2], arb(12), real1) for n_ in (A, B)), arb(0))
    check(f"C4 {A}-{B} real-space tail at R = 12 dominates the terms 12 < r <= 14", bool(tr > rem) and bool(rem > 0), f"remainder {float(rem.mid()):.3e}, bound {float(tr.mid()):.3e}")
    Pa, Na = shell_groups(A, B, arb(2), rmin=30); rem2 = (Pa + Na) / 2; ts = shell_tail(A, B, 2, R=30)
    check(f"C4 {A}-{B} shell tail at R = 30 dominates the terms 30 < r <= 40 at x = 2", bool(ts > rem2) and bool(rem2 > 0), f"remainder {float(rem2.mid()):.3e}, bound {float(ts.mid()):.3e}")
    # C8 (version 2, after the cross-family review): reciprocal tail against an actual remainder, and ewald_tail is non-zero
    rec1 = lambda u0: 4 * PI * (2 / u0) * (-(u0 * u0) / 4).exp(); remk = arb(0); tk = arb(0)
    for n_ in (A, B):
        remk += sum((w * Gk(arb(1), arb(1), k) for k, w in ST[n_]["rec"] if k > 30), arb(0))
        wm, vk, dk = ST[n_]["kt"]; tk += wm * lattice_tail(vk, dk, arb(30), rec1)
    check(f"C8 {A}-{B} reciprocal tail at K = 30 dominates the terms 30 < k <= 40, and ewald_tail > 0", bool(tk > remk) and bool(remk > 0) and bool(ewald_tail(A, B, arb(1)) > 0), f"remainder {float(remk.mid()):.3e}, bound {float(tk.mid()):.3e}")
    dm = F_point(A, B, "0", drop_rec=True); check(f"C5 mutant {A}-{B}: without the reciprocal sums C1 fails", abs(float(dm.mid()) - ref) > 6e-10, f"{dm.str(8, radius=False)}")
    grp = lambda xq, A=A, B=B: ewald_groups(A, B, qarb(xq), arb(1))
    nb, md, worst, und = certify(grp, T1, Q(9, 10), Q(11, 10), Q(1, 1000), shift=F_point(A, B, "1"))
    check(f"C6 mutant {A}-{B}: planted sign change is NOT certified on [0.9, 1.1]", len(und) > 0, f"{len(und)} boxes undecided, {nb} certified")
if fails or (len(sys.argv) > 1 and sys.argv[1] == "controls"): print("failed:", fails); sys.exit(1 if fails else 0)
allok = True
for tag, (A, B, ref) in zip(("ZC-1", "ZC-2"), PAIRS):
    print(f"\n==== {tag}: F(x) = e_{A}(x) - e_{B}(x) ====")
    T1 = ewald_tail(A, B, arb(1)); grp = lambda xq, A=A, B=B: ewald_groups(A, B, qarb(xq), arb(1))
    nb, md, worst, und = certify(grp, T1, Q(0), Q(2), Q(1, 1000))
    print(f"piece 1 [0, 2], Ewald: boxes certified {nb}, deepest bisection {md}, smallest lower bound of F {float(worst):.4e}, undecided {len(und)} {und[:3]}", flush=True); ok1 = not und
    T2 = shell_tail(A, B, 2); sg = lambda xq, A=A, B=B: shell_groups(A, B, qarb(xq))
    nb, md, worst, und = certify(sg, T2, Q(2), Q(8), Q(1, 1000))
    print(f"piece 2 [2, 8], shell sums of exp(x) F: tail {T2.str(4, radius=False)}; boxes certified {nb}, deepest bisection {md}, smallest lower bound {float(worst):.4e}, undecided {len(und)} {und[:3]}", flush=True); ok2 = not und
    Pf, Nf = shell_groups(A, B, arb(8), rmax=1); c1 = (Pf - Nf) / 2; Pa, Na = shell_groups(A, B, arb(8), rmin=1)
    bound = c1 - Na / 2 - shell_tail(A, B, 8)
    print(f"piece 3 [8, inf): exp(x) F >= (first shells) {float(c1.mid()):.6f} - (negative terms with r > 1 at x = 8)/2 {float(Na.mid())/2:.6f} - tail {float(shell_tail(A, B, 8).mid()):.2e} >= {float(lo(bound)):.6f}"); ok3 = lo(bound) > 0
    print(f"{tag}:", "HELD — the certificate closes on [0, 2], [2, 8] and [8, inf)" if ok1 and ok2 and ok3 else f"NOT closed (pieces: {ok1}, {ok2}, {ok3})", flush=True)
    allok &= ok1 and ok2 and ok3
sys.exit(0 if allok else 1)
