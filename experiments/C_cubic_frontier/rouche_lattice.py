#!/usr/bin/env python3
"""Track C: Rouché certificate (Arb) for a Bohr-equivalent series of a cubic lattice sum. Derived from
B_bohr_frontier/rouche_check.py (version 2), with the lattice as a parameter:
  nacl: a(n) = (-1)^n r_3(n);  sc: a(n) = r_3(n);  fcc: a(n) = r_3(2n) (n = half the squared length in D_3).
The file of coefficients is always the table r_3(1..K) written by `bohr coeffs K FILE` with BOHR_LATTICE unset, K = N for
nacl and sc, K = 2N for fcc; it is checked by two exact lattice-point moments.
Tail for fcc: the points of D_3 have cells of volume 2 and covering radius 1, so
  sum_{n>N} r_3(2n) n^(-s) = 2^s sum_{x in D_3, |x|^2 > 2N} |x|^(-2s) <= 2^s (1/2) 4 pi (1 + 1/u0)^2 u0^(3-2s)/(2s-3), u0 = sqrt(2N) - 2.
Written with AI assistance. Usage: rouche_lattice.py LATTICE R3FILE PHASES N sigma0 t0 r M [mutant: notail | shift]"""
import sys, math
from flint import arb, acb, ctx
ctx.prec = 128
lat, coef, phases, N, sig0, t0, r, M = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5], sys.argv[6], sys.argv[7], int(sys.argv[8])
assert lat in ("nacl", "sc", "fcc")
mut = sys.argv[9] if len(sys.argv) > 9 else ""
K = 2 * N if lat == "fcc" else N
r3full = [0] + [int(x) for x in open(coef).read().split()[:K]]
assert len(r3full) == K + 1
# exact moment checks of the coefficient table: number of lattice points and sum of |x|^2 in the ball |x|^2 <= N
R = math.isqrt(K); cnt = 0; mom = 0
for x in range(-R, R + 1):
    for y in range(-R, R + 1):
        m = K - x * x - y * y
        if m < 0: continue
        z = math.isqrt(m); cnt += 2 * z + 1; mom += (2 * z + 1) * (x * x + y * y) + z * (z + 1) * (2 * z + 1) // 3
ok_c = (sum(r3full) == cnt - 1) and (sum(n * r3full[n] for n in range(K + 1)) == mom)
r3 = [r3full[2 * n] for n in range(N + 1)] if lat == "fcc" else r3full        # moduli of the coefficients a(n)
def sgn(n): return -1 if (lat == "nacl" and n % 2 == 1) else 1
print(f"lattice {lat}; coefficients: sum r_3 = {sum(r3full)} (lattice count {cnt - 1}), sum n r_3 = {mom} -> {'PASS' if ok_c else 'FAIL'}", flush=True)
if not ok_c: sys.exit(1)
spf = list(range(N + 1))
for i in range(2, math.isqrt(N) + 1):
    if spf[i] == i:
        for j in range(i * i, N + 1, i):
            if spf[j] == j: spf[j] = i
tp = {}
for l in open(phases):
    if l.startswith("#"): continue
    p, t = l.split(); p = int(p)
    if p <= N: tp[p] = float(t)
sigma0, tt0, rr = arb(sig0), arb(t0), arb(r)
if mut == "shift": sigma0 = sigma0 + arb("0.1")
logn = [None, arb(0)] + [None] * (N - 1); chi = {p: acb.exp_pi_i(acb(-2 * arb(t))) for p, t in tp.items()}
def zn(s):
    u = [None, acb(1)] + [None] * (N - 1); tot = acb(sgn(1) * r3[1])
    for n in range(2, N + 1):
        p = spf[n]
        if p == n:
            v = (-s * arb(n).log()).exp(); c = chi.get(n)
            u[n] = v * c if c is not None else v
        else:
            u[n] = u[n // p] * u[p]
        if r3[n]: tot += sgn(n) * r3[n] * u[n]
    return tot
sl = sigma0 - rr                                   # left edge of the disc
L = arb(0); A = arb(0)
for n in range(2, N + 1):
    if r3[n]:
        w = r3[n] * (-sl * arb(n).log()).exp(); A += w; L += w * arb(n).log()
def tail(Nc, s):
    if lat == "fcc":
        u0 = arb(2 * Nc).sqrt() - 2
        return arb(2) ** s * 2 * arb.pi() * (1 + 1 / u0) ** 2 * u0 ** (3 - 2 * s) / (2 * s - 3)
    d = arb(3).sqrt() / 2; u0 = arb(Nc).sqrt() - 2 * d
    return 4 * arb.pi() * (1 + d / u0) ** 2 * u0 ** (3 - 2 * s) / (2 * s - 3)
T = tail(N, sl)
# controls of the tail formula (version 2, after the cross-family review): for N0 = N/10, N/2 the bound must dominate
# the absolute sum over (N0, N] PLUS a rigorous lower bound of what lies beyond N, and must not exceed that total by more than 10 %
def tail_lower(Nc, s):
    if lat == "fcc":
        v0 = arb(2 * Nc).sqrt() + 2
        return arb(2) ** s * 2 * arb.pi() * (1 - 1 / v0) ** 2 * v0 ** (3 - 2 * s) / (2 * s - 3)
    d = arb(3).sqrt() / 2; v0 = arb(Nc).sqrt() + 2 * d          # sum_{|x|^2 > N} |x|^(-2s) >= int_{|y| > sqrt N + d} (|y| + d)^(-2s) dy
    return 4 * arb.pi() * (1 - d / v0) ** 2 * v0 ** (3 - 2 * s) / (2 * s - 3)
cum = [arb(0)] * 2; cuts = [N // 10, N // 2]
for n in range(N // 10 + 1, N + 1):
    if r3[n]:
        w = r3[n] * (-sl * arb(n).log()).exp()
        for i, c in enumerate(cuts):
            if n > c: cum[i] = cum[i] + w
okt = True
for i, c in enumerate(cuts):
    Tc = tail(c, sl) if mut != "notail" else arb(0); need = cum[i] + tail_lower(N, sl)
    good = bool(Tc > need) and bool(Tc < need * arb("1.10") + (T - tail_lower(N, sl)))
    okt = okt and good
    print(f"tail control N0 = {c}: bound {float(Tc.mid()):.6e} >= absolute sum over (N0, N] + lower bound beyond N = {float(need.mid()):.6e}, and within 10 % -> {'PASS' if good else 'FAIL'}")
if not okt: sys.exit(1)
arcerr = L * rr * arb.pi() / M
print(f"N = {N}, primes with a phase: {len(tp)}, centre {sig0} + {t0} i, radius {r}, M = {M}")
print(f"L = {float(L.mid()):.6f}, tail T = {float(T.mid()):.6e}, arc term L r pi/M = {float(arcerr.mid()):.6e}", flush=True)
vals = []; least = None
for k in range(M):
    s = acb(sigma0, tt0) + rr * acb.exp_pi_i(acb(arb(2 * k) / M)); v = zn(s); vals.append(v)
    if not bool(s.real > sl - rr * arb("1e-20")):           # edge control (V3): L and the tail must be taken at the left edge
        print(f"FAIL at sample {k}: the sample lies left of the abscissa where L and the tail are evaluated"); sys.exit(1)
    a = abs(v); least = a if least is None or bool(a < least) else least
    if not bool(a - arcerr > T):
        print(f"FAIL at sample {k}: |Z_N| = {float(a.mid()):.6e} does not exceed arc term + tail"); sys.exit(1)
    if k % 8 == 0: print(f"  sample {k}: |Z_N| = {float(a.mid()):.6e}", flush=True)
wind = arb(0)
for k in range(M):
    q = vals[(k + 1) % M] / vals[k]
    if not bool(q.real > 0) and not (bool(q.imag > 0) or bool(q.imag < 0)):
        print("FAIL: ambiguous argument step"); sys.exit(1)
    wind += q.arg()
w = wind / (2 * arb.pi()); wi = round(float(w.mid()))
if not w.contains(wi) or float(w.rad()) > 0.1: print("FAIL: winding number not an integer ball"); sys.exit(1)
margin = least - arcerr - T
print(f"least |Z_N| on the samples = {float(least.mid()):.6e}; margin least - arc - tail >= {float(margin.lower()):.6e}")
print(f"winding number of Z_N = {wi}")
if wi >= 1:
    print(f"CERTIFIED: Z_chi has exactly {wi} zero(s) in |s - ({sig0} + {t0} i)| < {r}; real part > {float((sigma0 - rr).lower()):.6f}")
else:
    print("NO ZERO in this disc (winding number 0)"); sys.exit(3)
