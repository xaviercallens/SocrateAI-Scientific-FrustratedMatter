"""P1 step 5 [B]: certified comparisons (python-flint Arb) at selected (a, rho/rho*, u) points.

Energy (dictionary P0-D, constant dropped, divided by A1), covolume-one lattice L, r = rho/rho* (rational):
    W(L) = (theta_L(alpha) - 1) + u_eff (theta_{L*}(q) - 1),   alpha = a r^(-2/3), q = 1/beta = a r^(2/3), u_eff = u r.
Two lattices are compared at the same point, so the lattice-independent constant A2 (q^(3/2) - 1) cancels.
BCT(tau), tau = (c/a)^2: Gram G(tau) = [[1,0,1/2],[0,1,1/2],[1/2,1/2,(2+tau)/4]] (det tau/4), covolume one after the
scale sc = (tau/4)^(-1/3); BCC = BCT(1), FCC = BCT(2), m.c.c. = BCT(sqrt2). Duality: BCT(tau)* = BCT(2/tau) up to
rotation (c/a -> sqrt2/(c/a)); checked here in Arb against the explicit dual Gram of P0's arblat for rational tau.

theta_{BCT(tau)}(t) - 1 = sum over 0 < |x|_inf <= K, grouped by (n1, m) with 4 Q(x) = n1 + tau m, plus the rigorous
tail of arblat (Q(x) >= mu |x|^2 with mu a certified rational lower bound of lambda_min(G(tau_lo)), tau_lo <= tau
rational; G(tau) - G(tau_lo) = diag(0, 0, (tau - tau_lo)/4) is PSD so the bound transfers).

Usage: python -I cert.py
Prints, per point, the certified signs of W(BCT(tau0)) - W(X) for X in FCC, BCC, m.c.c. (and two arc neighbours), and the
planted controls that must certify the REVERSE sign. VERDICT PASS iff every intended comparison is certified with the
intended sign and every cross-check overlaps.
"""
import math
import os
import sys
from fractions import Fraction

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "P0_bridge"))
from flint import arb, fmpq, fmpq_mat, ctx  # noqa: E402
import arblat  # noqa: E402

ctx.prec = 256
PI = arb.pi()
BITS = 230
_cnt = {}


def counts(K):
    """{(n1, m): count} over 0 < |x|_inf <= K, 4 Q = n1 + tau m with n1 = 4(x0^2 + x1^2 + x0 x2 + x1 x2) + 2 x2^2, m = x2^2."""
    if K in _cnt:
        return _cnt[K]
    c = {}
    r = range(-K, K + 1)
    for x0 in r:
        for x1 in r:
            for x2 in r:
                if x0 == 0 and x1 == 0 and x2 == 0:
                    continue
                k = (4 * (x0 * x0 + x1 * x1 + x0 * x2 + x1 * x2) + 2 * x2 * x2, x2 * x2)
                c[k] = c.get(k, 0) + 1
    _cnt[K] = c
    return c


_mu = {}


def mu_of(tau_lo):
    if tau_lo not in _mu:
        h = fmpq(1, 2)
        G = fmpq_mat(3, 3, [1, 0, h, 0, 1, h, h, h, (2 + tau_lo) / 4])
        _mu[tau_lo] = arblat.certified_mu(G)
    return _mu[tau_lo]


def S(tau, tau_lo, t):
    """Certified theta_{BCT(tau)}(t) - 1 at covolume one. tau: arb (exact rational or a ball), tau_lo <= tau rational."""
    # tau_lo <= tau is guaranteed by lat(): tau_lo = tau exactly for rational tau, and 1414/1000 < sqrt2 is certified there
    t = arb(t)
    sc = (tau / 4) ** (arb(-1) / 3)
    mu = mu_of(tau_lo)
    c = PI * t * sc * arb(mu)
    tf = float(tau.mid())
    # leading exponent hint (float, only used to choose K; the tail bound below is rigorous)
    lead = float((PI * t * sc).mid()) * min(1.0, (2 + tf) / 4, 0.5 + tf / 4 - 0.0)
    K = max(2, int(math.ceil(math.sqrt((BITS * math.log(2) + lead) / float(c.mid())))) - 1)
    s = arb(0)
    for (n1, m), k in counts(K).items():
        s += k * (-PI * t * sc * (arb(n1) + tau * m) / 4).exp()
    K1 = arb(K + 1)
    T = 6 * (-c * K1 * K1).exp() / (1 - (-c * K1).exp()) * (1 + (PI / c).sqrt()) ** 2
    return s + arblat.ball01(T)


def lat(name):
    """(tau as arb, tau_lo rational, dual tau as arb, dual tau_lo)."""
    if name == "mcc":
        r2 = arb(2).sqrt()
        assert r2 - arb(fmpq(1414, 1000)) > 0  # certified tau_lo < tau
        return r2, fmpq(1414, 1000), r2, fmpq(1414, 1000)
    tq = fmpq(name.numerator, name.denominator) if isinstance(name, Fraction) else fmpq(name)
    return arb(tq), tq, arb(2 / tq), 2 / tq


def W(name, a, r, u):
    tau, tlo, taud, tdlo = lat(name)
    r = arb(fmpq(r.numerator, r.denominator))
    alpha = arb(a) * r ** (arb(-2) / 3)
    q = arb(a) * r ** (arb(2) / 3)
    ueff = arb(fmpq(u.numerator, u.denominator)) * r
    return S(tau, tlo, alpha) + ueff * S(taud, tdlo, q)


def sign(d):
    if d > 0:
        return "+"
    if d < 0:
        return "-"
    return "?"


def tau_rat(ca):
    return Fraction(ca * ca).limit_denominator(10 ** 6)


# ---------------------------------------------------------------- cross-check of S against arblat (rational tau)
ok_all = True
print("cross-check S(tau, t) vs arblat.Lat (direct and explicit dual Gram):")
for tq, t in ((Fraction(7, 5), 16), (Fraction(3, 2), 11), (Fraction(9, 7), 40), (Fraction(2), 10)):
    L = arblat.bct(fmpq(tq.numerator, tq.denominator))
    s1 = S(*lat(tq)[:2], arb(t))
    s2 = L.theta1(arb(t))
    s3 = S(*lat(tq)[2:], arb(t))
    s4 = L.theta1(arb(t), dual=True)
    ov = s1.overlaps(s2) and s3.overlaps(s4)
    ok_all &= ov
    print(f"  tau = {tq}, t = {t}: direct overlap {s1.overlaps(s2)}, dual (BCT(2/tau) vs explicit L*) overlap {s3.overlaps(s4)}; "
          f"rel. radius {float((s1.rad() / s1.mid())):.1e}")

# ---------------------------------------------------------------- selected points
# (label, a, rho/rho*, u, c/a of the float minimiser at that point (p1scan point ... 100 5), expected best)
POINTS = [
    ("P1", 16, Fraction(103, 100), Fraction(10), 1.192448579844),
    ("P2", 16, Fraction(1), Fraction(6, 5), 1.159650594012),
    ("P3", 40, Fraction(98, 100), Fraction(1, 10), 1.133877514166),
    ("P4", 24, Fraction(101, 100), Fraction(1), 1.277884742953),
    ("P5", 11, Fraction(10002, 10000), Fraction(1), 1.19908172829),
]
print("\ncertified comparisons, d_X = W(BCT(tau0)) - W(X), intended sign '-' (BCT(tau0) strictly lower):")
for lab, a, r, u, ca in POINTS:
    t0 = tau_rat(ca)
    w0 = W(t0, a, r, u)
    res = []
    for X, nm in ((Fraction(2), "FCC"), (Fraction(1), "BCC"), ("mcc", "mcc"),
                  (t0 + Fraction(1, 100), "tau0+0.01"), (t0 - Fraction(1, 100), "tau0-0.01")):
        d = w0 - W(X, a, r, u)
        sg = sign(d)
        ok_all &= sg == "-"
        res.append(f"{nm}: {sg} (rel {float((d / w0).mid()):+.3e})")
    print(f"  {lab}: a = {a}, rho/rho* = {r}, u = {u} (A2/A1 = {float(u) * a ** -1.5:.4e}), tau0 = (c/a)^2 = {t0} "
          f"(c/a = {math.sqrt(t0):.6f}); " + "; ".join(res))

print("\nplanted controls (must certify the REVERSE sign '+': the BCT lattice is NOT below the grid minimiser):")
CTRL = [
    ("C1", 16, Fraction(103, 100), Fraction(1), tau_rat(1.192448579844), Fraction(2), "FCC"),   # grid: FCC
    ("C2", 16, Fraction(97, 100), Fraction(1), tau_rat(1.192448579844), Fraction(1), "BCC"),    # grid: BCC (dual side)
    ("C3", 10, Fraction(1), Fraction(1), Fraction(7, 5), Fraction(2), "FCC"),                    # T3 side, a < a_c
    ("C4", 10, Fraction(1), Fraction(1), Fraction(7, 5), Fraction(1), "BCC"),
]
for lab, a, r, u, tq, X, nm in CTRL:
    d = W(tq, a, r, u) - W(X, a, r, u)
    sg = sign(d)
    ok_all &= sg == "+"
    print(f"  {lab}: a = {a}, rho/rho* = {r}, u = {u}: W(BCT({tq})) - W({nm}) sign {sg} (rel {float((d / W(X, a, r, u)).mid()):+.3e})")
d = W(Fraction(2), 10, Fraction(1), Fraction(1)) - W(Fraction(1), 10, Fraction(1), Fraction(1))
print(f"  C5 (duality tie, must CONTAIN 0): a = 10, rho = rho*, u = 1: W(FCC) - W(BCC) contains 0: {d.contains(0)}, "
      f"radius {float(d.rad()):.1e}")
ok_all &= d.contains(0)
print(f"\nVERDICT {'PASS' if ok_all else 'FAIL'}")
