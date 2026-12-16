"""P1 verifier [B], independent of cert.py and arblat.py (own theta routine, own tail bound, no Poisson, no dual).

BCT(tau), tau = (c/a)^2, conventional basis (1,0,0), (0,1,0), (1/2,1/2,c/2), scaled to covolume one by
sc = (4/tau)^{1/3} on squared norms. Completing squares:
    |x|^2 / sc = (x0 + x2/2)^2 + (x1 + x2/2)^2 + (tau/4) x2^2,
so, with C = pi t sc,
    theta(t) = sum_{k in Z} e^{-C tau k^2 / 4} f(C, k mod 2)^2,   f(C, d) = sum_{n in Z} e^{-C (n + d/2)^2}.
Rigorous truncation: f is summed over |n + d/2| <= N + 1/2 - d/2 (i.e. all z = n + d/2 with |z| < N + 1); the
remaining z satisfy |z| >= N + 1 and are N + 1 + j apart, so the tail is <= 2 e^{-C (N+1)^2} / (1 - e^{-2 C (N+1)}).
The outer sum over |k| <= K has tail <= Fmax^2 * 2 e^{-C' (K+1)^2} / (1 - e^{-2 C' (K+1)}), C' = C tau / 4,
Fmax = an upper bound of f(C, 0) and f(C, 1) (their certified balls' upper ends).
Energy, straight from the dictionary P0-D (no Poisson; the wide term is summed directly at small beta):
    W(L) = (theta_L(alpha) - 1) + (A2/A1) (theta_L(beta) - 1),
    r = rho/rho*, alpha = a r^{-2/3}, beta = r^{-2/3} / a, A2/A1 = u a^{-3/2}.
"""
import sys
from fractions import Fraction

from flint import arb, ctx, fmpq

ctx.prec = 900
PI = arb.pi()
EPS_BITS = 820


def tailgeo(C, z0):
    return 2 * (-C * z0 * z0).exp() / (1 - (-2 * C * z0).exp())


def f1(C, d, N):
    s = arb(0)
    for n in range(-N - 1, N + 1):
        z = arb(n) + arb(d) / 2
        if abs(float(z.mid())) < N + 1:
            s += (-C * z * z).exp()
    return s + tailgeo(C, arb(N + 1)) * arb("0 +/- 1") / 2 + tailgeo(C, arb(N + 1)) / 2  # ball [s, s + tail]


def nterms(C):
    """N with C (N+1)^2 >= EPS_BITS log 2 (float hint only; the tail bound is rigorous for any N)."""
    import math
    c = float(C.mid())
    return max(2, int(math.ceil(math.sqrt(EPS_BITS * math.log(2) / c))))


def theta1(tau, t):
    """theta_{BCT(tau)}(t) - 1 at covolume one; tau, t arb."""
    sc = (4 / tau) ** (arb(1) / 3)
    C = PI * t * sc
    Cp = C * tau / 4
    N = nterms(C)
    K = nterms(Cp)
    F0, F1 = f1(C, 0, N), f1(C, 1, N)
    Fmax = max(float(F0.upper()), float(F1.upper())) * (1 + 1e-30)
    s = arb(0)
    for k in range(-K, K + 1):
        F = F0 if k % 2 == 0 else F1
        s += (-Cp * k * k).exp() * F * F
    tail = arb(Fmax) ** 2 * tailgeo(Cp, arb(K + 1))
    return s + tail * arb("0 +/- 1") / 2 + tail / 2 - 1


def fq(x):
    return arb(fmpq(x.numerator, x.denominator))


def W(tau, a, r, u):
    a = arb(a)
    r = fq(r)
    alpha = a * r ** (arb(-2) / 3)
    beta = r ** (arb(-2) / 3) / a
    return theta1(tau, alpha) + fq(u) * a ** (arb(-3) / 2) * theta1(tau, beta)


def sgn(d):
    return "-" if d < 0 else ("+" if d > 0 else "?")


def tau_rat(ca):
    return Fraction(ca * ca).limit_denominator(10 ** 6)


SQ2 = arb(2).sqrt()
POINTS = [  # (label, a, rho/rho*, u, c/a quoted by the producer); tau0 rebuilt the same way (limit_denominator 1e6)
    ("P1", 16, Fraction(103, 100), Fraction(10), 1.192448579844),
    ("P2", 16, Fraction(1), Fraction(6, 5), 1.159650594012),
    ("P3", 40, Fraction(49, 50), Fraction(1, 10), 1.133877514166),
    ("P4", 24, Fraction(101, 100), Fraction(1), 1.277884742953),
    ("P5", 11, Fraction(5001, 5000), Fraction(1), 1.19908172829),
]
EXPECT = {"P1": "1032129/725863", "P2": "1134767/843825", "P3": "855489/665399", "P4": "1558045/954106",
          "P5": "229655/159727"}


def main():
    ok = True
    # sanity: Poisson-free self-consistency, theta_L(t) = t^{-3/2} theta_{L*}(1/t), L* = BCT(2/tau) (covolume one)
    for tq, t in ((Fraction(7, 5), Fraction(1, 20)), (Fraction(1), Fraction(1, 7)), (Fraction(2), Fraction(3, 10))):
        lhs = theta1(fq(tq), fq(t)) + 1
        rhs = fq(t) ** (arb(-3) / 2) * (theta1(fq(2 / tq), 1 / fq(t)) + 1)
        print(f"Poisson identity BCT({tq}) at t = {t}: overlap {lhs.overlaps(rhs)}, rel radius {float(lhs.rad() / lhs.mid()):.1e}")
        ok &= lhs.overlaps(rhs)
    print("\n25 certified signs, d = W(BCT(tau0)) - W(X), required '-':")
    for lab, a, r, u, ca in POINTS:
        t0 = tau_rat(ca)
        assert str(t0) == EXPECT[lab], (lab, t0)
        w0 = W(fq(t0), a, r, u)
        # constant-free energy for the relative gaps (same normalisation as cert_output.txt):
        # W - (A2/A1)(beta^{-3/2} - 1), beta^{-3/2} = a^{3/2} r
        w0f = w0 - fq(u) * arb(a) ** (arb(-3) / 2) * (arb(a) ** (arb(3) / 2) * fq(r) - 1)
        out = []
        for X, nm in ((fq(Fraction(2)), "FCC"), (fq(Fraction(1)), "BCC"), (SQ2, "mcc"),
                      (fq(t0 + Fraction(1, 100)), "+0.01"), (fq(t0 - Fraction(1, 100)), "-0.01")):
            d = w0 - W(X, a, r, u)
            s = sgn(d)
            ok &= s == "-"
            out.append(f"{nm} {s} (rel {float((d / w0f).mid()):+.3e}, rad {float(d.rad()):.0e})")
        print(f"  {lab} a={a} r={r} u={u} tau0={t0}: " + "; ".join(out))
    print("\nplanted faults (each must certify the REVERSE sign or fail):")
    # f1: the P1 lattice moved to a point on the FCC side (u = 1, r = 103/100): BCT must LOSE to FCC
    d = W(fq(tau_rat(1.192448579844)), 16, Fraction(103, 100), Fraction(1)) - W(fq(Fraction(2)), 16, Fraction(103, 100), Fraction(1))
    print(f"  f1 (16, 103/100, u=1) BCT(P1 tau0) - FCC: {sgn(d)} (must be +)"); ok &= sgn(d) == "+"
    # f2: P5's lattice at a = 10 (below a_c), same point: must lose to the better of FCC/BCC
    w = W(fq(tau_rat(1.19908172829)), 10, Fraction(5001, 5000), Fraction(1))
    d = w - W(fq(Fraction(2)), 10, Fraction(5001, 5000), Fraction(1))
    d2 = w - W(fq(Fraction(1)), 10, Fraction(5001, 5000), Fraction(1))
    print(f"  f2 (10, 5001/5000, 1) BCT(P5 tau0) - FCC: {sgn(d)}, - BCC: {sgn(d2)} (at least one must be +)")
    ok &= "+" in (sgn(d), sgn(d2))
    # f3: dictionary fault: wide term with A2/A1 = u (missing a^{-3/2}) at P4 -> the BCT(tau0) win vs FCC is no longer
    # certified (or reverses); shows the certificate is sensitive to the dictionary
    a, r, u = 24, Fraction(101, 100), Fraction(1)
    def Wbad(tau):
        A = arb(a); R = fq(r)
        return theta1(tau, A * R ** (arb(-2) / 3)) + fq(u) * theta1(tau, R ** (arb(-2) / 3) / A)
    t0 = fq(tau_rat(1.277884742953))
    sb = [sgn(Wbad(t0) - Wbad(X)) for X in (fq(Fraction(2)), fq(Fraction(1)), SQ2)]
    print(f"  f3 (dictionary fault at P4) signs vs FCC, BCC, mcc: {sb} (at least one must be + : fault detected)")
    ok &= "+" in sb
    print(f"\nVERDICT {'PASS' if ok else 'FAIL'}")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
