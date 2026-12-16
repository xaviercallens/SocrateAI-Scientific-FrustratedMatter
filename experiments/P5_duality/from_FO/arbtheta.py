"""Rigorous (Arb) theta functions of body-centred tetragonal lattices BCT(A,C), A=a^2, C=c^2, covolume A sqrt(C)/2.
Norm form: |x|^2 = A(i^2+j^2) + C k^2, (i,j,k) in Z^3 u (Z+1/2)^3, hence for q-scale s > 0
   theta_BCT(s) = sum_x exp(-pi s |x|^2) = t3(sA)^2 t3(sC) + t2(sA)^2 t2(sC),
   t3(x) = sum_{n in Z} exp(-pi x n^2),  t2(x) = sum_{n in Z} exp(-pi x (n+1/2)^2).
Moments  mu_p^(h)(x) = sum_{n in Z+h/2} n^p exp(-pi x n^2), p in {0,2,4}, with enclosed tails:
for x >= x0 > 0 and N with  pi x (2N+1) >= 2 p/(N) + 1 the terms decrease geometrically with ratio <= 1/2 ... we use
the cruder, always valid bound below (tail_bound) and assert its hypothesis.
theta_m1 returns theta - 1 without cancellation (sum over non-zero vectors).
"""
from flint import arb, ctx
ctx.prec = 300
PI = arb.pi()

def tail_bound(x, p, m0):
    """Upper bound for 2*sum_{m >= m0} m^p exp(-pi x m^2) (m runs over m0, m0+1, ...; m0 > 0 real step 1).
    For m >= m0: term(m+1)/term(m) = (1+1/m)^p exp(-pi x (2m+1)) <= r := (1+1/m0)^p exp(-pi x (2 m0+1)).
    Requires r < 1; then tail <= 2 term(m0)/(1-r)."""
    xl = arb(x.lower()) if isinstance(x, arb) else arb(x)   # worst case = smallest x
    m0 = arb(m0)
    r = (1 + 1/m0) ** p * (-PI * xl * (2*m0 + 1)).exp()
    assert r < arb("0.5"), "tail ratio not < 1/2"
    return 2 * m0 ** p * (-PI * xl * m0 * m0).exp() / (1 - r)

def mu(x, p, h, N=None, skip0=False):
    """Enclosure of sum_{n in Z + h/2} n^p exp(-pi x n^2); skip0 drops n = 0 (only for h = 0)."""
    x = arb(x)
    if N is None:
        N = 6
        while True:
            try:
                tb = tail_bound(x, p, N + 1 + (0.5 if h else 0))
                if tb < arb(2) ** (-ctx.prec - 20) or N > 4000: break
            except AssertionError:
                pass
            N += 2
    s = arb(0)
    if h == 0:
        if p == 0 and not skip0: s += 1
        for n in range(1, N + 1):
            s += 2 * arb(n) ** p * (-PI * x * n * n).exp()
        tb = tail_bound(x, p, N + 1)
    else:
        for n in range(0, N + 1):
            v = arb(2*n + 1) / 2
            s += 2 * v ** p * (-PI * x * v * v).exp()
        tb = tail_bound(x, p, arb(2*N + 3) / 2)
    return s + arb(0, tb.upper())     # tail is in [0, tb]: enclose by +-tb (slightly wasteful, rigorous)

def theta_m1(s, A, C):
    """theta_BCT(A,C)(s) - 1 = sum over non-zero lattice vectors (no cancellation)."""
    sA, sC = arb(s) * A, arb(s) * C
    eA = mu(sA, 0, 0, skip0=True); eC = mu(sC, 0, 0, skip0=True)      # t3 - 1
    int_part = (2*eA + eA*eA) * (1 + eC) + eC                         # (1+eA)^2 (1+eC) - 1
    return int_part + mu(sA, 0, 1) ** 2 * mu(sC, 0, 1)

def dtheta(s, A, C):
    """d/ds theta_BCT(A,C)(s) = -pi * sum |x|^2 exp(-pi s |x|^2)."""
    sA, sC = arb(s) * A, arb(s) * C
    tot = arb(0)
    for h in (0, 1):
        m0A, m2A, m0C, m2C = mu(sA, 0, h), mu(sA, 2, h), mu(sC, 0, h), mu(sC, 2, h)
        tot += 2 * A * m2A * m0A * m0C + C * m0A * m0A * m2C
    return -PI * tot

T23 = arb(2).root(3)
LAT = {  # (A, C) at covolume one
    "BCC": (T23 * T23, T23 * T23),
    "FCC": (T23, 2 * T23),
    "mcc": (arb(2).sqrt(), arb(2)),
}
def bain(u):
    """Bain path at covolume one: C/A = u^2 (u = c/a), A^2 C = 4  =>  A = (4/u^2)^(1/3). u=1 BCC, 2^(1/4) mcc, sqrt2 FCC."""
    u = arb(u); A = (4 / (u * u)).root(3)
    return A, u * u * A

def D(a):
    """D(a) = theta_FCC(a) + theta_BCC(a) - 2 theta_mcc(a)  ( = T_a(FCC) - T_a(mcc) )."""
    return theta_m1(a, *LAT["FCC"]) + theta_m1(a, *LAT["BCC"]) - 2 * theta_m1(a, *LAT["mcc"])

def dD(a):
    return dtheta(a, *LAT["FCC"]) + dtheta(a, *LAT["BCC"]) - 2 * dtheta(a, *LAT["mcc"])
