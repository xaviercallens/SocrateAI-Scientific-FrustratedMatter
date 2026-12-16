"""P6 verifier library, written from the definitions in the article (Section 3 and Section 7), Arb balls throughout.
Units: lengths in units of rho^(-1/3) for the unit-covolume lattice; energies per particle in units of A1.
BCT(g): conventional cell A x A x gA with a body centre, A^3 g / 2 = 1.  Theta series by one-dimensional Jacobi thetas
(Arb modular_theta, rigorous).  The dual is built from its own definition (h+k+l even), never by swapping names.
FAULT selects a deliberate error (see p6check.py)."""
from flint import arb, acb, arb_mat, ctx
ctx.prec = 500
FAULT = ""
ONE, I = arb(1), acb(0, 1)
PI = arb.pi()


def jac(s, z=0):
    """(theta2, theta3, theta4)(z | i s) = sums of exp(-pi s n^2) with the usual shifts; s > 0."""
    s = s / PI if FAULT == "no_pi" else s
    _, t2, t3, t4 = acb(z).modular_theta(I * s)
    return t2.real, t3.real, t4.real


def edge(g):
    return (arb(2) / g).root(3)


def th_direct(g, t):
    """theta_L(t) for L = BCT(g): all-integer points plus all-half-integer points."""
    A = edge(g)
    x, z = jac(t * A ** 2), jac(t * (A * g) ** 2)
    return x[1] ** 2 * z[1] + x[0] ** 2 * z[0]


def th_dual(g, t):
    """theta_{L*}(t): points (h/A, k/A, l/(gA)), h + k + l even."""
    if FAULT == "dual_not_used":
        return th_direct(g, t)
    A = edge(g)
    x, z = jac(t / A ** 2), jac(t / (A * g) ** 2)
    return (x[1] ** 2 * z[1] + x[2] ** 2 * z[2]) / 2


BCC, FCC, MCC = ONE, arb(2).sqrt(), arb(2).root(4)
if FAULT == "swap":
    BCC, FCC = FCC, BCC


def scales(a, r):
    """alpha = rho^(-2/3)/(pi s1^2), q = pi s2^2 rho^(2/3), and q^(3/2)/a^(3/2), at rho = r rho*, s2/s1 = a."""
    e = arb(1) / 3 if FAULT == "density_exponent" else arb(2) / 3
    f = arb(r) ** e
    return a / f, a * f, (f * f.sqrt())


def w(g, a, r=1, u=1):
    """Lattice-dependent part of the energy per particle (dictionary (2), divided by 2)."""
    al, q, jacob = scales(arb(a), arb(r))
    half = ONE if FAULT == "no_half" else ONE / 2
    return half * ((th_direct(g, al) - 1) + arb(u) * jacob * (th_dual(g, q) - 1))


def amp(a, u=1):
    return arb(u) / (arb(a) if FAULT == "amp_exponent" else arb(a) * arb(a).sqrt())


def const(a, r=1, u=1):
    """A2 (q^(3/2) - 1) / 2, the structure-independent term."""
    _, q, _ = scales(arb(a), arb(r))
    return amp(a, u) * (q * q.sqrt() - 1) / 2


def direct_bct(g, a, r=1, u=1):
    """Energy per particle by summing v(r) over L, no Poisson step in the lattice sum."""
    a, r = arb(a), arb(r)
    c = r ** (arb(2) / 3)
    return ((th_direct(g, a / c) - 1) + amp(a, u) * (th_direct(g, 1 / (a * c)) - 1)) / 2


def th_hcp(t, gam):
    """Sum of exp(-pi t |x|^2) over all sites seen from a site of the hexagonal close packing, unit density.
    gam = layer spacing / nearest neighbour distance in the plane; ideal sqrt(2/3).
    Density: one site per area d^2 sqrt(3)/2 per layer, so d^3 gam sqrt(3)/2 = 1."""
    s3 = arb(3).sqrt()
    d = (2 / (s3 * gam)).root(3)
    sx, sy, sz = t * d ** 2, 3 * t * d ** 2, t * (2 * d * gam) ** 2

    def shifted(s, c):                      # sum_n exp(-pi s (n + c)^2) by Poisson in one dimension
        return acb(c).modular_theta(I / s)[3 - 1].real / s.sqrt()
    c = arb(0) if FAULT == "hcp_shift" else arb(1) / 3
    same = shifted(sx, arb(0)) * shifted(sy, arb(0)) + shifted(sx, arb(1) / 2) * shifted(sy, arb(1) / 2)
    other = shifted(sx, arb(0)) * shifted(sy, c) + shifted(sx, arb(1) / 2) * shifted(sy, arb(1) / 2 + c)
    return same * shifted(sz, arb(0)) + other * shifted(sz, arb(1) / 2)


def w_hcp(a, r, gam, u=1):
    c = arb(r) ** (arb(2) / 3)
    a = arb(a)
    return ((th_hcp(a / c, gam) - 1) + amp(a, u) * (th_hcp(1 / (a * c), gam) - 1)) / 2 - const(a, r, u)


def rings(g, n):
    """First n rings (|G|, multiplicity) of the reciprocal lattice from the inverse of a primitive basis."""
    A = edge(g)
    h, c = A / 2, A * g / 2
    B = arb_mat([[-h, h, c], [h, -h, c], [h, h, -c]])
    R = B.inv().transpose()
    if FAULT == "dual_not_used":
        R = B
    pts = []
    M = 6                                   # |n_i| = |G . b_i| <= |G| |b_i| < 4 for the rings listed
    for i in range(-M, M + 1):
        for j in range(-M, M + 1):
            for k in range(-M, M + 1):
                if (i, j, k) == (0, 0, 0) or (FAULT == "half_multiplicity" and (i, j, k) < (0, 0, 0)):
                    continue
                v = [i * R[0, m] + j * R[1, m] + k * R[2, m] for m in range(3)]
                n2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2]      # not v ** 2: that returns nan for a ball around 0
                assert n2.is_finite() and n2 > 0
                pts.append(n2.sqrt())
    pts.sort(key=lambda x: float(x.mid()))
    out = []
    for p in pts:
        if out and out[-1][0].overlaps(p):
            out[-1][1] += 1
        else:
            assert not out or out[-1][0] < p
            out.append([p, 1])
        if len(out) > n:
            break
    return out[:n]


def bain_min(a, r=1, u=1, n=48):
    """Best interior local minimum of w on 1 < c/a < sqrt2 (midpoint arithmetic, tier X); returns g or None."""
    f = lambda g: w(arb(g), a, r, u).mid()
    gs = [1 + (2 ** .5 - 1) * k / n for k in range(1, n)]
    v = [f(g) for g in gs]
    best = None
    for k in range(1, len(gs) - 1):
        if v[k] < v[k - 1] and v[k] <= v[k + 1]:
            lo, hi = gs[k - 1], gs[k + 1]
            for _ in range(32):
                p, q = lo + .382 * (hi - lo), lo + .618 * (hi - lo)
                if f(p) < f(q):
                    hi = q
                else:
                    lo = p
            g = (lo + hi) / 2
            if best is None or f(g) < f(best):
                best = g
    return best


def is_bct(a, r=1, u=1):
    """True if some BCT(g), 1 < g < sqrt2, is certified below BCC and FCC (Arb strict inequality)."""
    g = bain_min(a, r, u)
    if g is None:
        return False
    x = w(arb(g), a, r, u)
    return bool(x < w(ONE, a, r, u)) and bool(x < w(arb(2).sqrt(), a, r, u))
