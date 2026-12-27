"""Track K library: periodic stackings of triangular layers (words in A, B, C), exact and in Arb.

A word s of period L is a tuple of letters 0, 1, 2 with s[i] != s[i+1] cyclically.
rho_k(s) = #{i : s[i] = s[i+k]} / L depends on k mod L only.
Geometry as experiments/P6_physical_implications/verify/p6lib.py (th_hcp): triangular layers of nearest-neighbour
distance d, layer spacing d*gam, unit density d^3 gam sqrt(3)/2 = 1; ideal gam = sqrt(2/3).
FAULT selects a deliberate error (see kcheck.py)."""
from fractions import Fraction
from itertools import product

from flint import acb, arb, ctx

ctx.prec = 500
FAULT = ""
I = acb(0, 1)


def words(period: int, neighbours_differ: bool = True) -> list[tuple[int, ...]]:
    """Words of the given period starting with A, B (0, 1), consecutive letters different cyclically.
    With neighbours_differ=False (mutant): every word starting with A."""
    out = []
    if not neighbours_differ:
        return [(0,) + rest for rest in product(range(3), repeat=period - 1)]
    for rest in product(range(3), repeat=period - 2):
        s = (0, 1) + rest
        if all(s[i] != s[(i + 1) % period] for i in range(period)):
            out.append(s)
    return out


def rho(s: tuple[int, ...]) -> list[Fraction]:
    """[rho_0, ..., rho_{L-1}]."""
    n = len(s)
    return [Fraction(sum(1 for i in range(n) if s[i] == s[(i + k) % n]), n) for k in range(n)]


def name(s: tuple[int, ...]) -> str:
    return "".join("ABC"[c] for c in s)


def parse(w: str) -> tuple[int, ...]:
    return tuple("ABC".index(c) for c in w)


def shifted(s: arb, c: arb) -> arb:
    """sum over n in Z of exp(-pi s (n + c)^2), by the Jacobi theta function theta_3(c | i/s) / sqrt(s)."""
    return acb(c).modular_theta(I / s)[2].real / s.sqrt()


def theta_stack(s: tuple[int, ...], t: arb, gam: arb) -> arb:
    """Sum of exp(-pi t |x|^2) over all sites seen from a site, averaged over the L layers of a period."""
    n = len(s)
    s3 = arb(3).sqrt()
    d = (2 / (s3 * gam)).root(3)
    sx, sy = t * d ** 2, 3 * t * d ** 2
    sz = t * (n * d * gam) ** 2
    third = arb(0) if FAULT == "no_shift" else arb(1) / 3
    same = shifted(sx, arb(0)) * shifted(sy, arb(0)) + shifted(sx, arb(1) / 2) * shifted(sy, arb(1) / 2)
    other = shifted(sx, arb(0)) * shifted(sy, third) + shifted(sx, arb(1) / 2) * shifted(sy, arb(1) / 2 + third)
    r = rho(s)
    tot = arb(0)
    for j in range(n):
        layer = shifted(sz, arb(j) / n)                  # layers at distance j, j + L, j - L, ...
        rj = arb(r[j].numerator) / r[j].denominator
        if FAULT == "rho_swapped":
            rj = 1 - rj
        tot += layer * (rj * same + (1 - rj) * other)
    return tot


def energy(s: tuple[int, ...], a, r, gam: arb, u=1) -> arb:
    """Energy per particle in units of A1, up to the structure-independent constant, for
    v = exp(-pi a x^2) + u a^(-3/2) exp(-pi x^2 / a) at density r rho* (same convention as p6lib.w_hcp without const)."""
    a, c = arb(a), arb(r) ** (arb(2) / 3)
    amp = arb(u) / (a * a.sqrt())
    return ((theta_stack(s, a / c, gam) - 1) + amp * (theta_stack(s, 1 / (a * c), gam) - 1)) / 2
