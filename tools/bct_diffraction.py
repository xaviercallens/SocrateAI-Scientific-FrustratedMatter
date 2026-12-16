"""Powder reflection positions of BCC, FCC, m.c.c. and other body-centred tetragonal (BCT) lattices.  Tier X.

Positions and multiplicities only: no intensities, no form factor, no peak broadening, one scatterer per lattice point.
BCT with axial ratio g = c/a, indices (h k l) with h + k + l even:  q = (2 pi / A) sqrt(h^2 + k^2 + l^2 / g^2),
conventional cell A x A x gA holding two particles, so at number density rho: A = (2 / (g rho))^(1/3).
BCC is g = 1 and FCC is g = sqrt(2) (its usual cubic indices are printed too).
The shells are enumerated twice, from the (h k l) rule and from the dual Gram matrix of a primitive cell; they must agree.
Run: python3 -I tools/bct_diffraction.py            Standard library only."""
import itertools
import math


def shells_hkl(g: float, n: int, hmax: int = 8) -> list[tuple[float, int, tuple[int, int, int]]]:
    """First n shells as (q * rho^(-1/3), multiplicity, representative hkl)."""
    cell = (2.0 / g) ** (1.0 / 3.0)
    pts = sorted((2 * math.pi / cell * math.sqrt(h * h + k * k + l * l / (g * g)), (h, k, l))
                 for h, k, l in itertools.product(range(-hmax, hmax + 1), repeat=3)
                 if (h + k + l) % 2 == 0 and (h, k, l) != (0, 0, 0))
    return group(pts)[:n]


def group(pts: list) -> list:
    out: list = []
    for q, idx in pts:
        if out and abs(out[-1][0] - q) < 1e-9 * q:
            out[-1][1] += 1
            out[-1][2] = max(out[-1][2], idx)
        else:
            out.append([q, 1, idx])
    return [tuple(s) for s in out]


def shells_gram(g: float, n: int, m: int = 8) -> list[tuple[float, int]]:
    """Same shells from the reciprocal basis of the primitive cell (independent of the extinction rule)."""
    a = (2.0 / g) ** (1.0 / 3.0)
    c = g * a
    b = [(-a / 2, a / 2, c / 2), (a / 2, -a / 2, c / 2), (a / 2, a / 2, -c / 2)]
    cross = lambda u, v: (u[1]*v[2] - u[2]*v[1], u[2]*v[0] - u[0]*v[2], u[0]*v[1] - u[1]*v[0])
    vol = sum(x * y for x, y in zip(b[0], cross(b[1], b[2])))
    assert abs(abs(vol) - 1) < 1e-12
    r = [tuple(x / vol for x in cross(b[(i + 1) % 3], b[(i + 2) % 3])) for i in range(3)]
    pts = sorted((2 * math.pi * math.dist((0, 0, 0), [sum(i[j] * r[j][d] for j in range(3)) for d in range(3)]), i)
                 for i in itertools.product(range(-m, m + 1), repeat=3) if i != (0, 0, 0))
    return [(q, mult) for q, mult, _ in group(pts)[:n]]


def axial_ratio(r: float) -> float:
    """c/a from r = q(110) / q(101), for 1 <= c/a <= sqrt(2): c/a = r / sqrt(2 - r^2)."""
    return r / math.sqrt(2 - r * r)


if __name__ == "__main__":
    mcc = 2 ** 0.25
    for name, g in (("BCC", 1.0), ("m.c.c.", mcc), ("FCC", math.sqrt(2)), ("BCT 1.1", 1.1), ("BCT 1.3", 1.3)):
        sh = shells_hkl(g, 8)
        for (q, mult, _), (q2, mult2) in zip(sh, shells_gram(g, 8)):
            assert mult == mult2 and abs(q - q2) < 1e-9 * q, "enumerations disagree"
        print(f"{name}: c/a = {g:.6f}")
        for q, mult, (h, k, l) in sh:
            cubic = f"  cubic ({h + k} {abs(h - k)} {l})" if name == "FCC" else ""
            print(f"  ({h} {k} {l})  mult {mult:2d}  q/q1 = {q / sh[0][0]:.4f}  q rho^(-1/3) = {q:.4f}{cubic}")
    # controls: inversion formula at the three named lattices; a wrong ratio must not give m.c.c.
    for g in (1.0, mcc, math.sqrt(2)):
        assert abs(axial_ratio(math.sqrt(2 / (1 + 1 / g ** 2))) - g) < 1e-12
    assert abs(axial_ratio(1.10) - mcc) > 0.02
    print("checks passed: two enumerations agree; c/a = r / sqrt(2 - r^2) recovered for BCC, m.c.c., FCC")
