"""P1 verifier (Tier X): size of the two-phase (common tangent) regions at the first-order strip edges.

P1 maps the lattice minimiser at FIXED density. At T = 0 and fixed mean density, a mixture of two lattices at densities
r1 < r < r2 can beat every single lattice (convex envelope of the energy density f(r) = r e(r)). This script measures,
at y = 0 for each a with a strip, the slope jump Delta of f at each edge and the curvature kappa of f, and reports the
common-tangent width Delta / kappa next to the strip width. Restored constant: 2 e / A1 = V + (A2/A1)(a^{3/2} r - 1).
Units: f in rho* A1 / 2, r = rho/rho*.
"""
import math
import sys

sys.path.insert(0, __import__("os").path.dirname(__file__))
import indep_float as m  # noqa: E402


def V_branch(kind, a, x, y):
    if kind == "B":
        return m.energy_fast(m.GB, a, x, y)
    if kind == "F":
        return m.energy_fast(m.GF, a, x, y)
    (tb, V), _, _ = m.interior_arc_min(a, x, y)
    return V


def dV_dr(kind, a, x, y, h=1e-7):
    # only the lattice part is differentiated (the restored constant is the same for both branches);
    # at a crossing V1 = V2, so the slope jump of f = r (V + const) is Delta = r (V1' - V2')
    r = 10 ** x
    xp, xm = math.log10(r * (1 + h)), math.log10(r * (1 - h))
    return (V_branch(kind, a, xp, y) - V_branch(kind, a, xm, y)) / (2 * h * r)


for a in (11, 16, 24, 40):
    y = 0.0
    xb, (e1, e2), gb, tb = m.strip_edges(a, y)
    kappa = 2 * 10 ** y  # f'' = 2 (A2/A1) a^{3/2} = 2u from the restored constant (lattice parts are ~1e-20 or smaller)
    out = []
    for xe, (k1, k2) in ((e1, ("B", "T")), (e2, ("T", "F"))):
        r = 10 ** xe
        d = abs(r * (dV_dr(k1, a, xe, y) - dV_dr(k2, a, xe, y)))
        out.append(d / kappa)
    w_r = 10 ** e2 - 10 ** e1
    print(f"a={a}, y=0: strip width in r {w_r:.3e}; common-tangent widths at the two edges (Delta f'/f'') "
          f"{out[0]:.1e}, {out[1]:.1e}; ratio to strip width {max(out) / w_r:.1e}")
