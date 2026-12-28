#!/usr/bin/env python3
"""Independent numerical cross-validation (Tier [X]) for BornUniversalLift (Phase 10).

Stdlib-only verification of:
- Algebraic SO(2) Born rotation rotCS(c, s, u) = c*u + s*I_born(u)
- General (m, n) bipartite Bell matrix rotation law (bellEta, bellOmega)
- 6-cycle Braunstein-Caves complementarity circle S_{eta,6}^2 + S_{omega,6}^2 <= 27
  and monogamy (|S_{omega,6}| > 4 => |S_{eta,6}| < 4)
- Weighted 4-cycle below series-resistance threshold: S_{eta,w}^2 + S_{omega,w}^2 <= (u+v+t-w)^2.
"""

from __future__ import annotations

import math
import random
from typing import Sequence

from born_tlm_rigidity_check import BornVec, I_op, J_op, dot_H, eta, omega, rand_unit_born


def rot_cs(c: float, s: float, u: BornVec) -> BornVec:
    iu = I_op(u)
    return BornVec(
        c * u.x0 + s * iu.x0,
        c * u.x1 + s * iu.x1,
        c * u.xt0 + s * iu.xt0,
        c * u.xt1 + s * iu.xt1,
    )


def bell_eta(mat: Sequence[Sequence[float]], u: Sequence[BornVec], v: Sequence[BornVec]) -> float:
    return sum(mat[i][j] * eta(u[i], v[j]) for i in range(len(mat)) for j in range(len(mat[0])))


def bell_omega(mat: Sequence[Sequence[float]], u: Sequence[BornVec], v: Sequence[BornVec]) -> float:
    return sum(
        mat[i][j] * omega(u[i], J_op(v[j])) for i in range(len(mat)) for j in range(len(mat[0]))
    )


M6 = (
    (1.0, 1.0, 0.0),
    (0.0, 1.0, 1.0),
    (-1.0, 0.0, 1.0),
)


def m4_weights(u: float, v: float, t: float, w: float) -> tuple[tuple[float, float], tuple[float, float]]:
    return ((u, v), (t, -w))


def run_universal_lift_cross_validation(
    n_trials: int = 500, seed: int = 2026122810, tol: float = 1e-11
) -> dict[str, float]:
    rng = random.Random(seed)
    max_six_sq = 0.0
    max_w13_sq = 0.0
    m13 = m4_weights(1.0, 1.0, 1.0, 1.0 / 3.0)

    for _ in range(n_trials):
        u3 = [rand_unit_born(rng) for _ in range(3)]
        v3 = [rand_unit_born(rng) for _ in range(3)]
        se6 = bell_eta(M6, u3, v3)
        so6 = bell_omega(M6, u3, v3)
        sq6 = se6 * se6 + so6 * so6
        assert sq6 <= 27.0 + tol, f"6-cycle complementarity violated: {sq6}"
        if abs(so6) > 4.0 + 1e-9:
            assert abs(se6) < 4.0, f"6-cycle monogamy violated: |so6|={abs(so6)}, |se6|={abs(se6)}"
        max_six_sq = max(max_six_sq, sq6)

        # Verify exact SO(2) rotation law on random (3, 3) matrix
        ang = rng.uniform(-math.pi, math.pi)
        c, s = math.cos(ang), math.sin(ang)
        u3_rot = [rot_cs(c, s, x) for x in u3]
        assert math.isclose(bell_eta(M6, u3_rot, v3), c * se6 + s * so6, abs_tol=1e-11)
        assert math.isclose(bell_omega(M6, u3_rot, v3), c * so6 - s * se6, abs_tol=1e-11)

        # Weighted 4-cycle at threshold (1, 1, 1, 1/3): bound (8/3)^2 = 64/9
        sew = bell_eta(m13, u3[:2], v3[:2])
        sow = bell_omega(m13, u3[:2], v3[:2])
        sqw = sew * sew + sow * sow
        assert sqw <= (64.0 / 9.0) + tol, f"Weighted (1,1,1,1/3) circle violated: {sqw}"
        max_w13_sq = max(max_w13_sq, sqw)

    return {
        "n_trials": float(n_trials),
        "max_six_sq": max_six_sq,
        "max_w13_sq": max_w13_sq,
    }


if __name__ == "__main__":
    print(f"BORN_UNIVERSAL_LIFT_CROSSVAL_OK: {run_universal_lift_cross_validation()}")
