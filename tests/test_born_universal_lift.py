"""Pytest cross-validation for BornUniversalLift (Phase 10)."""

import math
import sys
from pathlib import Path

TOOLS_DIR = Path(__file__).resolve().parents[1] / "experiments" / "EPR_born_chsh" / "tools"
sys.path.insert(0, str(TOOLS_DIR))

import born_tlm_rigidity_check as base  # noqa: E402
import born_universal_lift_check as lift  # noqa: E402


def test_six_cycle_exact_circle_orbit_and_monogamy():
    # Optimal Braunstein-Caves 6-cycle angles along path v0(0)-u0(pi/6)-v1(pi/3)-u1(pi/2)-v2(2pi/3)-u2(5pi/6)
    u = [
        base.BornVec(math.cos((2 * k + 1) * math.pi / 6.0), math.sin((2 * k + 1) * math.pi / 6.0), 0.0, 0.0)
        for k in range(3)
    ]
    v = [
        base.BornVec(0.0, 0.0, math.cos(k * math.pi / 3.0), math.sin(k * math.pi / 3.0))
        for k in range(3)
    ]
    c_val = 3.0 * math.sqrt(3.0)
    assert math.isclose(lift.bell_eta(lift.M6, u, v), c_val, abs_tol=1e-12)
    assert math.isclose(lift.bell_omega(lift.M6, u, v), 0.0, abs_tol=1e-12)

    # Full SO(2) circle orbit attainment: (c*C, -s*C)
    for c, s in [(1.0, 0.0), (0.6, 0.8), (0.0, 1.0), (-0.8, 0.6)]:
        u_rot = [lift.rot_cs(c, s, x) for x in u]
        se = lift.bell_eta(lift.M6, u_rot, v)
        so = lift.bell_omega(lift.M6, u_rot, v)
        assert math.isclose(se, c * c_val, abs_tol=1e-12)
        assert math.isclose(so, -s * c_val, abs_tol=1e-12)
        assert math.isclose(se * se + so * so, 27.0, abs_tol=1e-12)
        if abs(so) > 4.0:
            assert abs(se) < 4.0


def test_weighted_four_cycle_below_threshold_circle():
    # (u, v, t, w) = (1, 1, 1, 1/3) achieves 8/3 with omega = 0 and orbits to (8/3)^2 = 64/9
    m13 = lift.m4_weights(1.0, 1.0, 1.0, 1.0 / 3.0)
    u = [base.BornVec(1.0, 0.0, 0.0, 0.0), base.BornVec(1.0, 0.0, 0.0, 0.0)]
    v = [base.BornVec(0.0, 0.0, 1.0, 0.0), base.BornVec(0.0, 0.0, 1.0, 0.0)]
    assert math.isclose(lift.bell_eta(m13, u, v), 8.0 / 3.0, abs_tol=1e-12)
    u_rot = [lift.rot_cs(3.0 / 5.0, 4.0 / 5.0, x) for x in u]
    se = lift.bell_eta(m13, u_rot, v)
    so = lift.bell_omega(m13, u_rot, v)
    assert math.isclose(se * se + so * so, 64.0 / 9.0, abs_tol=1e-12)


def test_seeded_random_universal_lift_500_trials():
    res = lift.run_universal_lift_cross_validation(n_trials=500, seed=2026122810)
    assert res["n_trials"] == 500.0
    assert res["max_six_sq"] <= 27.0 + 1e-11
    assert res["max_w13_sq"] <= (64.0 / 9.0) + 1e-11
