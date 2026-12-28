"""Pytest cross-validation for BornTLM (Phase 8) & BornRigidity (Phase 9)."""

import math
import sys
from pathlib import Path

TOOLS_DIR = Path(__file__).resolve().parents[1] / "experiments" / "EPR_born_chsh" / "tools"
sys.path.insert(0, str(TOOLS_DIR))

import born_tlm_rigidity_check as chk  # noqa: E402


def test_para_quaternionic_born_triple():
    v = chk.BornVec(0.3, -0.4, 0.5, 0.7)
    ii = chk.I_op(chk.I_op(v))
    assert math.isclose(ii.x0, -v.x0) and math.isclose(ii.xt1, -v.xt1)
    kk = chk.K_op(chk.K_op(v))
    assert kk == v
    ij = chk.I_op(chk.J_op(v))
    ji = chk.J_op(chk.I_op(v))
    assert math.isclose(ij.x0, -ji.x0) and math.isclose(ij.xt0, -ji.xt0)
    assert math.isclose(chk.dot_H(v, chk.I_op(v)), 0.0, abs_tol=1e-12)


def test_symplectic_tlm_strict_contraction_witness():
    u0 = chk.BornVec(1.0, 0.0, 0.0, 0.0)
    u1 = chk.BornVec(0.0, 1.0, 0.0, 0.0)
    v0 = chk.BornVec(0.6, 0.0, 0.8, 0.0)
    v1 = chk.BornVec(-0.6, 0.0, 0.8, 0.0)
    chk.check_trial_bounds(u0, u1, v0, v1, beta=1.0)
    c00, c01 = chk.eta(u0, v0), chk.eta(u0, v1)
    w00, w01 = chk.omega(u0, chk.J_op(v0)), chk.omega(u0, chk.J_op(v1))
    rad_real = math.sqrt((1.0 - c00 * c00) * (1.0 - c01 * c01))
    rad_herm = math.sqrt(
        max(0.0, 1.0 - c00 * c00 - w00 * w00) * max(0.0, 1.0 - c01 * c01 - w01 * w01)
    )
    assert math.isclose(rad_real, 9.0 / 25.0, abs_tol=1e-12)
    assert math.isclose(rad_herm, 0.0, abs_tol=1e-12)
    assert rad_herm < rad_real


def test_complementarity_circle_and_asymmetric_rigidity_witnesses():
    # Exact complementarity circle attainment for multiple angles
    s2 = math.sqrt(2.0)
    v0 = chk.BornVec(0.0, 0.0, 1.0 / s2, 1.0 / s2)
    v1 = chk.BornVec(0.0, 0.0, 1.0 / s2, -1.0 / s2)
    for theta in [0.0, 0.4, math.pi / 4.0, math.pi / 2.0, 2.1]:
        u0 = chk.BornVec(math.cos(theta), 0.0, -math.sin(theta), 0.0)
        u1 = chk.BornVec(0.0, math.cos(theta), 0.0, -math.sin(theta))
        s_eta = chk.born_chsh(u0, u1, v0, v1)
        s_omega = chk.born_symp_chsh(u0, u1, v0, v1)
        assert math.isclose(s_eta, 2.0 * s2 * math.cos(theta), abs_tol=1e-12)
        assert math.isclose(s_omega, 2.0 * s2 * math.sin(theta), abs_tol=1e-12)
        assert math.isclose(s_eta * s_eta + s_omega * s_omega, 8.0, abs_tol=1e-12)

    # Exact asymmetric CHSH attainment & self-testing overlap H(v0,v1) = (beta^2-1)/(beta^2+1)
    u0 = chk.BornVec(1.0, 0.0, 0.0, 0.0)
    u1 = chk.BornVec(0.0, 1.0, 0.0, 0.0)
    for beta in [0.25, 0.5, 1.0, 2.0, 4.0]:
        r = math.sqrt(1.0 + beta * beta)
        vb0 = chk.BornVec(0.0, 0.0, beta / r, 1.0 / r)
        vb1 = chk.BornVec(0.0, 0.0, beta / r, -1.0 / r)
        s_b = chk.born_asym_chsh(beta, u0, u1, vb0, vb1)
        assert math.isclose(s_b, 2.0 * r, abs_tol=1e-12)
        assert math.isclose(chk.dot_H(vb0, vb1), (beta * beta - 1.0) / (beta * beta + 1.0), abs_tol=1e-12)
        assert math.isclose(chk.dot_H(u0, u1), 0.0, abs_tol=1e-12)
        assert math.isclose(chk.born_asym_symp_chsh(beta, u0, u1, vb0, vb1), 0.0, abs_tol=1e-12)


def test_seeded_random_born_quadruples_500_trials():
    summary = chk.run_cross_validation(n_trials=500, seed=20261228)
    assert summary["n_trials"] == 500.0
    assert summary["max_circle"] <= 8.0 + 1e-11
    assert summary["max_asym_ratio"] <= 1.0 + 1e-11
