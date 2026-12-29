"""Pytest verification for Phase 11 quantum-operator, finite-T, and Josephson physical bridge."""

import math
import sys
from pathlib import Path

TOOLS_DIR = Path(__file__).resolve().parents[1] / "experiments" / "EPR_born_chsh" / "tools"
sys.path.insert(0, str(TOOLS_DIR))

import born_physics_demo as phys  # noqa: E402


def test_exact_4x4_singlet_complementarity_circle_and_monogamy():
    rho = phys.singlet_projector()
    s2 = math.sqrt(2.0)
    for theta in (0.0, 0.4, 1.0, math.pi / 2.0, 2.2):
        s_eta, s_omega = phys.quantum_chsh_quadratures(
            rho, theta, theta + 0.5 * math.pi, 0.25 * math.pi, -0.25 * math.pi
        )
        assert math.isclose(s_eta, 2.0 * s2 * math.cos(theta), abs_tol=1e-12)
        assert math.isclose(s_omega, -2.0 * s2 * math.sin(theta), abs_tol=1e-12)
        assert math.isclose(s_eta * s_eta + s_omega * s_omega, 8.0, abs_tol=1e-12)
        if abs(s_omega) > 2.0 + 1e-9:
            assert abs(s_eta) < 2.0


def test_finite_temperature_heisenberg_phase_hierarchy():
    res = phys.run_physical_benchmarks()
    t_bell = res["T_bell_over_J"]
    t_ent = res["T_ent_over_J"]
    assert 1.68 < t_bell < 1.70
    assert 3.63 < t_ent < 3.65
    assert t_bell < t_ent

    # Mid-window T = 2.5 J: strictly entangled (C > 0) yet strictly Bell-local (S^2 <= 4)
    rho_mid = phys.heisenberg_thermal_rho(2.5)
    s_eta, s_omega = phys.quantum_chsh_quadratures(
        rho_mid, 0.0, 0.5 * math.pi, 0.25 * math.pi, -0.25 * math.pi
    )
    x_mid = math.exp(-4.0 / 2.5)
    v_mid = (1.0 - x_mid) / (1.0 + 3.0 * x_mid)
    assert 1.0 / 3.0 < v_mid < 1.0 / math.sqrt(2.0)
    assert s_eta * s_eta + s_omega * s_omega < 4.0


def test_josephson_pi_ring_inductance_bifurcation_and_open_flux():
    res = phys.run_physical_benchmarks()
    for n_arms, key in ((2, "3_junction_pi_ring"), (3, "4_junction_pi_ring"), (5, "6_junction_pi_ring")):
        d = res["josephson"][key]
        # Below critical alpha_c = 1/(m-1): zero spontaneous circulating supercurrent, collinear energy exact
        assert d["I_below_crit"] < 1e-6
        assert math.isclose(d["E_below"], -(n_arms - 0.8 * d["alpha_c"]), abs_tol=1e-9)
        # Above critical alpha_c: strict nonzero spontaneous supercurrent & strictly lower than collinear state
        e_collinear_above = -(n_arms - 1.5 * d["alpha_c"])
        assert d["I_above_crit"] > 0.1
        assert d["E_above"] < e_collinear_above - 1e-2

    # Open flux Phi = pi/2: nonzero supercurrent even well below alpha_c = 1/3
    _, i_open = phys.josephson_ring_ground_energy([1.0, 1.0, 1.0, 0.05], 0.5 * math.pi)
    assert abs(i_open) > 1e-2
