#!/usr/bin/env python3
"""Exact 4x4 quantum partially-entangled-state & BornVec tilted-CHSH verification.

Preregistration: prereg/P_BORN_TILTED_CHSH.md (Phase 12).
Tier [X] (exact 4x4 complex stdlib density-matrix traces + seeded BornVec stress test)
cross-validating BornTiltedCHSH.lean (proposed Tier [A]) and prior experimental/theoretical
literature (Acin-Massar-Pironio PRL 2012, Bamps-Pironio PRA 2015, Gomez et al. PRA 2019).
Zero external dependencies (Python stdlib only).
"""

from __future__ import annotations

import cmath
import math
import random
from typing import List, Tuple

Mat = List[List[complex]]
Vec4 = Tuple[float, float, float, float]

I2: Mat = [[1 + 0j, 0j], [0j, 1 + 0j]]
SX: Mat = [[0j, 1 + 0j], [1 + 0j, 0j]]
SY: Mat = [[0j, -1j], [1j, 0j]]
SZ: Mat = [[1 + 0j, 0j], [0j, -1 + 0j]]


def matmul(a: Mat, b: Mat) -> Mat:
    n = len(a)
    return [
        [sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)]
        for i in range(n)
    ]


def kron(a: Mat, b: Mat) -> Mat:
    na, nb = len(a), len(b)
    return [
        [a[i // nb][j // nb] * b[i % nb][j % nb] for j in range(na * nb)]
        for i in range(na * nb)
    ]


def trace(a: Mat) -> complex:
    return sum(a[i][i] for i in range(len(a)))


def mat_lincomb(c1: float, a: Mat, c2: float, b: Mat) -> Mat:
    n = len(a)
    return [[c1 * a[i][j] + c2 * b[i][j] for j in range(n)] for i in range(n)]


def partially_entangled_rho(theta: float, visibility: float = 1.0) -> Mat:
    """Density matrix V |psi_theta><psi_theta| + (1 - V) I_4 / 4,
    with |psi_theta> = cos(theta)|00> + sin(theta)|11>."""
    c, s = math.cos(theta), math.sin(theta)
    ket = [c + 0j, 0j, 0j, s + 0j]
    rho_pure = [[ket[i] * ket[j].conjugate() for j in range(4)] for i in range(4)]
    noise = (1.0 - visibility) / 4.0
    return [
        [visibility * rho_pure[i][j] + (noise if i == j else 0.0) for j in range(4)]
        for i in range(4)
    ]


def tilted_quantum_expectation(
    alpha: float, rho: Mat, phi: float = 0.0
) -> Tuple[float, float, float, float]:
    """Return (I_eta, I_omega, <A0>, max_involution_err) for optimal Acin-Massar-Pironio
    settings rotated by SO(2) angle phi into the anticommuting quadrature A_i^perp = sigma_y."""
    sin2t = math.sqrt(max(0.0, (4.0 - alpha * alpha) / (4.0 + alpha * alpha)))
    mu = math.atan(sin2t)
    c, s = math.cos(phi), math.sin(phi)

    # Primary and anticommuting conjugate Alice observables ({A_i, sigma_y} = 0)
    a0 = mat_lincomb(c, SZ, s, SY)
    a1 = mat_lincomb(c, SX, s, SY)
    a0_p = mat_lincomb(-s, SZ, c, SY)
    a1_p = mat_lincomb(-s, SX, c, SY)

    b0 = mat_lincomb(math.cos(mu), SZ, math.sin(mu), SX)
    b1 = mat_lincomb(math.cos(mu), SZ, -math.sin(mu), SX)

    # Verify A_i(phi)^2 = I_2 and B_j^2 = I_2
    inv_err = 0.0
    for op in (a0, a1, a0_p, a1_p, b0, b1):
        sq = matmul(op, op)
        for i in range(2):
            for j in range(2):
                inv_err = max(inv_err, abs(sq[i][j] - I2[i][j]))

    def exp_ab(op_a: Mat, op_b: Mat) -> float:
        return trace(matmul(rho, kron(op_a, op_b))).real

    a0_m = exp_ab(a0, I2)
    i_eta = (
        alpha * a0_m
        + exp_ab(a0, b0)
        + exp_ab(a0, b1)
        + exp_ab(a1, b0)
        - exp_ab(a1, b1)
    )
    i_omega = (
        alpha * exp_ab(a0_p, I2)
        + exp_ab(a0_p, b0)
        + exp_ab(a0_p, b1)
        + exp_ab(a1_p, b0)
        - exp_ab(a1_p, b1)
    )
    return i_eta, i_omega, a0_m, inv_err


def verify_quantum_tilted_states() -> dict:
    """Verify exact 4x4 quantum realization across alpha in [0, 2], SO(2) orbits,
    and experimental SPDC noise cutoff (Gomez et al., PRA 99, 032108, 2019)."""
    rows = []
    max_q_err = 0.0
    max_w_err = 0.0
    max_schmidt_err = 0.0
    max_orbit_err = 0.0
    max_inv_err = 0.0

    for alpha in (0.0, 0.5, 1.0, 1.5, 1.9, 2.0):
        sin2t = math.sqrt(max(0.0, (4.0 - alpha * alpha) / (4.0 + alpha * alpha)))
        theta = 0.5 * math.asin(sin2t)
        rho = partially_entangled_rho(theta, visibility=1.0)
        i_eta, i_omega, a0_m, inv_err = tilted_quantum_expectation(alpha, rho, phi=0.0)
        target = math.sqrt(8.0 + 2.0 * alpha * alpha)
        schmidt_target = (2.0 * alpha * alpha) / (4.0 + alpha * alpha)

        max_q_err = max(max_q_err, abs(i_eta - target))
        max_w_err = max(max_w_err, abs(i_omega))
        max_schmidt_err = max(max_schmidt_err, abs(a0_m * a0_m - schmidt_target))
        max_inv_err = max(max_inv_err, inv_err)

        # Orbit check over 8 angles phi
        for k in range(8):
            phi = 2.0 * math.pi * k / 8.0
            ie, iw, _, ie_inv = tilted_quantum_expectation(alpha, rho, phi=phi)
            max_orbit_err = max(max_orbit_err, abs((ie * ie + iw * iw) - (8.0 + 2.0 * alpha * alpha)))
            max_inv_err = max(max_inv_err, ie_inv)

        # SPDC visibility V = 0.997 (Gomez et al. PRA 2019)
        rho_spdc = partially_entangled_rho(theta, visibility=0.997)
        i_spdc, _, _, _ = tilted_quantum_expectation(alpha, rho_spdc, phi=0.0)
        v_crit = (2.0 + alpha) / target
        rows.append(
            {
                "alpha": alpha,
                "theta_deg": math.degrees(theta),
                "L_alpha": 2.0 + alpha,
                "Q_alpha": target,
                "I_eta": i_eta,
                "I_omega": i_omega,
                "cos2_2theta": a0_m * a0_m,
                "V_crit": v_crit,
                "I_spdc_997": i_spdc,
                "spdc_violates": i_spdc > 2.0 + alpha,
            }
        )

    return {
        "rows": rows,
        "max_q_err": max_q_err,
        "max_w_err": max_w_err,
        "max_schmidt_err": max_schmidt_err,
        "max_orbit_err": max_orbit_err,
        "max_inv_err": max_inv_err,
    }


def _dot(a: Vec4, b: Vec4) -> float:
    return sum(x * y for x, y in zip(a, b))


def _J(v: Vec4) -> Vec4:
    return (v[2], v[3], v[0], v[1])


def _eta(u: Vec4, v: Vec4) -> float:
    return _dot(u, _J(v))


def _omega(u: Vec4, w: Vec4) -> float:
    return u[0] * w[2] + u[1] * w[3] - u[2] * w[0] - u[3] * w[1]


def _rand_unit(rng: random.Random) -> Vec4:
    vals = [rng.gauss(0.0, 1.0) for _ in range(4)]
    n = math.sqrt(sum(x * x for x in vals))
    return (vals[0] / n, vals[1] / n, vals[2] / n, vals[3] / n)


def stress_test_born_tilted(trials: int = 1000, seed: int = 20261229) -> dict:
    """Seeded random BornVec test with H(e0, Jv0) = H(e0, Jv1) = 0 across alpha in [-3, 3]."""
    rng = random.Random(seed)
    e0: Vec4 = (0.0, 1.0, 0.0, 0.0)
    max_circle_excess = -1e9
    monogamy_triggers = 0
    monogamy_violations = 0

    for _ in range(trials):
        alpha = rng.uniform(-3.0, 3.0)
        u0 = _rand_unit(rng)
        u1 = _rand_unit(rng)
        # Choose Jv0, Jv1 orthogonal to e0 (so component index 1 of Jv is 0 => v[3] = 0)
        def rand_v_orth() -> Vec4:
            a, b, c = rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0), rng.gauss(0.0, 1.0)
            n = math.sqrt(a * a + b * b + c * c)
            return (a / n, b / n, c / n, 0.0)

        v0 = rand_v_orth()
        v1 = rand_v_orth()
        i_eta = (
            alpha * _dot(u0, e0)
            + _eta(u0, v0)
            + _eta(u0, v1)
            + _eta(u1, v0)
            - _eta(u1, v1)
        )
        i_omega = (
            alpha * _omega(u0, e0)
            + _omega(u0, _J(v0))
            + _omega(u0, _J(v1))
            + _omega(u1, _J(v0))
            - _omega(u1, _J(v1))
        )
        excess = (i_eta * i_eta + i_omega * i_omega) - (8.0 + 2.0 * alpha * alpha)
        max_circle_excess = max(max_circle_excess, excess)
        bound = 2.0 + abs(alpha)
        if abs(i_omega) > bound + 1e-12:
            monogamy_triggers += 1
            if abs(i_eta) >= bound:
                monogamy_violations += 1

    return {
        "trials": trials,
        "max_circle_excess": max_circle_excess,
        "monogamy_triggers": monogamy_triggers,
        "monogamy_violations": monogamy_violations,
    }


def main() -> None:
    q = verify_quantum_tilted_states()
    s = stress_test_born_tilted()
    print("=== BORN TILTED CHSH 4x4 PARTIAL-ENTANGLEMENT DEMO (Tier [X]) ===")
    for r in q["rows"]:
        print(
            f"  alpha={r['alpha']:.1f} (theta={r['theta_deg']:5.2f} deg): "
            f"I_eta={r['I_eta']:.6f} (L={r['L_alpha']:.2f}, Q={r['Q_alpha']:.6f}), "
            f"I_omega={r['I_omega']:+.1e}, cos2(2t)={r['cos2_2theta']:.6f}, "
            f"V_crit={r['V_crit']:.5f}, SPDC(0.997)={r['I_spdc_997']:.5f} "
            f"({'VIOL' if r['spdc_violates'] else 'LOCAL'})"
        )
    print(
        f"  max_q_err={q['max_q_err']:.2e}, max_w_err={q['max_w_err']:.2e}, "
        f"max_schmidt_err={q['max_schmidt_err']:.2e}, max_orbit_err={q['max_orbit_err']:.2e}"
    )
    print(
        f"  BornVec stress ({s['trials']} trials): "
        f"max_circle_excess={s['max_circle_excess']:+.2e}, "
        f"monogamy_triggers={s['monogamy_triggers']}, violations={s['monogamy_violations']}"
    )
    assert q["max_q_err"] < 1e-12
    assert q["max_w_err"] < 1e-12
    assert q["max_schmidt_err"] < 1e-12
    assert q["max_orbit_err"] < 1e-11
    assert q["max_inv_err"] < 1e-12
    assert s["max_circle_excess"] <= 1e-11
    assert s["monogamy_violations"] == 0
    print("BORN_TILTED_CHSH_DEMO_PASSED")


if __name__ == "__main__":
    main()
