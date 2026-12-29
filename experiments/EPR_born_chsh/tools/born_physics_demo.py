#!/usr/bin/env python3
"""Physical demonstration (Tier [X]) of Born-CHSH theorems via exact 4x4 quantum
density matrices, finite-temperature Heisenberg thermodynamics, superconducting
Josephson pi-junction rings, and peer-reviewed experimental Bell benchmarks.

Stdlib-only (exact complex 4x4 matrix algebra — zero BornVec shortcuts).
"""

from __future__ import annotations

import math
from typing import Sequence

Mat = list[list[complex]]

# Exact 2x2 Pauli matrices
I2: Mat = [[1 + 0j, 0j], [0j, 1 + 0j]]
SX: Mat = [[0j, 1 + 0j], [1 + 0j, 0j]]
SY: Mat = [[0j, -1j], [1j, 0j]]
SZ: Mat = [[1 + 0j, 0j], [0j, -1 + 0j]]


def kron(a: Mat, b: Mat) -> Mat:
    na, ma = len(a), len(a[0])
    nb, mb = len(b), len(b[0])
    out = [[0j for _ in range(ma * mb)] for _ in range(na * nb)]
    for i in range(na):
        for j in range(ma):
            for k in range(nb):
                for l in range(mb):
                    out[i * nb + k][j * mb + l] = a[i][j] * b[k][l]
    return out


def mat_mul(a: Mat, b: Mat) -> Mat:
    n, k_len, m = len(a), len(b), len(b[0])
    return [
        [sum(a[i][k] * b[k][j] for k in range(k_len)) for j in range(m)]
        for i in range(n)
    ]


def mat_add(a: Mat, b: Mat, alpha: complex = 1.0, beta: complex = 1.0) -> Mat:
    return [[alpha * a[i][j] + beta * b[i][j] for j in range(len(a[0]))] for i in range(len(a))]


def trace(a: Mat) -> complex:
    return sum(a[i][i] for i in range(len(a)))


def pauli_eq(angle: float) -> Mat:
    """Equatorial dichotomic Pauli observable A(alpha) = cos(alpha)*SX + sin(alpha)*SY."""
    return mat_add(SX, SY, math.cos(angle), math.sin(angle))


def pauli_eq_perp(angle: float) -> Mat:
    """Conjugate anticommuting quadrature A^perp = (i/2)[A(alpha), SZ] = (-i/2)[SZ, A(alpha)] = A(alpha + pi/2)."""
    return pauli_eq(angle + 0.5 * math.pi)


def singlet_projector() -> Mat:
    """Exact 4x4 projector |Psi^-><Psi^-| for EPR-Bohm spin singlet (|01> - |10>)/sqrt(2)."""
    psi = [0j, 1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0), 0j]
    return [[psi[i] * psi[j].conjugate() for j in range(4)] for i in range(4)]


def heisenberg_thermal_rho(temp_over_j: float) -> Mat:
    """Exact thermal density matrix rho(T) = exp(-H/(k_B T))/Z for H = J (SXxSX + SYxSY + SZxSZ).

    Uses exact spectral decomposition: E_singlet = -3J (mult 1), E_triplet = +J (mult 3),
    giving Boltzmann factor x = exp(-4J / (k_B T)) and exact Werner visibility V(T) = (1-x)/(1+3x).
    """
    if temp_over_j <= 0.0:
        return singlet_projector()
    x = math.exp(-4.0 / temp_over_j)
    vis = (1.0 - x) / (1.0 + 3.0 * x)
    i4 = kron(I2, I2)
    return mat_add(singlet_projector(), i4, vis, (1.0 - vis) / 4.0)


def quantum_chsh_quadratures(
    rho: Mat, a0: float, a1: float, b0: float, b1: float
) -> tuple[float, float]:
    """Compute (S_eta, S_omega) directly via Tr(rho * (A_i x B_j)) and Tr(rho * (A_i^perp x B_j))."""
    def corr(op_a: Mat, op_b: Mat) -> float:
        val = trace(mat_mul(rho, kron(op_a, op_b)))
        assert abs(val.imag) < 1e-12
        return val.real

    A0, A1 = pauli_eq(a0), pauli_eq(a1)
    A0p, A1p = pauli_eq_perp(a0), pauli_eq_perp(a1)
    B0, B1 = pauli_eq(b0), pauli_eq(b1)

    # Verify anticommutation {A_i, A_i^perp} = 0 and A_i^2 = I directly on 2x2 matrices
    for op, opp in ((A0, A0p), (A1, A1p)):
        anti = mat_add(mat_mul(op, opp), mat_mul(opp, op))
        assert max(abs(anti[i][j]) for i in range(2) for j in range(2)) < 1e-12

    s_eta = -(corr(A0, B0) + corr(A0, B1) + corr(A1, B0) - corr(A1, B1))
    s_omega = -(corr(A0p, B0) + corr(A0p, B1) + corr(A1p, B0) - corr(A1p, B1))
    return s_eta, s_omega


def josephson_ring_ground_energy(weights: Sequence[float], phi: float, n_grid: int = 2000) -> tuple[float, float]:
    """Minimize Josephson free energy E_J(theta) = -(sum_{j<N} w_j cos(theta_j) + w_last cos(phi - sum theta_j))
    for equal first N junctions w_0 = ... = w_{N-1} = w_arm and last junction w_last (exact by symmetry).
    Returns (E_min, supercurrent_in_arm = sin(theta_opt)).
    """
    n_arms = len(weights) - 1
    w_arm = weights[0]
    w_last = weights[-1]
    assert all(math.isclose(w, w_arm) for w in weights[:-1])

    def energy(th: float) -> float:
        return -(n_arms * w_arm * math.cos(th) + w_last * math.cos(phi - n_arms * th))

    best_th = 0.0
    best_e = energy(0.0)
    for k in range(-n_grid, n_grid + 1):
        th = math.pi * k / n_grid
        e = energy(th)
        if e < best_e:
            best_e = e
            best_th = th
    # Golden-section refinement
    h = math.pi / n_grid
    lo, hi = best_th - h, best_th + h
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(70):
        c = hi - gr * (hi - lo)
        d = lo + gr * (hi - lo)
        if energy(c) < energy(d):
            hi = d
        else:
            lo = c
    th_opt = 0.5 * (lo + hi)
    return energy(th_opt), math.sin(th_opt)


def run_physical_benchmarks() -> dict[str, object]:
    # 1. Exact critical temperatures for 2-qubit antiferromagnetic Heisenberg dimer (J = 1)
    t_ent = 4.0 / math.log(3.0)
    t_bell = 4.0 / math.log(5.0 + 4.0 * math.sqrt(2.0))

    # Sweep T/J across Bell-nonlocal, Entangled-but-Bell-local, and Separable phases
    thermal_rows = []
    for temp in (0.5, 1.2, 1.69, 2.2, 3.0, 4.5):
        rho = heisenberg_thermal_rho(temp)
        s_eta, s_omega = quantum_chsh_quadratures(
            rho, 0.0, 0.5 * math.pi, 0.25 * math.pi, -0.25 * math.pi
        )
        x = math.exp(-4.0 / temp)
        vis = (1.0 - x) / (1.0 + 3.0 * x)
        conc = max(0.0, (3.0 * vis - 1.0) / 2.0)
        assert abs(s_eta - 2.0 * math.sqrt(2.0) * vis) < 1e-11
        assert abs(s_omega) < 1e-11
        thermal_rows.append(
            {"T_over_J": temp, "V": vis, "concurrence": conc, "S_eta": s_eta, "S_omega": s_omega}
        )

    # 2. Peer-reviewed experimental Bell benchmarks: upper bound on conjugate |S_omega| <= sqrt(8 - S_exp^2)
    #    and hypothetical Born symplectic floor delta <= (6 * eps)^(1/4) for critical weighted CHSH
    experiments = [
        {"name": "Storz et al. (Nature 2023, superconducting 30m)", "S_exp": 2.0747, "sigma": 0.0033},
        {"name": "Hensen et al. (Nature 2015, NV diamond 1.3km)", "S_exp": 2.42, "sigma": 0.20},
        {"name": "High-visibility photonic Bell benchmark (V=0.99)", "S_exp": 2.8001, "sigma": 0.005},
    ]
    for exp in experiments:
        s_val = float(exp["S_exp"])
        exp["V_eff"] = s_val / (2.0 * math.sqrt(2.0))
        exp["max_S_omega_at_V1"] = math.sqrt(max(0.0, 8.0 - s_val * s_val))
        # If same visibility V_eff is tested on critical (1,1,1,1/3) game: S_obs = V_eff * (8/3)
        eps = (1.0 - exp["V_eff"]) * (8.0 / 3.0)
        exp["delta_upper_bound_from_V"] = (6.0 * eps) ** 0.25

    # 3. Josephson pi-ring bifurcation thresholds (3-junction flux qubit 1/2, 4-junction 1/3, 6-junction 1/5)
    josephson = {}
    for n_junc, crit in ((3, 0.5), (4, 1.0 / 3.0), (6, 0.2)):
        e_below, i_below = josephson_ring_ground_energy([1.0] * (n_junc - 1) + [0.8 * crit], math.pi)
        e_above, i_above = josephson_ring_ground_energy([1.0] * (n_junc - 1) + [1.5 * crit], math.pi)
        josephson[f"{n_junc}_junction_pi_ring"] = {
            "alpha_c": crit,
            "I_below_crit": abs(i_below),
            "I_above_crit": abs(i_above),
            "E_below": e_below,
            "E_above": e_above,
        }

    return {
        "T_bell_over_J": t_bell,
        "T_ent_over_J": t_ent,
        "thermal_rows": thermal_rows,
        "experiments": experiments,
        "josephson": josephson,
    }


if __name__ == "__main__":
    out = run_physical_benchmarks()
    print(f"T_Bell/J = {out['T_bell_over_J']:.6f} < T_ent/J = {out['T_ent_over_J']:.6f}")
    for row in out["thermal_rows"]:
        print("  THERMAL:", {k: round(v, 5) for k, v in row.items()})
    for exp in out["experiments"]:
        print(
            f"  EXP: {exp['name']} | S={exp['S_exp']} | V_eff={exp['V_eff']:.4f} "
            f"| max|S_omega|(V=1)={exp['max_S_omega_at_V1']:.4f} | delta_bound={exp['delta_upper_bound_from_V']:.4f}"
        )
    for name, jdata in out["josephson"].items():
        print("  JOSEPHSON:", name, {k: round(v, 5) for k, v in jdata.items()})
    print("BORN_PHYSICS_DEMO_OK")
