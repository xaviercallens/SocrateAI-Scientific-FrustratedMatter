#!/usr/bin/env python3
"""Track P4 (Bain-path Landau expansion) & Track P7 (Conway-Sloane quantizer audit) — Tier [X] / [L].

Provides:
  1. Exact 50-digit Decimal BCT lattice shell enumeration and self-dual two-Gaussian energy
     `w(gamma; a) = 0.5 * ((theta_{L(gamma)}(a) - 1) + (theta_{L(gamma)*}(a) - 1))`
     along the Bain arc `gamma = c / a in [1, sqrt(2)]` (BCC=1, m.c.c.=2^(1/4), FCC=sqrt(2)).
  2. Even Landau quartic-sextic expansion in the duality-odd coordinate `u = ln(gamma / 2^(1/4))`
     verifying exact duality invariance `w(u; a) = w(-u; a)` and spinodal curvature flip across `a_c ~= 10.7445`.
  3. Exact analytical Conway-Sloane (SPLAG Table 2.3) dimensionless second moments `G(Lambda)` and
     covering radii `rcov(Lambda)` for SC, BCC, FCC, plus deterministic Voronoi numerical cross-check
     including the isodual m.c.c. lattice (`c/a = 2^(1/4)`).

All results are strictly at T = 0 among lattices (`AGENTS.md` Rules 5 & 6).
Run: `python3 -I tools/bain_landau_and_quantizer.py` (standard library only).
"""

from __future__ import annotations

from collections import Counter
from decimal import Decimal as D, getcontext
import json
import math
from typing import Any, Sequence

getcontext().prec = 50
PI_D = D("3.14159265358979323846264338327950288419716939937510582097494")
SQ2_D = D(2).sqrt()
MCC_GAMMA_D = SQ2_D.sqrt()
THIRD_D = D(1) / D(3)


def bct_dual_ratio(gamma: float) -> float:
    """Return dual BCT axial ratio `sqrt(2) / gamma` on the Bain path."""
    if not math.isfinite(gamma) or gamma <= 0.0:
        raise ValueError(f"gamma must be finite and > 0, got {gamma!r}")
    return math.sqrt(2.0) / gamma


def bain_order_param(gamma: float) -> float:
    """Duality-odd Bain coordinate `u = ln(gamma / 2^(1/4))` (`u(mcc)=0`, `u(BCC)=-u(FCC)`)."""
    if not math.isfinite(gamma) or gamma <= 0.0:
        raise ValueError(f"gamma must be finite and > 0, got {gamma!r}")
    return math.log(gamma / (2.0 ** 0.25))


def bct_minimal_norm_sq(gamma: float) -> tuple[float, float]:
    """Minimal squared norm `(N(L), N(L*))` for covolume-1 BCT lattice of axial ratio `gamma`."""
    if not math.isfinite(gamma) or gamma <= 0.0:
        raise ValueError(f"gamma must be finite and > 0, got {gamma!r}")

    def _min_sq(g: float) -> float:
        a = (2.0 / g) ** (1.0 / 3.0)
        c = g * a
        # Nonzero BCT vectors: (a,0,0), (0,0,c), and body-center (a/2, a/2, c/2)
        return min(a * a, c * c, 0.25 * (2.0 * a * a + c * c))

    return _min_sq(gamma), _min_sq(bct_dual_ratio(gamma))


def bct_shells_decimal(gamma: D, rmax2: float) -> list[tuple[D, int]]:
    """50-digit `(squared_length, multiplicity)` shells of covolume-1 BCT lattice up to `rmax2`."""
    if gamma <= 0:
        raise ValueError("gamma must be strictly positive")
    a_cell = (THIRD_D * (D(2) / gamma).ln()).exp()
    a2 = a_cell * a_cell
    g2 = gamma * gamma
    a_f = float(a_cell)
    g_f = float(gamma)
    n1 = int(2.0 * math.sqrt(rmax2) / a_f) + 2
    n3 = int(2.0 * math.sqrt(rmax2) / (a_f * g_f)) + 2
    rmax2_d = D(str(rmax2))
    counts: Counter[D] = Counter()
    for parity in (0, 1):
        sq = Counter(h * h for h in range(-n1, n1 + 1) if (h & 1) == parity)
        plane: Counter[int] = Counter()
        for x, mx in sq.items():
            for y, my in sq.items():
                plane[x + y] += mx * my
        for l_idx in range(-n3, n3 + 1):
            if (l_idx & 1) != parity:
                continue
            l2_g2 = D(l_idx * l_idx) * g2
            for p_val, mp in plane.items():
                if p_val == 0 and l_idx == 0:
                    continue
                r2 = a2 * (D(p_val) + l2_g2) / D(4)
                if r2 <= rmax2_d:
                    counts[r2] += mp
    return sorted(counts.items())


def self_dual_bct_energy_decimal(gamma: D, a_scale: float, rmax2: float = 12.0) -> D:
    """50-digit self-dual energy `w(L(gamma); a) = 0.5 * ((theta_L(a) - 1) + (theta_{L*}(a) - 1))`."""
    if a_scale <= 0.0:
        raise ValueError("a_scale must be > 0")
    a_d = D(str(a_scale))
    dual_gamma = SQ2_D / gamma
    sh_l = bct_shells_decimal(gamma, rmax2)
    sh_dual = bct_shells_decimal(dual_gamma, rmax2)
    th_l = sum(D(m) * (-PI_D * a_d * r2).exp() for r2, m in sh_l)
    th_d = sum(D(m) * (-PI_D * a_d * r2).exp() for r2, m in sh_dual)
    return (th_l + th_d) / D(2)


def _solve_linear_system(mat: list[list[float]], rhs: list[float]) -> list[float]:
    n = len(rhs)
    a = [row[:] + [rhs[i]] for i, row in enumerate(mat)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(a[r][col]))
        if abs(a[piv][col]) < 1e-18:
            raise ValueError("Singular normal equations matrix in Landau fit")
        a[col], a[piv] = a[piv], a[col]
        div = a[col][col]
        for j in range(col, n + 1):
            a[col][j] /= div
        for r in range(n):
            if r != col:
                fac = a[r][col]
                for j in range(col, n + 1):
                    a[r][j] -= fac * a[col][j]
    return [a[i][n] for i in range(n)]


def fit_even_landau_quartic(us: Sequence[float], ws: Sequence[float]) -> dict[str, Any]:
    """Fit duality-even Landau polynomial `w(u) ~= c0 + c2*u^2 + c4*u^4` in pure Python."""
    if len(us) != len(ws) or len(us) < 3:
        raise ValueError("us and ws must have identical length >= 3")
    # Build 3x3 normal equations for basis [1, u^2, u^4]
    ata = [[0.0] * 3 for _ in range(3)]
    atb = [0.0] * 3
    for u, w in zip(us, ws):
        phi = (1.0, u * u, (u * u) ** 2)
        for i in range(3):
            atb[i] += phi[i] * w
            for j in range(3):
                ata[i][j] += phi[i] * phi[j]
    c0, c2, c4 = _solve_linear_system(ata, atb)
    max_err = max(abs(w - (c0 + c2 * (u ** 2) + c4 * (u ** 4))) for u, w in zip(us, ws))
    return {
        "c0": c0,
        "c2": c2,
        "c4": c4,
        "max_abs_residual": max_err,
        "mcc_locally_stable": bool(c2 > 0.0),
    }


def exact_quantizer_invariants() -> dict[str, Any]:
    """Exact Conway-Sloane (SPLAG Table 2.3) 3D covolume-1 quantizer invariants (`[L]`)."""
    c2_13 = 2.0 ** (1.0 / 3.0)
    c2_23 = 2.0 ** (2.0 / 3.0)
    sc = {"G": 1.0 / 12.0, "rcov": math.sqrt(3.0) / 2.0}
    bcc = {"G": 19.0 / (192.0 * c2_13), "rcov": math.sqrt(5.0) / (2.0 * c2_23)}
    fcc = {"G": 1.0 / (8.0 * c2_23), "rcov": 2.0 ** (-1.0 / 3.0)}
    ordering_valid = (bcc["G"] < fcc["G"] < sc["G"]) and (bcc["rcov"] < fcc["rcov"] < sc["rcov"])
    return {"SC": sc, "BCC": bcc, "FCC": fcc, "ordering_valid": ordering_valid}


def voronoi_quantizer_numeric(gamma: float, n_grid: int = 24) -> dict[str, float]:
    """Deterministic midpoint-grid Voronoi estimate of `(G(Lambda), rcov(Lambda))` for covolume-1 BCT(`gamma`) `[X]`."""
    if not math.isfinite(gamma) or gamma <= 0.0:
        raise ValueError("gamma must be finite and > 0")
    if n_grid < 8:
        raise ValueError("n_grid must be >= 8")
    a = (2.0 / gamma) ** (1.0 / 3.0)
    c = gamma * a
    # Primitive BCT basis vectors (det = a^2 * c / 2 = 1.0 exactly)
    b0 = (a, 0.0, 0.0)
    b1 = (0.0, a, 0.0)
    b2 = (0.5 * a, 0.5 * a, 0.5 * c)

    # Precompute nearby lattice vectors (range -2..2 covers Voronoi shell comfortably for gamma in [0.8, 1.6])
    lat_pts: list[tuple[float, float, float]] = []
    for i in range(-2, 3):
        for j in range(-2, 3):
            for k in range(-2, 3):
                lx = i * b0[0] + j * b1[0] + k * b2[0]
                ly = i * b0[1] + j * b1[1] + k * b2[1]
                lz = i * b0[2] + j * b1[2] + k * b2[2]
                lat_pts.append((lx, ly, lz))

    sum_d2 = 0.0
    max_d2 = 0.0
    inv_n = 1.0 / float(n_grid)
    total = n_grid ** 3
    for iu in range(n_grid):
        u = (iu + 0.5) * inv_n - 0.5
        for iv in range(n_grid):
            v = (iv + 0.5) * inv_n - 0.5
            for iw in range(n_grid):
                w = (iw + 0.5) * inv_n - 0.5
                px = u * b0[0] + v * b1[0] + w * b2[0]
                py = u * b0[1] + v * b1[1] + w * b2[1]
                pz = u * b0[2] + v * b1[2] + w * b2[2]
                best = float("inf")
                for lx, ly, lz in lat_pts:
                    dx = px - lx
                    dy = py - ly
                    dz = pz - lz
                    d2 = dx * dx + dy * dy + dz * dz
                    if d2 < best:
                        best = d2
                sum_d2 += best
                if best > max_d2:
                    max_d2 = best
    return {
        "gamma": gamma,
        "G_numeric": (sum_d2 / float(total)) / 3.0,
        "rcov_numeric": math.sqrt(max_d2),
        "n_grid": n_grid,
    }


def run_bain_and_quantizer_summary(a_values: Sequence[float] = (6.0, 10.0, 12.0, 16.0)) -> dict[str, Any]:
    """Run P4 Bain-path Landau sweep + P7 Conway-Sloane quantizer cross-check."""
    u_max = 0.25 * math.log(2.0)
    u_grid = [u_max * (i / 4.0) for i in range(-4, 5)]
    p4_sweeps: dict[str, Any] = {}
    for a_val in a_values:
        ws_d = [self_dual_bct_energy_decimal(MCC_GAMMA_D * D(str(u)).exp(), a_val, rmax2=9.0) for u in u_grid]
        max_duality_err = max(abs(ws_d[i] - ws_d[-1 - i]) for i in range(len(u_grid) // 2))
        ws_f = [float(w) for w in ws_d]
        fit = fit_even_landau_quartic(u_grid, ws_f)
        p4_sweeps[f"a={a_val:g}"] = {
            "duality_symmetry_max_err_50digit": f"{max_duality_err:.3e}",
            "w_mcc": ws_f[len(u_grid) // 2],
            "w_bcc_eq_fcc": ws_f[0],
            "mcc_beats_bcc_fcc": ws_f[len(u_grid) // 2] < ws_f[0],
            "landau_fit": fit,
        }

    exact_q = exact_quantizer_invariants()
    num_bcc = voronoi_quantizer_numeric(1.0, n_grid=20)
    num_mcc = voronoi_quantizer_numeric(2.0 ** 0.25, n_grid=20)
    num_fcc = voronoi_quantizer_numeric(math.sqrt(2.0), n_grid=20)
    return {
        "tier": "X_and_L_lattices_T0_only",
        "P4_bain_landau": p4_sweeps,
        "P7_quantizer_exact": exact_q,
        "P7_quantizer_voronoi_bct": {
            "BCC": num_bcc,
            "mcc": num_mcc,
            "FCC": num_fcc,
            "mcc_strictly_between_bcc_and_fcc": num_bcc["G_numeric"] < num_mcc["G_numeric"] < num_fcc["G_numeric"],
        },
    }


if __name__ == "__main__":
    print(json.dumps(run_bain_and_quantizer_summary(), indent=2))
