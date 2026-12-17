"""Verification & negative-control tests for Track P4 (Bain Landau) & Track P7 (Quantizer)."""

from __future__ import annotations

from decimal import Decimal as D
import math
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))

from bain_landau_and_quantizer import (
    MCC_GAMMA_D,
    bain_order_param,
    bct_dual_ratio,
    bct_minimal_norm_sq,
    exact_quantizer_invariants,
    fit_even_landau_quartic,
    self_dual_bct_energy_decimal,
    voronoi_quantizer_numeric,
)


def test_bain_duality_and_minimal_norms() -> None:
    assert abs(bct_dual_ratio(1.0) - math.sqrt(2.0)) < 1e-12
    assert abs(bct_dual_ratio(2.0 ** 0.25) - (2.0 ** 0.25)) < 1e-12
    assert abs(bain_order_param(2.0 ** 0.25)) < 1e-12
    assert abs(bain_order_param(1.0) + bain_order_param(math.sqrt(2.0))) < 1e-12

    n_mcc, nd_mcc = bct_minimal_norm_sq(2.0 ** 0.25)
    assert abs(n_mcc - nd_mcc) < 1e-12
    n_fcc, nd_fcc = bct_minimal_norm_sq(math.sqrt(2.0))
    n_bcc, nd_bcc = bct_minimal_norm_sq(1.0)
    assert abs(n_fcc - nd_bcc) < 1e-12
    assert n_fcc > n_mcc > nd_fcc


def test_50_digit_self_dual_energy_symmetry_and_spinodal_flip() -> None:
    u_max = 0.25 * math.log(2.0)
    u_grid = [u_max * (i / 4.0) for i in range(-4, 5)]

    # Below threshold (a = 6.0): FCC/BCC beat m.c.c., quadratic Landau curvature c2 < 0
    ws6 = [self_dual_bct_energy_decimal(MCC_GAMMA_D * D(str(u)).exp(), 6.0, rmax2=9.0) for u in u_grid]
    for i in range(len(u_grid) // 2):
        assert abs(ws6[i] - ws6[-1 - i]) < D("1e-30")
    fit6 = fit_even_landau_quartic(u_grid, [float(w) for w in ws6])
    assert fit6["mcc_locally_stable"] is False
    assert float(ws6[len(u_grid) // 2]) > float(ws6[0])

    # Above threshold (a = 16.0 > a_c ~= 10.7445): m.c.c. strictly minimizes BCT energy, c2 > 0
    ws16 = [self_dual_bct_energy_decimal(MCC_GAMMA_D * D(str(u)).exp(), 16.0, rmax2=9.0) for u in u_grid]
    for i in range(len(u_grid) // 2):
        assert abs(ws16[i] - ws16[-1 - i]) < D("1e-30")
    fit16 = fit_even_landau_quartic(u_grid, [float(w) for w in ws16])
    assert fit16["mcc_locally_stable"] is True
    assert float(ws16[len(u_grid) // 2]) < float(ws16[0])


def test_conway_sloane_quantizer_exact_and_voronoi_crosscheck() -> None:
    ex = exact_quantizer_invariants()
    assert ex["ordering_valid"] is True
    assert abs(ex["SC"]["G"] - 1.0 / 12.0) < 1e-12
    assert abs(ex["BCC"]["G"] - 0.07854328) < 1e-6
    assert abs(ex["FCC"]["G"] - 0.07874507) < 1e-6

    vb = voronoi_quantizer_numeric(1.0, n_grid=20)
    vm = voronoi_quantizer_numeric(2.0 ** 0.25, n_grid=20)
    vf = voronoi_quantizer_numeric(math.sqrt(2.0), n_grid=20)
    assert abs(vb["G_numeric"] - ex["BCC"]["G"]) < 3e-4
    assert abs(vf["G_numeric"] - ex["FCC"]["G"]) < 3e-4
    assert vb["G_numeric"] < vm["G_numeric"] < vf["G_numeric"]


def test_negative_controls_reject_invalid_inputs_and_broken_symmetry() -> None:
    with pytest.raises(ValueError):
        bct_dual_ratio(0.0)
    with pytest.raises(ValueError):
        bain_order_param(-1.0)
    with pytest.raises(ValueError):
        voronoi_quantizer_numeric(1.0, n_grid=4)
    # Planted odd perturbation breaks even quartic fit cleanly
    us = [-0.2, -0.1, 0.0, 0.1, 0.2]
    ws_odd = [1.0 + 0.5 * u + 2.0 * (u ** 2) for u in us]
    fit = fit_even_landau_quartic(us, ws_odd)
    assert fit["max_abs_residual"] > 0.05
