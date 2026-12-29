"""Pytest suite for Phase 12 BornTiltedCHSH 4x4 quantum & BornVec verification."""

import importlib.util
import math
from pathlib import Path


def _load_demo():
    path = (
        Path(__file__).resolve().parents[1]
        / "experiments"
        / "EPR_born_chsh"
        / "tools"
        / "born_tilted_chsh_demo.py"
    )
    spec = importlib.util.spec_from_file_location("born_tilted_chsh_demo", path)
    mod = importlib.util.module_from_spec(spec)
    assert spec is not None and spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def test_tilted_4x4_quantum_rigidity_and_orbits():
    mod = _load_demo()
    res = mod.verify_quantum_tilted_states()
    assert res["max_q_err"] < 1e-12
    assert res["max_w_err"] < 1e-12
    assert res["max_schmidt_err"] < 1e-12
    assert res["max_orbit_err"] < 1e-11
    assert res["max_inv_err"] < 1e-12


def test_tilted_negative_controls_and_spdc_noise_cutoff():
    mod = _load_demo()
    rows = {r["alpha"]: r for r in mod.verify_quantum_tilted_states()["rows"]}
    # Negative control at alpha = 2: product state, zero quantum advantage
    r2 = rows[2.0]
    assert abs(r2["theta_deg"]) < 1e-12
    assert abs(r2["I_eta"] - 4.0) < 1e-12
    assert abs(r2["Q_alpha"] - r2["L_alpha"]) < 1e-12
    assert not r2["spdc_violates"]
    # Experimental Gomez et al. (PRA 2019, V=0.997) noise cutoff: violates at alpha=1.0, local at alpha=1.9
    assert rows[1.0]["spdc_violates"]
    assert not rows[1.9]["spdc_violates"]
    assert rows[1.9]["V_crit"] > 0.997


def test_born_tilted_stress_and_monogamy():
    mod = _load_demo()
    res = mod.stress_test_born_tilted(trials=1000, seed=20261229)
    assert res["max_circle_excess"] <= 1e-11
    assert res["monogamy_violations"] == 0
    assert res["monogamy_triggers"] > 0
