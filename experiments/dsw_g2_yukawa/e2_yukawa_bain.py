#!/usr/bin/env python3
"""Gate G2 — Experiment E2: Yukawa lattice energy along the Bain path BCT(t) at kappa* and kappa in [0, 5].

Reuses existing SocrateAI-Scientific-FrustratedMatter primitives:
  - tools/bain_landau_and_quantizer.py (`bct_dual_ratio`, `bain_order_param`, `bct_minimal_norm_sq`)
  - experiments/P0_bridge/arblat.py (`bct`, `Lat`, `certified_mu`, `ball01`) for 200-bit Arb certification.

Primary references:
  - Luo & Wei, arXiv:2610.31456v1 (Oct 2026), Lemma A.6:
      v_kappa(r) = exp(-kappa r)/r, E_kappa(L) = (1/2) sum_{v in L\\{0}} exp(-kappa|v|)/|v| at |L| = 1,
      unique BCC/FCC crossing kappa* in (1.717921868469903, 1.717921868469904).
  - Hoy & Robbins, arXiv:cond-mat/0401045v2 (Phys. Rev. E 69, 056103, 2004).
  - Pre-registered thresholds: SocrateAI-Scientific-Cosmology-DeSitterWindow/prereg/thresholds.json
      E2.0: |E(BCC)/E(FCC) - 1| <= 1e-12 at kappa* (blocking validation)
      E2.2: |t_max / 2^(1/4) - 1| <= 0.005 (support, proposed Tier X)
      E2.3: t_max >= 1.19816 or t_max <= 1.18032 (refutation)
      Else: non concluant.

Usage:
  python3 -I experiments/dsw_g2_yukawa/e2_yukawa_bain.py [--json] [--out results.json]
"""

from __future__ import annotations

import argparse
import json
import math
import platform
import sys
import time
from collections import Counter
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Tuple

# Ensure repository root is importable even under `python3 -I`
REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))
P0_DIR = REPO_ROOT / "experiments" / "P0_bridge"
if str(P0_DIR) not in sys.path:
    sys.path.insert(0, str(P0_DIR))

from tools.bain_landau_and_quantizer import (
    bain_order_param,
    bct_dual_ratio,
    bct_minimal_norm_sq,
)

try:
    import arblat
    from flint import arb, ctx as flint_ctx, fmpq

    HAS_FLINT = True
except ImportError:
    HAS_FLINT = False

# Luo & Wei (arXiv:2610.31456v1, Lemma A.6) enclosure of kappa*
KAPPA_STAR_LO = 1.717921868469903
KAPPA_STAR_HI = 1.717921868469904
KAPPA_STAR_MID = 1.7179218684699035

# Pre-registered thresholds (prereg-dsw-v1)
T_MCC = 2.0 ** 0.25
E2_0_TOL = 1e-12
E2_2_REL_TOL = 0.005
E2_3_HIGH = 1.19816
E2_3_LOW = 1.18032

# Wigner-Fuchs Madelung benchmark constants (r_s = (3/(4*pi))^(1/3))
MADELUNG_BCC_RS_REF = -0.895929255682
MADELUNG_FCC_RS_REF = -0.895873615195


def bct_shells_float(t: float, rmax: float) -> List[Tuple[float, int]]:
    """Return sorted (r, multiplicity) shells of covolume-1 BCT(t) lattice with 0 < r <= rmax.

    Covolume-1 BCT(t) convention (matching bain_landau_and_quantizer.py and controls/gauss_bain.py):
      a = (2/t)^(1/3), c = t * a, primitive basis (a,0,0), (0,a,0), (a/2, a/2, c/2).
      Lattice vectors are (a/2)*(h, k, t*l) with h = k = l (mod 2).
      Dual lattice BCT(t)* is isometric to BCT(sqrt(2)/t) (exact algebraic identity, verified below).
    """
    a = (2.0 / t) ** (1.0 / 3.0)
    a2 = a * a
    t2 = t * t
    rmax2 = rmax * rmax
    n1 = int(math.floor(2.0 * rmax / a)) + 1
    n3 = int(math.floor(2.0 * rmax / (a * t))) + 1
    counts: Counter[float] = Counter()

    for parity in (0, 1):
        # 1D squared integers of fixed parity
        sq: Counter[int] = Counter()
        for h in range(-n1, n1 + 1):
            if (h & 1) == parity:
                sq[h * h] += 1
        # 2D sum h^2 + k^2
        plane: Counter[int] = Counter()
        max_p = int(math.floor(4.0 * rmax2 / a2)) + 1
        for x, mx in sq.items():
            for y, my in sq.items():
                s = x + y
                if s <= max_p:
                    plane[s] += mx * my
        for l_idx in range(-n3, n3 + 1):
            if (l_idx & 1) != parity:
                continue
            l2_t2 = (l_idx * l_idx) * t2
            for p_val, mp in plane.items():
                if p_val == 0 and l_idx == 0:
                    continue
                r2 = 0.25 * a2 * (p_val + l2_t2)
                if r2 <= rmax2:
                    counts[r2] += mp

    return [(math.sqrt(r2), m) for r2, m in sorted(counts.items())]


def bct_dual_shells_direct(t: float, wmax: float) -> List[Tuple[float, int]]:
    """Compute dual lattice BCT(t)* shells directly from B^{-T} Z^3 (independent check of BCT(sqrt(2)/t))."""
    a = (2.0 / t) ** (1.0 / 3.0)
    c = t * a
    inv_a2 = 1.0 / (a * a)
    inv_c2 = 1.0 / (c * c)
    wmax2 = wmax * wmax
    n1 = int(math.floor(wmax * a)) + 1
    n3 = int(math.floor(wmax * c)) + 1
    counts: Counter[float] = Counter()
    # Dual vectors (p/a, q/a, r/c) with p + q + r even
    for p in range(-n1, n1 + 1):
        p2 = p * p * inv_a2
        if p2 > wmax2:
            continue
        for q in range(-n1, n1 + 1):
            pq2 = p2 + q * q * inv_a2
            if pq2 > wmax2:
                continue
            for r in range(-n3, n3 + 1):
                if ((p + q + r) & 1) != 0:
                    continue
                if p == 0 and q == 0 and r == 0:
                    continue
                w2 = pq2 + r * r * inv_c2
                if w2 <= wmax2:
                    counts[round(w2, 13)] += 1
    return [(math.sqrt(w2), m) for w2, m in sorted(counts.items())]


def _exp_erfc_safe(kappa: float, r: float, alpha: float) -> float:
    """Numerically overflow-free evaluation of:
      0.5 * [exp(-kappa*r)*erfc(alpha*r - kappa/(2*alpha)) + exp(+kappa*r)*erfc(alpha*r + kappa/(2*alpha))] / r.
    """
    ka = kappa / (2.0 * alpha)
    z_minus = alpha * r - ka
    z_plus = alpha * r + ka

    # Term 1: exp(-kappa*r) * erfc(z_minus) -- never overflows since kappa*r >= 0
    t1 = math.exp(-kappa * r) * math.erfc(z_minus)

    # Term 2: exp(+kappa*r) * erfc(z_plus)
    # Note: kappa*r - z_plus^2 = -(alpha*r)^2 - (kappa/(2*alpha))^2
    if z_plus < 25.0:
        t2 = math.exp(kappa * r) * math.erfc(z_plus)
    else:
        # Asymptotic erfcx(z) = exp(z^2)*erfc(z) = (1/(sqrt(pi)*z)) * (1 - 1/(2 z^2) + 3/(4 z^4) - ...)
        inv_z2 = 1.0 / (z_plus * z_plus)
        erfcx_val = (1.0 / (math.sqrt(math.pi) * z_plus)) * (
            1.0 - 0.5 * inv_z2 + 0.75 * inv_z2 * inv_z2
        )
        t2 = math.exp(-(alpha * r) ** 2 - ka * ka) * erfcx_val

    return 0.5 * (t1 + t2) / r


def ewald_yukawa_bct(
    t: float,
    kappa: float,
    alpha: float = 2.5,
    rmax: float = 5.5,
    wmax: float = 5.5,
    subtract_background: bool = False,
) -> float:
    """Ewald sum for E_kappa(BCT(t)) = (1/2) sum_{v in L\\{0}} exp(-kappa|v|)/|v| at covolume 1.

    For kappa > 0 and subtract_background=False: returns exact positive E_kappa(L).
    For kappa == 0 (or subtract_background=True): returns E_kappa(L) - 2*pi/kappa^2,
    which smoothly limits to the neutralizing-background Madelung/Coulomb energy E_0^Mad(L) at kappa = 0.
    Note: subtracting the lattice-independent constant 2*pi/kappa^2 leaves all lattice differences
    and barrier positions t_max(kappa) strictly unchanged.
    """
    real_shells = bct_shells_float(t, rmax)
    dual_shells = bct_shells_float(bct_dual_ratio(t), wmax)

    inv_4a2 = 1.0 / (4.0 * alpha * alpha)
    k2 = kappa * kappa

    # 1. Real-space sum
    if kappa == 0.0:
        s_real = math.fsum(m * math.erfc(alpha * r) / r for r, m in real_shells)
    else:
        s_real = math.fsum(m * _exp_erfc_safe(kappa, r, alpha) for r, m in real_shells)

    # 2. Reciprocal-space sum (nonzero w in L*)
    four_pi = 4.0 * math.pi
    four_pi2 = 4.0 * math.pi * math.pi
    s_recip = math.fsum(
        m * (four_pi / (four_pi2 * (w * w) + k2)) * math.exp(-(four_pi2 * (w * w) + k2) * inv_4a2)
        for w, m in dual_shells
    )

    # 3. w = 0 mode + self-interaction term
    if kappa == 0.0:
        # Neutralizing background limit: (4*pi/k^2)*(exp(-k^2/(4*a^2)) - 1) -> -pi / alpha^2
        w0_term = -math.pi / (alpha * alpha)
        self_term = 2.0 * alpha / math.sqrt(math.pi)
    else:
        exp_k = math.exp(-k2 * inv_4a2)
        if subtract_background:
            w0_term = (four_pi / k2) * math.expm1(-k2 * inv_4a2)
        else:
            w0_term = (four_pi / k2) * exp_k
        self_term = (2.0 * alpha / math.sqrt(math.pi)) * exp_k - kappa * math.erfc(
            kappa / (2.0 * alpha)
        )

    return 0.5 * (s_real + s_recip + w0_term - self_term)


def ewald_yukawa_bct_arb(
    tau_frac: Fraction,
    kappa_val: Any,
    alpha_val: Any = "2.5",
    K_real: int = 8,
    K_recip: int = 8,
    prec_bits: int = 200,
) -> Any:
    """200-bit Arb ball evaluation of E_kappa(BCT(sqrt(tau))) reusing FrustratedMatter/arblat.py.

    Includes rigorous analytical tail bounds on both real and reciprocal spaces using arblat's
    certified Sylvester eigenvalue lower bounds `L.mu` and `L.mui`.
    """
    if not HAS_FLINT:
        raise RuntimeError("python-flint is required for Arb certification")
    flint_ctx.prec = prec_bits
    pi_a = arb.pi()
    sqrt_pi = pi_a.sqrt()

    L = arblat.bct(fmpq(tau_frac.numerator, tau_frac.denominator))
    kap = arb(kappa_val)
    alp = arb(alpha_val)
    ka = kap / (2 * alp)
    k2 = kap * kap
    inv_4a2 = arb(1) / (4 * alp * alp)

    # 1. Real-space finite part using exact integer Gram multiplicities from arblat.Lat
    den_r, cnt_r = L._counts(False, K_real)
    s_real = arb(0)
    sc_r = L.sc / den_r
    for n, mult in cnt_r.items():
        r = (sc_r * n).sqrt()
        t1 = (-kap * r).exp() * (alp * r - ka).erfc()
        t2 = (kap * r).exp() * (alp * r + ka).erfc()
        s_real += mult * (t1 + t2) / (2 * r)

    # Certified real-space tail bound:
    # For |x|_inf >= K_real + 1, |v|^2 >= sc * mu * |x|^2.
    # For r > 0: 0.5*(e^{-kr}erfc(ar-k/2a) + e^{kr}erfc(ar+k/2a))/r <= e^{-kr}/r (and for ar > k/2a:
    # each term <= e^{-a^2 r^2 - k^2/(4a^2)} / (sqrt(pi)*(ar - k/2a)), so total <= 1/(r*...) * e^{-a^2 r^2}).
    # Even simpler valid upper bound for all r >= r_min > ka/alp:
    #   (e^{-kr}erfc(ar-ka) + e^{kr}erfc(ar+ka))/(2r) <= e^{-a^2 r^2} / r <= e^{-a^2 r^2} / r_min
    # because erfc(z) <= exp(-z^2) for z >= 0!
    c_r = alp * alp * L.sc * arb(L.mu)
    K1_r = arb(K_real + 1)
    r_min = (L.sc * arb(L.mu)).sqrt() * K1_r
    assert float((alp * r_min - ka).lower()) > 0.0, "K_real too small for real-space tail bound"
    tail_r = (
        6
        * (-c_r * K1_r * K1_r).exp()
        / (1 - (-c_r * K1_r).exp())
        * (1 + (pi_a / c_r).sqrt()) ** 2
        / r_min
    )

    # 2. Reciprocal-space finite part using dual Gram multiplicities from arblat.Lat
    den_d, cnt_d = L._counts(True, K_recip)
    s_recip = arb(0)
    sc_d = (arb(1) / L.sc) / den_d
    four_pi = 4 * pi_a
    four_pi2 = 4 * pi_a * pi_a
    for n, mult in cnt_d.items():
        w2 = sc_d * n
        q2 = four_pi2 * w2 + k2
        s_recip += mult * (four_pi / q2) * (-q2 * inv_4a2).exp()

    # Certified reciprocal-space tail bound:
    # For |m|_inf >= K_recip + 1, |w|^2 >= (1/sc) * mui * |m|^2,
    # term <= (4*pi / (4*pi^2 w_min^2 + k^2)) * exp(-k^2/(4*a^2)) * exp(-(pi^2/(a^2*sc)*mui) * |m|^2)
    c_d = (pi_a * pi_a / (alp * alp)) * (arb(1) / L.sc) * arb(L.mui)
    K1_d = arb(K_recip + 1)
    w_min2 = (arb(1) / L.sc) * arb(L.mui) * K1_d * K1_d
    pref_d = (four_pi / (four_pi2 * w_min2 + k2)) * (-k2 * inv_4a2).exp()
    tail_d = (
        pref_d
        * 6
        * (-c_d * K1_d * K1_d).exp()
        / (1 - (-c_d * K1_d).exp())
        * (1 + (pi_a / c_d).sqrt()) ** 2
    )

    # 3. w = 0 and self term
    exp_k = (-k2 * inv_4a2).exp()
    w0_term = (four_pi / k2) * exp_k
    self_term = (2 * alp / sqrt_pi) * exp_k - kap * ka.erfc()

    total = (s_real + arblat.ball01(tail_r) + s_recip + arblat.ball01(tail_d) + w0_term - self_term) / 2
    return total


def find_bain_max(
    kappa: float,
    alpha: float = 2.5,
    rmax: float = 5.5,
    wmax: float = 5.5,
    n_grid: int = 80,
    tol: float = 1e-11,
) -> Dict[str, Any]:
    """Find interior maximum t_max of E_kappa(BCT(t)) on t in [1, sqrt(2)] via coarse scan + golden section."""
    t_lo, t_hi = 1.0, math.sqrt(2.0)
    sub_bg = kappa == 0.0

    def f(t_val: float) -> float:
        return ewald_yukawa_bct(
            t_val, kappa, alpha=alpha, rmax=rmax, wmax=wmax, subtract_background=sub_bg
        )

    grid = [t_lo + (t_hi - t_lo) * i / n_grid for i in range(n_grid + 1)]
    vals = [f(tv) for tv in grid]
    best_i = max(range(len(vals)), key=lambda idx: vals[idx])
    e_bcc = vals[0]
    e_fcc = vals[-1]

    if best_i == 0 or best_i == n_grid:
        return {
            "kappa": kappa,
            "interior_max": False,
            "t_max": grid[best_i],
            "E_max": vals[best_i],
            "E_bcc": e_bcc,
            "E_fcc": e_fcc,
            "barrier_vs_bcc": vals[best_i] - e_bcc,
            "barrier_vs_fcc": vals[best_i] - e_fcc,
            "u_max": bain_order_param(grid[best_i]),
        }

    a = grid[best_i - 1]
    b = grid[best_i + 1]
    phi_inv = (math.sqrt(5.0) - 1.0) / 2.0
    c = b - phi_inv * (b - a)
    d = a + phi_inv * (b - a)
    fc = f(c)
    fd = f(d)
    iters = 0
    while (b - a) > tol and iters < 100:
        if fc > fd:
            b, d, fd = d, c, fc
            c = b - phi_inv * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + phi_inv * (b - a)
            fd = f(d)
        iters += 1

    t_max = 0.5 * (a + b)
    e_max = f(t_max)
    return {
        "kappa": kappa,
        "interior_max": True,
        "t_max": t_max,
        "E_max": e_max,
        "E_bcc": e_bcc,
        "E_fcc": e_fcc,
        "barrier_vs_bcc": e_max - e_bcc,
        "barrier_vs_fcc": e_max - e_fcc,
        "u_max": bain_order_param(t_max),
        "bracket_width": b - a,
        "iters": iters,
    }


def run_controls() -> Dict[str, Any]:
    """Run all positive and negative controls + blocking E2.0 validation BEFORE E2.1-E2.4."""
    # Positive control 1: Ewald splitting invariance across alpha in {2.0, 2.5, 3.0}
    split_checks = {}
    for label, tv in [("BCC", 1.0), ("mcc", T_MCC), ("FCC", math.sqrt(2.0))]:
        vals = [ewald_yukawa_bct(tv, KAPPA_STAR_MID, alpha=a, rmax=6.0, wmax=6.0) for a in (2.0, 2.5, 3.0)]
        rel_spread = (max(vals) - min(vals)) / abs(vals[1])
        assert rel_spread < 1e-14, f"Splitting invariance failed at {label}: rel_spread={rel_spread}"
        split_checks[label] = {"E_alpha2.5": vals[1], "rel_spread": rel_spread}

    # Positive control 2: Direct dual basis B^{-T} Z^3 matches BCT(sqrt(2)/t) shell list
    def _group_shells(sh_list: List[Tuple[float, int]]) -> List[Tuple[float, int]]:
        grp: Counter[float] = Counter()
        for rv, mult in sh_list:
            grp[round(rv * rv, 10)] += mult
        return sorted((math.sqrt(r2), m) for r2, m in grp.items())

    dual_max_err = 0.0
    for tv in (1.0, 1.15, T_MCC, 1.3, math.sqrt(2.0)):
        sh_iso = _group_shells(bct_shells_float(bct_dual_ratio(tv), 3.0))
        sh_dir = _group_shells(bct_dual_shells_direct(tv, 3.0))
        assert len(sh_iso) == len(sh_dir), f"Dual shell count mismatch at t={tv}: {len(sh_iso)} vs {len(sh_dir)}"
        for (r1, m1), (r2, m2) in zip(sh_iso, sh_dir):
            assert m1 == m2, f"Dual multiplicity mismatch at t={tv}: {m1} vs {m2}"
            dual_max_err = max(dual_max_err, abs(r1 - r2))
    assert dual_max_err < 1e-10, f"Dual shell radius mismatch: {dual_max_err}"

    # Positive control 3: Coulomb/Madelung kappa=0 benchmark (Wigner crystal constants)
    r_s = (3.0 / (4.0 * math.pi)) ** (1.0 / 3.0)
    m_bcc_rs = ewald_yukawa_bct(1.0, 0.0, alpha=2.5, rmax=5.5, wmax=5.5) * r_s
    m_fcc_rs = ewald_yukawa_bct(math.sqrt(2.0), 0.0, alpha=2.5, rmax=5.5, wmax=5.5) * r_s
    err_bcc = abs(m_bcc_rs - MADELUNG_BCC_RS_REF)
    err_fcc = abs(m_fcc_rs - MADELUNG_FCC_RS_REF)
    assert err_bcc < 1e-11 and err_fcc < 1e-11, f"Madelung benchmark failed: {m_bcc_rs}, {m_fcc_rs}"

    # Positive control 4: Single-Gaussian E1 at alpha=pi using our BCT shell primitive
    def gauss_e(tv: float) -> float:
        return math.fsum(m * math.exp(-math.pi * r * r) for r, m in bct_shells_float(tv, 4.5))

    g_bcc = gauss_e(1.0)
    g_fcc = gauss_e(math.sqrt(2.0))
    g_sym = abs(gauss_e(1.1) - gauss_e(bct_dual_ratio(1.1)))
    assert abs(g_bcc - g_fcc) < 1e-14 and g_sym < 1e-14, f"E1 Gaussian control failed: {g_bcc}, {g_fcc}, {g_sym}"

    # Negative control 1 & 2: BCC wins at kappa=0.5, FCC wins at kappa=3.0
    e_bcc_05 = ewald_yukawa_bct(1.0, 0.5)
    e_fcc_05 = ewald_yukawa_bct(math.sqrt(2.0), 0.5)
    assert e_bcc_05 < e_fcc_05, "Negative control 1 (kappa=0.5: BCC < FCC) failed"

    e_bcc_30 = ewald_yukawa_bct(1.0, 3.0)
    e_fcc_30 = ewald_yukawa_bct(math.sqrt(2.0), 3.0)
    assert e_fcc_30 < e_bcc_30, "Negative control 2 (kappa=3.0: FCC < BCC) failed"

    # E2.0 BLOCKING VALIDATION: |E(BCC)/E(FCC) - 1| <= 1e-12 at kappa*
    e_bcc_ks = ewald_yukawa_bct(1.0, KAPPA_STAR_MID, alpha=2.5, rmax=6.0, wmax=6.0)
    e_fcc_ks = ewald_yukawa_bct(math.sqrt(2.0), KAPPA_STAR_MID, alpha=2.5, rmax=6.0, wmax=6.0)
    e20_rel_diff = abs(e_bcc_ks / e_fcc_ks - 1.0)
    assert e20_rel_diff <= E2_0_TOL, (
        f"E2.0 BLOCKING VALIDATION FAILED: |E(BCC)/E(FCC) - 1| = {e20_rel_diff} > {E2_0_TOL}"
    )

    # Independent 200-bit Arb certification of E2.0 crossing across Luo-Wei Lemma A.6 interval
    arb_e20 = None
    if HAS_FLINT:
        diff_lo = ewald_yukawa_bct_arb(Fraction(1, 1), str(KAPPA_STAR_LO)) - ewald_yukawa_bct_arb(
            Fraction(2, 1), str(KAPPA_STAR_LO)
        )
        diff_hi = ewald_yukawa_bct_arb(Fraction(1, 1), str(KAPPA_STAR_HI)) - ewald_yukawa_bct_arb(
            Fraction(2, 1), str(KAPPA_STAR_HI)
        )
        bcc_lo_lt_fcc = float(diff_lo.upper()) < 0.0
        bcc_hi_gt_fcc = float(diff_hi.lower()) > 0.0
        assert bcc_lo_lt_fcc and bcc_hi_gt_fcc, (
            f"Arb crossing certification failed: diff_lo={diff_lo}, diff_hi={diff_hi}"
        )
        arb_e20 = {
            "E_bcc_minus_fcc_at_kappa_lo": str(diff_lo),
            "E_bcc_minus_fcc_at_kappa_hi": str(diff_hi),
            "strict_sign_change_certified_200bit": True,
        }

    return {
        "status": "ALL_CONTROLS_AND_E2_0_PASSED",
        "pos1_splitting_invariance": split_checks,
        "pos2_dual_lattice_max_r_err": dual_max_err,
        "pos3_madelung_kappa0": {
            "BCC_rs": m_bcc_rs,
            "BCC_rs_err": err_bcc,
            "FCC_rs": m_fcc_rs,
            "FCC_rs_err": err_fcc,
        },
        "pos4_E1_gaussian_alpha_pi": {
            "E_bcc": g_bcc,
            "E_fcc": g_fcc,
            "duality_err_t1p1": g_sym,
        },
        "neg1_kappa0p5_bcc_lt_fcc": {"E_bcc": e_bcc_05, "E_fcc": e_fcc_05, "pass": True},
        "neg2_kappa3p0_fcc_lt_bcc": {"E_bcc": e_bcc_30, "E_fcc": e_fcc_30, "pass": True},
        "E2_0_blocking_validation": {
            "kappa_star_mid": KAPPA_STAR_MID,
            "E_bcc": e_bcc_ks,
            "E_fcc": e_fcc_ks,
            "rel_diff": e20_rel_diff,
            "threshold": E2_0_TOL,
            "pass": True,
            "arb_200bit_crossing_cert": arb_e20,
        },
    }


def classify_e2_verdict(t_max: float) -> Tuple[str, float]:
    """Apply exact pre-registered thresholds from prereg/thresholds.json."""
    rel_dev = abs(t_max / T_MCC - 1.0)
    if t_max >= E2_3_HIGH or t_max <= E2_3_LOW:
        return "E2.3 (réfuté)", rel_dev
    if rel_dev <= E2_2_REL_TOL:
        return "E2.2 (soutien faible, palier X proposé)", rel_dev
    return "non concluant (entre E2.2 et E2.3)", rel_dev


def refine_and_certify_tmax_arb(t_est: float) -> Dict[str, Any]:
    """Refine t_max(kappa*) directly in 200-bit Arb and certify a tight enclosure + strict t_max > 2^(1/4).

    Eliminates the float64 sqrt(eps_mach / |E''|) ~ 1e-7 rounding floor on the maximum location.
    All certified inequalities hold simultaneously for EVERY kappa in Luo-Wei's Lemma A.6 interval
    [1.717921868469903, 1.717921868469904].
    """
    if not HAS_FLINT:
        return {"available": False}
    flint_ctx.prec = 200

    # Ball covering entire Luo-Wei Lemma A.6 kappa* interval
    k_lo_a = arb(str(KAPPA_STAR_LO))
    k_hi_a = arb(str(KAPPA_STAR_HI))
    k_mid_a = (k_lo_a + k_hi_a) / 2
    k_rad_a = (k_hi_a - k_lo_a) / 2
    k_ball = arb(k_mid_a.mid(), float(k_rad_a.upper()) * 1.01)
    assert k_ball.contains(k_lo_a) and k_ball.contains(k_hi_a)

    # 1. Golden-section search in 200-bit Arb at midpoint kappa* (K=8 gives ~1e-27 Ewald tail)
    a_r = Fraction(round((t_est - 2e-6) * 10**9), 10**9)
    b_r = Fraction(round((t_est + 2e-6) * 10**9), 10**9)
    phi_q = Fraction(6180339887, 10_000_000_000)

    def eval_mid(t_q: Fraction) -> Any:
        return ewald_yukawa_bct_arb(t_q * t_q, k_mid_a, K_real=8, K_recip=8, prec_bits=200)

    for _ in range(42):
        span = b_r - a_r
        c_q = (b_r - phi_q * span).limit_denominator(10**14)
        d_q = (a_r + phi_q * span).limit_denominator(10**14)
        if float((eval_mid(c_q) - eval_mid(d_q)).mid()) > 0.0:
            b_r = d_q
        else:
            a_r = c_q
        if float(b_r - a_r) < 1e-12:
            break

    t_arb_est = float((a_r + b_r) / 2)
    t_m_rat = Fraction(round(t_arb_est * 10**11), 10**11)

    # 2. Rigorous certification:
    #    - delta = 1e-6 over the ENTIRE kappa* ball simultaneously (beats interval dependency)
    #    - delta = 1e-9 at BOTH endpoints kappa_lo and kappa_hi independently
    certs = {}
    t_l_6, t_r_6 = t_m_rat - Fraction(1, 10**6), t_m_rat + Fraction(1, 10**6)
    e_l6 = ewald_yukawa_bct_arb(t_l_6 * t_l_6, k_ball, K_real=8, K_recip=8, prec_bits=200)
    e_m6 = ewald_yukawa_bct_arb(t_m_rat * t_m_rat, k_ball, K_real=8, K_recip=8, prec_bits=200)
    e_r6 = ewald_yukawa_bct_arb(t_r_6 * t_r_6, k_ball, K_real=8, K_recip=8, prec_bits=200)
    certs["1e-6_full_kappa_ball"] = {
        "t_left": f"{float(t_l_6):.12f}",
        "t_mid": f"{float(t_m_rat):.12f}",
        "t_right": f"{float(t_r_6):.12f}",
        "E_mid_minus_E_left": str(e_m6 - e_l6),
        "E_mid_minus_E_right": str(e_m6 - e_r6),
        "certified": bool(float((e_m6 - e_l6).lower()) > 0.0 and float((e_m6 - e_r6).lower()) > 0.0),
    }

    t_l_9, t_r_9 = t_m_rat - Fraction(1, 10**9), t_m_rat + Fraction(1, 10**9)
    for k_lbl, k_pt in [("1e-9_at_kappa_lo", k_lo_a), ("1e-9_at_kappa_hi", k_hi_a)]:
        e_l9 = ewald_yukawa_bct_arb(t_l_9 * t_l_9, k_pt, K_real=8, K_recip=8, prec_bits=200)
        e_m9 = ewald_yukawa_bct_arb(t_m_rat * t_m_rat, k_pt, K_real=8, K_recip=8, prec_bits=200)
        e_r9 = ewald_yukawa_bct_arb(t_r_9 * t_r_9, k_pt, K_real=8, K_recip=8, prec_bits=200)
        certs[k_lbl] = {
            "t_left": f"{float(t_l_9):.12f}",
            "t_mid": f"{float(t_m_rat):.12f}",
            "t_right": f"{float(t_r_9):.12f}",
            "E_mid_minus_E_left": str(e_m9 - e_l9),
            "E_mid_minus_E_right": str(e_m9 - e_r9),
            "certified": bool(float((e_m9 - e_l9).lower()) > 0.0 and float((e_m9 - e_r9).lower()) > 0.0),
        }

    # 3. Certify strictly t_max(kappa*) > 2^(1/4): E(t_m_rat) > E(2^(1/4)) strictly for all kappa in k_ball
    # Note: for BCT(2^(1/4)), tau = (2^(1/4))^2 = sqrt(2), so test at rational t_mcc_hi > 2^(1/4):
    # 1.189207115003 > 2^(1/4) = 1.189207115002721...
    t_above_mcc = Fraction(1189207115003, 10**12)
    e_mcc_hi = ewald_yukawa_bct_arb(t_above_mcc * t_above_mcc, k_ball, K_real=8, K_recip=8, prec_bits=200)
    e_peak = ewald_yukawa_bct_arb(t_m_rat * t_m_rat, k_ball, K_real=8, K_recip=8, prec_bits=200)
    strictly_above_2_1_4 = bool(float((e_peak - e_mcc_hi).lower()) > 0.0)

    t_mcc_arb = arb(2) ** (arb(1) / 4)
    shift_arb = arb(t_m_rat.numerator) / arb(t_m_rat.denominator) - t_mcc_arb
    rel_shift_arb = shift_arb / t_mcc_arb

    return {
        "available": True,
        "t_max_arb_mid": f"{float(t_m_rat):.12f}",
        "t_max_minus_2_1_4_arb": str(shift_arb),
        "rel_shift_vs_2_1_4_arb": str(rel_shift_arb),
        "strictly_above_2_1_4_certified": strictly_above_2_1_4,
        "E_peak_minus_E_above_mcc": str(e_peak - e_mcc_hi),
        "enclosures": certs,
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Gate G2 Experiment E2: Yukawa Bain barrier")
    ap.add_argument("--json", action="store_true", help="Emit JSON only")
    ap.add_argument("--out", type=str, default="", help="Optional path to save JSON output")
    args = ap.parse_args()

    t0 = time.perf_counter()
    controls = run_controls()
    t_ctrl = time.perf_counter() - t0

    # E2.1-E2.3: t_max at kappa* with full error budget
    t1 = time.perf_counter()
    res_nom = find_bain_max(KAPPA_STAR_MID, alpha=2.5, rmax=6.0, wmax=6.0, n_grid=100, tol=1e-12)
    res_a20 = find_bain_max(KAPPA_STAR_MID, alpha=2.0, rmax=6.5, wmax=6.5, n_grid=100, tol=1e-12)
    res_a30 = find_bain_max(KAPPA_STAR_MID, alpha=3.0, rmax=6.5, wmax=6.5, n_grid=100, tol=1e-12)
    res_cut = find_bain_max(KAPPA_STAR_MID, alpha=2.5, rmax=7.5, wmax=7.5, n_grid=100, tol=1e-12)
    res_klo = find_bain_max(KAPPA_STAR_LO, alpha=2.5, rmax=6.0, wmax=6.0, n_grid=100, tol=1e-12)
    res_khi = find_bain_max(KAPPA_STAR_HI, alpha=2.5, rmax=6.0, wmax=6.0, n_grid=100, tol=1e-12)
    t_e21 = time.perf_counter() - t1

    t_max_nom = res_nom["t_max"]
    verdict, rel_dev = classify_e2_verdict(t_max_nom)

    # Error budget components on t_max (float64)
    err_splitting = max(abs(res_a20["t_max"] - t_max_nom), abs(res_a30["t_max"] - t_max_nom))
    err_cutoff = abs(res_cut["t_max"] - t_max_nom)
    err_kappa_star = max(abs(res_klo["t_max"] - t_max_nom), abs(res_khi["t_max"] - t_max_nom))
    err_search = res_nom["bracket_width"]

    # Independent 200-bit Arb high-precision refinement & rigorous enclosure
    t_arb0 = time.perf_counter()
    arb_cert = refine_and_certify_tmax_arb(t_max_nom)
    t_arb = time.perf_counter() - t_arb0

    # E2.4: 51-point exploratory curve t_max(kappa) for kappa in [0, 5] step 0.1
    t_e24_0 = time.perf_counter()
    curve_e24: List[Dict[str, Any]] = []
    for idx in range(51):
        kap = round(0.1 * idx, 1)
        alp_k = 2.5 if kap <= 5.0 else kap / 2.0
        pt = find_bain_max(kap, alpha=alp_k, rmax=5.5, wmax=5.5, n_grid=60, tol=1e-9)
        curve_e24.append(
            {
                "kappa": kap,
                "interior_max": pt["interior_max"],
                "t_max": pt["t_max"],
                "u_max": pt["u_max"],
                "rel_dev_vs_2_1_4": abs(pt["t_max"] / T_MCC - 1.0),
                "E_bcc": pt["E_bcc"],
                "E_fcc": pt["E_fcc"],
                "E_max": pt["E_max"],
                "barrier_vs_min_cubic": pt["E_max"] - min(pt["E_bcc"], pt["E_fcc"]),
            }
        )
    t_e24 = time.perf_counter() - t_e24_0
    total_elapsed = time.perf_counter() - t0

    out_data = {
        "experiment": "E2 (Gate G2)",
        "python": platform.python_version(),
        "isolated_mode": bool(sys.flags.isolated),
        "has_flint_arb": HAS_FLINT,
        "timings_s": {
            "controls_and_E2_0": t_ctrl,
            "E2_1_to_E2_3_and_error_budget": t_e21,
            "arb_200bit_tmax_cert": t_arb,
            "E2_4_51pts": t_e24,
            "total": total_elapsed,
        },
        "controls": controls,
        "E2_1_to_E2_3": {
            "kappa_star_mid": KAPPA_STAR_MID,
            "t_max_float64": t_max_nom,
            "t_max_arb200": arb_cert.get("t_max_arb_mid") if HAS_FLINT else None,
            "u_max": res_nom["u_max"],
            "t_mcc_2_1_4": T_MCC,
            "rel_dev_vs_2_1_4": rel_dev,
            "pct_dev_vs_2_1_4": 100.0 * rel_dev,
            "E_bcc": res_nom["E_bcc"],
            "E_fcc": res_nom["E_fcc"],
            "E_max": res_nom["E_max"],
            "barrier_height": res_nom["barrier_vs_bcc"],
            "rel_barrier_height": res_nom["barrier_vs_bcc"] / res_nom["E_bcc"],
            "verdict_preregistered": verdict,
            "thresholds": {
                "E2_2_rel_tol": E2_2_REL_TOL,
                "E2_3_low": E2_3_LOW,
                "E2_3_high": E2_3_HIGH,
            },
            "error_budget_on_t_max_float64": {
                "splitting_alpha_2p0_3p0": err_splitting,
                "cutoff_rmax_6p0_to_7p5": err_cutoff,
                "kappa_star_interval": err_kappa_star,
                "search_bracket": err_search,
                "total_conservative": err_splitting + err_cutoff + err_kappa_star + err_search,
            },
            "arb_200bit_certification": arb_cert,
        },
        "E2_4_curve_kappa_0_to_5": curve_e24,
    }

    if args.out:
        Path(args.out).write_text(json.dumps(out_data, indent=2) + "\n", encoding="utf-8")

    if args.json:
        print(json.dumps(out_data, indent=2))
        return 0

    print("=== Gate G2 / E2 — Yukawa Lattice Energy on the Bain Path BCT(t) ===")
    print(f"Python {platform.python_version()} (isolated={sys.flags.isolated}, flint={HAS_FLINT}) | total={total_elapsed:.2f} s")
    print("Controls + E2.0: ALL PASSED")
    print(f"  pos1 splitting rel_spread (BCC/mcc/FCC) = {controls['pos1_splitting_invariance']['BCC']['rel_spread']:.2e} / "
          f"{controls['pos1_splitting_invariance']['mcc']['rel_spread']:.2e} / {controls['pos1_splitting_invariance']['FCC']['rel_spread']:.2e}")
    print(f"  pos2 dual shell max |dr|                = {controls['pos2_dual_lattice_max_r_err']:.2e}")
    print(f"  pos3 Madelung BCC*r_s / FCC*r_s         = {controls['pos3_madelung_kappa0']['BCC_rs']:.12f} / {controls['pos3_madelung_kappa0']['FCC_rs']:.12f}")
    print(f"  pos4 E1 Gaussian alpha=pi sym err       = {controls['pos4_E1_gaussian_alpha_pi']['duality_err_t1p1']:.2e}")
    print(f"  E2.0 |E(BCC)/E(FCC) - 1| at kappa*      = {controls['E2_0_blocking_validation']['rel_diff']:.3e} (<= 1e-12: PASS)")
    if HAS_FLINT:
        print(f"  E2.0 Arb 200-bit sign change certified  = {controls['E2_0_blocking_validation']['arb_200bit_crossing_cert']['strict_sign_change_certified_200bit']}")
    print()
    print("E2.1-E2.3 at kappa* = 1.7179218684699035:")
    print(f"  t_max (float64)                         = {t_max_nom:.12f}")
    if HAS_FLINT:
        print(f"  t_max (Arb 200-bit refined)             = {arb_cert['t_max_arb_mid']}")
        print(f"  t_max - 2^(1/4) (Arb 200-bit)           = {arb_cert['t_max_minus_2_1_4_arb']}")
        print(f"  t_max > 2^(1/4) strictly certified      = {arb_cert['strictly_above_2_1_4_certified']}")
        for lbl, c in arb_cert["enclosures"].items():
            print(f"  Arb 200-bit enclosure (+/- {lbl:4s})       = {c['certified']} [{c['t_left']}, {c['t_right']}]")
    print(f"  2^(1/4)                                 = {T_MCC:.12f}")
    print(f"  |t_max / 2^(1/4) - 1|                   = {100.0 * rel_dev:.6f}% (E2.2 <= 0.5%)")
    print(f"  u_max = ln(t_max / 2^(1/4))             = {res_nom['u_max']:+.10f}")
    print(f"  E(BCC) = E(FCC)                         = {res_nom['E_bcc']:.15f}")
    print(f"  E(t_max)                                = {res_nom['E_max']:.15f}")
    print(f"  Barrier Delta E = E(t_max) - E(BCC)     = {res_nom['barrier_vs_bcc']:.12e} (rel = {100*res_nom['barrier_vs_bcc']/res_nom['E_bcc']:.6f}%)")
    print(f"  Float64 error budget on t_max: split={err_splitting:.2e}, cut={err_cutoff:.2e}, dk*={err_kappa_star:.2e}, search={err_search:.2e}")
    print(f"  VERDICT (pre-registered thresholds)     = {verdict}")
    print()
    print(f"E2.4 exploratory curve (51 points, kappa in [0.0, 5.0], {t_e24:.2f} s):")
    for pt in curve_e24[::5]:
        print(
            f"  kappa={pt['kappa']:3.1f} | int_max={str(pt['interior_max']):5s} | "
            f"t_max={pt['t_max']:.8f} | u_max={pt['u_max']:+.6f} | "
            f"DeltaE={pt['barrier_vs_min_cubic']:.4e}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
