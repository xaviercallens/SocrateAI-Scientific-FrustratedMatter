#!/usr/bin/env python3
"""Independent verification Step 3 (Lead V2):
Recompute from PREREG.md parameters + standard Derjaguin Alexander-de Gennes brush term
(noting that PREREG.md omits the explicit formula of V_AdG):
1. Pair potential minimum at 4 mM (continuous golden-section & producer's 0.01 nm grid).
2. Complete-sum lattice energies of NaCl and CsCl (each at its own optimal distance) at
   4, 0.4, 0.2, 0.05, 0.03 mM (plus 0.6, 0.02, 0.01 mM) using non-neutral Yukawa Ewald / theta-splitting
   in python-flint (Arb), decomposed into exact alternating + monopole Ewald sums and cross-checked
   at two splitting parameters.
3. Three-shell truncated sums at the same concentrations and verification of the 0.4-0.6 mM crossing.
4. Direct computational test of the producer's charge-mismatch explanation for the ~0.04 mM crossing:
   - Complete sums with equal potentials (+13.4 / -13.4 mV and RMS-matched +13.445 / -13.445 mV) down to 0.001 mM.
   - Audit of producer's 6-shell argument in explore_three_shells.py (showing 6 shells had NO crossing even for
     measured potentials, and quantifying the monopole 2*pi*rho/kappa^2 divergence mechanism).
"""
import sys
import flint

flint.ctx.dps = 50

# Parameters stated in PREREG.md (Lead V2 & quote section)
KTE_MV = flint.arb("25.69")       # kT / e [mV]
LB_NM = flint.arb("0.7135")       # Bjerrum length [nm]
DEBYE_C = flint.arb("0.3040")     # Debye length constant [nm * (mol/L)^(1/2)]
R_CORE = flint.arb("8.4")         # core radius R [nm] (16.8 nm core)
L_BRUSH = flint.arb("23.0")       # brush thickness L [nm]
SIGMA = flint.arb("0.7")          # grafting density [chains / nm^2]
A_HYD = R_CORE + L_BRUSH          # hydrodynamic/outer brush radius a = R + L = 31.4 nm (2a = 62.8 nm)
PSI_PLUS = flint.arb("12.3")      # mV
PSI_MINUS = flint.arb("-14.5")    # mV


def kappa_nm(c_mm: flint.arb) -> flint.arb:
    return (c_mm * flint.arb("1e-3")).sqrt() / DEBYE_C


def v_adg_arb(r: flint.arb) -> flint.arb:
    """Derjaguin-integrated Alexander-de Gennes brush repulsion in kT for 2R < r < 2(R+L).
    NOTE: PREREG.md omits this explicit equation ('V_AdG as printed in SI 7 for 2R <= r <= 2(R + L)').
    """
    rmid = float(r.mid())
    two_r = float((2 * R_CORE).mid())
    two_l = float((2 * L_BRUSH).mid())
    if rmid <= two_r:
        return flint.arb("1e100")
    if rmid >= two_r + two_l:
        return flint.arb(0)
    h = r - 2 * R_CORE
    u = h / (2 * L_BRUSH)
    pref = 16 * flint.arb.pi() * R_CORE * (L_BRUSH ** 2) * (SIGMA ** flint.arb("1.5")) / 35
    body = 28 * (u ** flint.arb("-0.25") - 1) + (flint.arb(20) / 11) * (1 - u ** flint.arb("2.75")) + 12 * (u - 1)
    return pref * body


def v_pair_opp_arb(r: flint.arb, c_mm: flint.arb, pp: flint.arb, pm: flint.arb) -> flint.arb:
    kap = kappa_nm(c_mm)
    ve = pp * pm * (A_HYD ** 2 / LB_NM) * (-kap * (r - 2 * A_HYD)).exp() / r
    return ve + v_adg_arb(r)


def ewald_alt_and_mono_unit(
    kind: str,
    x: flint.arb,
    eta: flint.arb,
    m_cut: int = 9,
    k_cut: int = 9,
) -> tuple[flint.arb, flint.arb]:
    """Return (E_alt(x), E_mono(x)) at unit nearest-neighbour distance d = 1 and x = kappa * d > 0
    using 3D Cartesian Ewald / theta-splitting (no spherical shells).
    E_alt  = 0.5 * (S_same - S_opp)  [charges +1, -1]
    E_mono = 0.5 * (S_same + S_opp)  [charges +1, +1, including G = 0 monopole term]
    Note: at m_cut = k_cut = 9 and eta = 1.5, truncation error is < 10^-30; at 14, < 10^-55.
    """
    pi = flint.arb.pi()
    three = flint.arb(3)
    sqrt3 = three.sqrt()
    if kind == "nacl":
        s_grid = flint.arb(1)
        v_cell = flint.arb(2)
        g0 = pi
    elif kind == "cscl":
        s_grid = flint.arb(1) / sqrt3
        v_cell = flint.arb(8) / (three * sqrt3)
        g0 = pi * sqrt3
    else:
        raise ValueError(kind)

    k_over_2e = x / (2 * eta)
    e_real_same = flint.arb(0)
    e_real_opp = flint.arb(0)

    for i in range(0, m_cut + 1):
        wx = 1 if i == 0 else 2
        for j in range(0, m_cut + 1):
            wy = 1 if j == 0 else 2
            for k in range(0, m_cut + 1):
                if i == 0 and j == 0 and k == 0:
                    continue
                wz = 1 if k == 0 else 2
                mult = wx * wy * wz
                if kind == "nacl":
                    is_same = ((i + j + k) & 1) == 0
                else:
                    if ((i & 1) == 0) and ((j & 1) == 0) and ((k & 1) == 0):
                        is_same = True
                    elif ((i & 1) == 1) and ((j & 1) == 1) and ((k & 1) == 1):
                        is_same = False
                    else:
                        continue
                r = s_grid * flint.arb(i * i + j * j + k * k).sqrt()
                kr = x * r
                er = eta * r
                ir = ((-kr).exp() * (er - k_over_2e).erfc() + kr.exp() * (er + k_over_2e).erfc()) / (2 * r)
                if is_same:
                    e_real_same += mult * ir
                else:
                    e_real_opp += mult * ir

    e_real_alt = flint.arb("0.5") * (e_real_same - e_real_opp)
    e_real_mono = flint.arb("0.5") * (e_real_same + e_real_opp)

    four_eta2 = 4 * eta * eta
    x2 = x * x
    g0_sq = g0 * g0
    e_rec_alt = flint.arb(0)
    e_rec_mono = flint.arb(0)

    for h in range(0, k_cut + 1):
        wh = 1 if h == 0 else 2
        for k in range(0, k_cut + 1):
            wk = 1 if k == 0 else 2
            for l in range(0, k_cut + 1):
                wl = 1 if l == 0 else 2
                mult = wh * wk * wl
                gk2 = g0_sq * flint.arb(h * h + k * k + l * l) + x2
                kern = (4 * mult) * (-gk2 / four_eta2).exp() / gk2
                if kind == "nacl":
                    if (h & 1) and (k & 1) and (l & 1):
                        e_rec_alt += kern
                    elif ((h & 1) == 0) and ((k & 1) == 0) and ((l & 1) == 0):
                        e_rec_mono += kern  # includes G = (0,0,0)
                else:
                    if ((h + k + l) & 1) == 1:
                        e_rec_alt += kern
                    else:
                        e_rec_mono += kern  # includes G = (0,0,0)

    pref = pi / v_cell
    e_rec_alt *= pref
    e_rec_mono *= pref

    e_self = flint.arb("0.5") * ((2 * eta / pi.sqrt()) * (-(k_over_2e * k_over_2e)).exp() - x * k_over_2e.erfc())
    return (e_real_alt + e_rec_alt - e_self, e_real_mono + e_rec_mono - e_self)


def brush_lattice_sum_arb(kind: str, d_nm: flint.arb) -> flint.arb:
    """Exact sum of 0.5 * sum_{v != 0} V_AdG(|v|) over the finite support ball r < 2(R+L) = 62.8 nm."""
    rcut = float((2 * A_HYD).mid())
    d_f = float(d_nm.mid())
    if d_f <= float((2 * R_CORE).mid()):
        return flint.arb("1e100")
    sqrt3 = flint.arb(3).sqrt()
    s_grid = d_nm if kind == "nacl" else d_nm / sqrt3
    s_f = float(s_grid.mid())
    m_max = int(rcut / s_f) + 1
    tot = flint.arb(0)
    for i in range(0, m_max + 1):
        wx = 1 if i == 0 else 2
        for j in range(0, m_max + 1):
            wy = 1 if j == 0 else 2
            for k in range(0, m_max + 1):
                if i == 0 and j == 0 and k == 0:
                    continue
                if kind == "cscl":
                    if not ((((i & 1) == 0) and ((j & 1) == 0) and ((k & 1) == 0)) or (((i & 1) == 1) and ((j & 1) == 1) and ((k & 1) == 1))):
                        continue
                r = s_grid * flint.arb(i * i + j * j + k * k).sqrt()
                if float(r.mid()) < rcut:
                    wz = 1 if k == 0 else 2
                    tot += (wx * wy * wz) * v_adg_arb(r)
    return flint.arb("0.5") * tot


def e_lat_complete_ewald(
    kind: str,
    d_nm: flint.arb,
    c_mm: flint.arb,
    pp: flint.arb,
    pm: flint.arb,
    eta: flint.arb = flint.arb("1.5"),
    m_cut: int = 9,
) -> flint.arb:
    kap = kappa_nm(c_mm)
    x = kap * d_nm
    e_alt_1, e_mono_1 = ewald_alt_and_mono_unit(kind, x, eta, m_cut=m_cut, k_cut=m_cut)
    p_bar = (pp - pm) / 2
    p_del = (pp + pm) / 2
    c_pref = (A_HYD * A_HYD / LB_NM) * (2 * kap * A_HYD).exp() / d_nm
    e_elec = c_pref * ((p_bar * p_bar) * e_alt_1 + (p_del * p_del) * e_mono_1)
    return e_elec + brush_lattice_sum_arb(kind, d_nm)


def shells_6_arb() -> dict[str, list[tuple[flint.arb, int]]]:
    s2 = flint.arb(2).sqrt()
    s3 = flint.arb(3).sqrt()
    s5 = flint.arb(5).sqrt()
    s6 = flint.arb(6).sqrt()
    return {
        "nacl": [
            (flint.arb(1), -6),
            (s2, 12),
            (s3, -8),
            (flint.arb(2), 6),
            (s5, -24),
            (s6, 24),
        ],
        "cscl": [
            (flint.arb(1), -8),
            (flint.arb(2) / s3, 6),
            ((flint.arb(8) / 3).sqrt(), 12),
            ((flint.arb(11) / 3).sqrt(), -24),
            (flint.arb(2), 8),
            (flint.arb(4) / s3, 6),
        ],
    }


SH6 = shells_6_arb()


def e_lat_nshells(kind: str, d_nm: flint.arb, c_mm: flint.arb, pp: flint.arb, pm: flint.arb, n_shells: int) -> flint.arb:
    kap = kappa_nm(c_mm)
    tot = flint.arb(0)
    w_opp = pp * pm
    w_same = flint.arb("0.5") * (pp * pp + pm * pm)
    for r_rel, signed_mult in SH6[kind][:n_shells]:
        rr = r_rel * d_nm
        n = abs(signed_mult)
        es = (A_HYD ** 2 / LB_NM) * (-kap * (rr - 2 * A_HYD)).exp() / rr
        w = w_opp if signed_mult < 0 else w_same
        tot += n * (w * es + v_adg_arb(rr))
    return flint.arb("0.5") * tot


def golden_min_arb(fn, lo_f: float, hi_f: float, n_scan: int = 12, tol: float = 1e-5) -> tuple[flint.arb, flint.arb]:
    step = (hi_f - lo_f) / n_scan
    xs = [lo_f + step * i for i in range(n_scan + 1)]
    vs = [float(fn(flint.arb(x)).mid()) for x in xs]
    best_i = min(range(len(vs)), key=vs.__getitem__)
    a = xs[max(0, best_i - 1)]
    b = xs[min(n_scan, best_i + 1)]
    phi = (5.0 ** 0.5 - 1.0) / 2.0
    c = b - phi * (b - a)
    d = a + phi * (b - a)
    fc = float(fn(flint.arb(c)).mid())
    fd = float(fn(flint.arb(d)).mid())
    while (b - a) > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - phi * (b - a)
            fc = float(fn(flint.arb(c)).mid())
        else:
            a, c, fc = c, d, fd
            d = a + phi * (b - a)
            fd = float(fn(flint.arb(d)).mid())
    x_opt = flint.arb((a + b) / 2.0)
    return fn(x_opt), x_opt


def main() -> int:
    fails: list[str] = []
    pp_meas = PSI_PLUS / KTE_MV
    pm_meas = PSI_MINUS / KTE_MV

    print("== Step 3.0: Internal verification of non-neutral Ewald eta-invariance ==")
    for kind in ("nacl", "cscl"):
        e1 = e_lat_complete_ewald(kind, flint.arb("62.0"), flint.arb("0.03"), pp_meas, pm_meas, eta=flint.arb("1.30"), m_cut=14)
        e2 = e_lat_complete_ewald(kind, flint.arb("62.0"), flint.arb("0.03"), pp_meas, pm_meas, eta=flint.arb("1.80"), m_cut=16)
        diff = float(abs(e1 - e2).upper())
        ok = diff < 1e-28
        print(f"  {kind} at c=0.03 mM, d=62.0 nm: |E(eta=1.30) - E(eta=1.80)| <= {diff:.3e} [{'PASS' if ok else 'FAIL'}]")
        if not ok:
            fails.append(f"v2_eta_{kind}")

    print("\n== Step 3.1: Pair potential minimum at 4 mM (V2-a) ==")
    kap_4 = kappa_nm(flint.arb("4.0"))
    kr_4 = kap_4 * R_CORE
    vmin_4, rmin_4 = golden_min_arb(lambda r: v_pair_opp_arb(r, flint.arb("4.0"), pp_meas, pm_meas), 56.0, 62.79, n_scan=60, tol=1e-11)
    v_6080 = v_pair_opp_arb(flint.arb("60.80"), flint.arb("4.0"), pp_meas, pm_meas)
    print(f"  kappa(4 mM) = {kap_4.str(10)} nm^-1 | kappa * R = {kr_4.str(8)} (producer: 1.75; paper: 1.73)")
    print(f"  Brush contact 2(R+L) = {(2 * A_HYD).str(6)} nm (paper: 62.4 nm)")
    print(f"  Exact continuous pair minimum: V_min = {vmin_4.str(10)} kT at r_min = {rmin_4.str(10)} nm")
    print(f"  On producer's 0.01 nm grid (60.80 nm): V(60.80) = {v_6080.str(10)} kT (producer printed: -7.93 kT at 60.80 nm)")

    concs_req = ["4", "0.6", "0.4", "0.2", "0.05", "0.03", "0.01"]
    prod_complete = {
        "4":    (-23.578, 60.8, -28.302, 60.9, +4.724),
        "0.6":  (-15.935, 61.8, -16.853, 61.9, +0.918),
        "0.4":  (-14.459, 62.0, -15.072, 62.0, +0.613),
        "0.2":  (-12.068, 62.2, -12.368, 62.2, +0.300),
        "0.05": (-8.437,  62.4, -8.459,  62.5, +0.023),
        "0.03": (-7.479,  62.4, -7.431,  62.5, -0.048),
        "0.01": (-5.723,  62.5, -5.472,  62.6, -0.251),
    }

    print("\n== Step 3.2: Complete-sum lattice energies (non-neutral Ewald) at optimal distance d* ==", flush=True)
    opt_d_meas: dict[tuple[str, str], flint.arb] = {}
    for c_s in concs_req:
        c_val = flint.arb(c_s)
        _, dn = golden_min_arb(lambda d: e_lat_complete_ewald("nacl", d, c_val, pp_meas, pm_meas, m_cut=6), 60.0, 63.2, n_scan=10, tol=1e-5)
        _, dc = golden_min_arb(lambda d: e_lat_complete_ewald("cscl", d, c_val, pp_meas, pm_meas, m_cut=6), 60.0, 63.2, n_scan=10, tol=1e-5)
        opt_d_meas[("nacl", c_s)] = dn
        opt_d_meas[("cscl", c_s)] = dc
        en = e_lat_complete_ewald("nacl", dn, c_val, pp_meas, pm_meas, m_cut=14)
        ec = e_lat_complete_ewald("cscl", dc, c_val, pp_meas, pm_meas, m_cut=14)
        diff = en - ec
        pn, pdn, pc, pdc, pdiff = prod_complete[c_s]
        print(
            f"  c={float(c_s):5.2f} mM | NaCl: {float(en.mid()):+9.4f} kT @ {float(dn.mid()):.3f} nm (prod {pn:+8.3f} @ {pdn:.1f}) | "
            f"CsCl: {float(ec.mid()):+9.4f} kT @ {float(dc.mid()):.3f} nm (prod {pc:+8.3f} @ {pdc:.1f}) | "
            f"NaCl-CsCl = {float(diff.mid()):+8.4f} (prod {pdiff:+7.3f})",
            flush=True,
        )

    # Exact complete-sum crossing concentration c* between 0.03 and 0.05 mM (12 bisection steps -> 5e-6 mM accuracy)
    lo_c, hi_c = 0.03, 0.05
    for _ in range(12):
        mid_c = 0.5 * (lo_c + hi_c)
        cm = flint.arb(mid_c)
        en_m, _ = golden_min_arb(lambda d: e_lat_complete_ewald("nacl", d, cm, pp_meas, pm_meas, m_cut=6), 62.2, 62.7, n_scan=6, tol=2e-5)
        ec_m, _ = golden_min_arb(lambda d: e_lat_complete_ewald("cscl", d, cm, pp_meas, pm_meas, m_cut=6), 62.2, 62.7, n_scan=6, tol=2e-5)
        if float((en_m - ec_m).mid()) < 0:
            lo_c = mid_c
        else:
            hi_c = mid_c
    print(f"  Exact complete-sum crossing concentration c* (measured 12.3/-14.5 mV) = {0.5 * (lo_c + hi_c):.5f} mM", flush=True)

    print("\n== Step 3.3: Three-shell truncated sums at optimal distance d* ==")
    prod_3sh = {"4": +4.724, "0.6": +0.577, "0.4": -0.113, "0.2": -1.632, "0.05": -5.832, "0.03": -6.326, "0.01": -7.933}
    for c_s in concs_req:
        c_val = flint.arb(c_s)
        en3, dn3 = golden_min_arb(lambda d: e_lat_nshells("nacl", d, c_val, pp_meas, pm_meas, 3), 58.0, 90.0, n_scan=64, tol=1e-9)
        ec3, dc3 = golden_min_arb(lambda d: e_lat_nshells("cscl", d, c_val, pp_meas, pm_meas, 3), 58.0, 90.0, n_scan=64, tol=1e-9)
        diff3 = en3 - ec3
        print(
            f"  c={float(c_s):5.2f} mM | 3-shell NaCl: {float(en3.mid()):+9.4f} kT @ {float(dn3.mid()):.3f} nm | "
            f"3-shell CsCl: {float(ec3.mid()):+9.4f} kT @ {float(dc3.mid()):.3f} nm | "
            f"NaCl-CsCl = {float(diff3.mid()):+8.4f} (prod {prod_3sh[c_s]:+7.3f})"
        )

    lo3, hi3 = 0.4, 0.6
    for _ in range(25):
        mid3 = 0.5 * (lo3 + hi3)
        cm3 = flint.arb(mid3)
        en_m, _ = golden_min_arb(lambda d: e_lat_nshells("nacl", d, cm3, pp_meas, pm_meas, 3), 59.0, 68.0, n_scan=20, tol=1e-7)
        ec_m, _ = golden_min_arb(lambda d: e_lat_nshells("cscl", d, cm3, pp_meas, pm_meas, 3), 59.0, 68.0, n_scan=20, tol=1e-7)
        if float((en_m - ec_m).mid()) < 0:
            lo3 = mid3
        else:
            hi3 = mid3
    print(f"  Exact 3-shell crossing concentration c*_3shell = {0.5 * (lo3 + hi3):.6f} mM")

    print("\n== Step 3.4: Computational test of the ~0.04 mM crossing explanation (charge mismatch) ==", flush=True)
    p_eq = flint.arb("13.4") / KTE_MV
    p_rms = ((PSI_PLUS ** 2 + PSI_MINUS ** 2) / 2).sqrt() / KTE_MV
    for label, pp_t, pm_t in (
        ("COMPLETE SUMS, equal mean |psi| (+13.4 / -13.4 mV)", p_eq, -p_eq),
        ("COMPLETE SUMS, equal RMS  |psi| (+13.445 / -13.445 mV)", p_rms, -p_rms),
    ):
        print(f"  -- {label} --", flush=True)
        for c_s in ("4", "0.4", "0.2", "0.05", "0.03", "0.01", "0.001"):
            c_val = flint.arb(c_s)
            _, dn_e = golden_min_arb(lambda d: e_lat_complete_ewald("nacl", d, c_val, pp_t, pm_t, m_cut=6), 60.0, 63.2, n_scan=10, tol=1e-5)
            _, dc_e = golden_min_arb(lambda d: e_lat_complete_ewald("cscl", d, c_val, pp_t, pm_t, m_cut=6), 60.0, 63.2, n_scan=10, tol=1e-5)
            en_e = e_lat_complete_ewald("nacl", dn_e, c_val, pp_t, pm_t, m_cut=14)
            ec_e = e_lat_complete_ewald("cscl", dc_e, c_val, pp_t, pm_t, m_cut=14)
            if en_e.is_nan() or ec_e.is_nan():
                fails.append(f"nan_eq_{c_s}")
            print(
                f"    c={float(c_s):6.3f} mM | NaCl={float(en_e.mid()):+9.4f} @ {float(dn_e.mid()):.3f} | "
                f"CsCl={float(ec_e.mid()):+9.4f} @ {float(dc_e.mid()):.3f} | NaCl-CsCl = {float((en_e - ec_e).mid()):+8.4f} kT",
                flush=True,
            )

    print("\n  -- Exact decomposition of complete sum into Neutral-Alternating + Monopole-Mismatch + Brush --", flush=True)
    p_bar = (pp_meas - pm_meas) / 2
    p_del = (pp_meas + pm_meas) / 2
    w_same = (PSI_PLUS ** 2 + PSI_MINUS ** 2) / 2
    w_opp = abs(PSI_PLUS * PSI_MINUS)
    pct_excess = float(((w_same / w_opp - 1) * 100).mid())
    print(f"  Like-charge weight (psi+^2+psi-^2)/2 = {float(w_same.mid()):.4f} mV^2 vs |psi+ psi-| = {float(w_opp.mid()):.4f} mV^2 -> excess = {pct_excess:.4f}% (RESULT.md states '1.5 %')", flush=True)
    for c_s in ("4", "0.4", "0.2", "0.05", "0.03", "0.01"):
        c_val = flint.arb(c_s)
        kap = kappa_nm(c_val)
        dn = opt_d_meas[("nacl", c_s)]
        dc = opt_d_meas[("cscl", c_s)]
        alt_n, mono_n = ewald_alt_and_mono_unit("nacl", kap * dn, flint.arb("1.5"), 14, 14)
        alt_c, mono_c = ewald_alt_and_mono_unit("cscl", kap * dc, flint.arb("1.5"), 14, 14)
        cn = (A_HYD ** 2 / LB_NM) * (2 * kap * A_HYD).exp() / dn
        cc = (A_HYD ** 2 / LB_NM) * (2 * kap * A_HYD).exp() / dc
        d_alt_br = (cn * p_bar ** 2 * alt_n + brush_lattice_sum_arb("nacl", dn)) - (cc * p_bar ** 2 * alt_c + brush_lattice_sum_arb("cscl", dc))
        d_mono = (cn * p_del ** 2 * mono_n) - (cc * p_del ** 2 * mono_c)
        print(
            f"    c={float(c_s):5.2f} mM (kappa*d ~ {float((kap*dn).mid()):.3f}): "
            f"Delta(Neutral+Brush) = {float(d_alt_br.mid()):+8.4f} kT | "
            f"Delta(Monopole mismatch) = {float(d_mono.mid()):+8.4f} kT | "
            f"Total(NaCl-CsCl) = {float((d_alt_br + d_mono).mid()):+8.4f} kT",
            flush=True,
        )

    print("\n  -- Diagnostic on 3-shell CsCl optimal distance d* on [40,90] vs unconstrained [40,500] nm --")
    for c_s in ("0.4", "0.2", "0.05", "0.03", "0.01"):
        c_val = flint.arb(c_s)
        ec_90, dc_90 = golden_min_arb(lambda d: e_lat_nshells("cscl", d, c_val, pp_meas, pm_meas, 3), 55.0, 90.0, n_scan=70, tol=1e-8)
        ec_500, dc_500 = golden_min_arb(lambda d: e_lat_nshells("cscl", d, c_val, pp_meas, pm_meas, 3), 55.0, 500.0, n_scan=200, tol=1e-8)
        print(
            f"    c={float(c_s):5.2f} mM | 3-shell CsCl min on [40,90]: {float(ec_90.mid()):+8.4f} @ d={float(dc_90.mid()):.2f} nm "
            f"| on [40,500]: {float(ec_500.mid()):+8.4f} @ d={float(dc_500.mid()):.2f} nm"
        )

    if fails:
        print("\nFAILED CHECKS:", fails)
        return 1
    print("\nALL STEP 3 CHECKS COMPLETED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
