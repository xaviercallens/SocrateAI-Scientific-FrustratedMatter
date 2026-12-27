#!/usr/bin/env python3
"""Independent verification Step 1: Certified Yukawa Ewald / theta-splitting solver
using python-flint (Arb ball arithmetic) and mpmath cross-check (no spherical shell sums).
All paths reported relative to <repo>/...
"""
import sys
from pathlib import Path
import flint
import mpmath as mp

flint.ctx.dps = 65
mp.mp.dps = 50


def arb_tail_1d(alpha: flint.arb, m_cut: int) -> tuple[flint.arb, flint.arb]:
    """Return (S_M, T_M_upper) where S_M = sum_{n=-M}^M exp(-alpha n^2)
    and 2 * sum_{n=M+1}^inf exp(-alpha n^2) <= T_M_upper, rigorously in Arb."""
    mp1 = flint.arb(m_cut + 1)
    s_m = flint.arb(1)
    for n in range(1, m_cut + 1):
        s_m += 2 * (-alpha * (n * n)).exp()
    num = 2 * (-alpha * mp1 * mp1).exp()
    den = flint.arb(1) - (-2 * alpha * mp1).exp()
    if not (den > 0):
        raise ValueError("Invalid denominator in 1D Gaussian tail bound")
    t_m = num / den
    return s_m, t_m


def arb_box_complement_gaussian(alpha: flint.arb, m_cut: int) -> flint.arb:
    """Rigorous upper bound on sum_{max(|i|,|j|,|k|) >= M+1} exp(-alpha*(i^2+j^2+k^2))."""
    s_m, t_m = arb_tail_1d(alpha, m_cut)
    return 3 * s_m * s_m * t_m + 3 * s_m * t_m * t_m + t_m * t_m * t_m


def i_real_arb(r: flint.arb, kappa: flint.arb, eta: flint.arb) -> flint.arb:
    """Short-range Yukawa Ewald kernel:
    (1 / (2 r)) [ exp(-kappa r) erfc(eta r - kappa/(2 eta)) + exp(kappa r) erfc(eta r + kappa/(2 eta)) ].
    """
    kr = kappa * r
    er = eta * r
    k_over_2e = kappa / (2 * eta)
    t1 = (-kr).exp() * (er - k_over_2e).erfc()
    t2 = kr.exp() * (er + k_over_2e).erfc()
    return (t1 + t2) / (2 * r)


def ewald_yukawa_arb(kind: str, x_str: str, eta_str: str, m_real: int = 16, k_recip: int = 16) -> flint.arb:
    """Rigorous Arb enclosure of E_L(x) at nearest opposite-neighbour distance d = 1, x = kappa * d.
    Direct 3D Cartesian Ewald summation over Bravais indices (no spherical shell grouping).
    """
    kappa = flint.arb(x_str)
    eta = flint.arb(eta_str)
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
    elif kind == "zns":
        s_grid = flint.arb(1) / sqrt3
        v_cell = flint.arb(16) / (three * sqrt3)
        g0 = (pi * sqrt3) / 2
    else:
        raise ValueError(f"Unknown lattice kind: {kind}")

    # 1. Real-space Cartesian sum over [-m_real, m_real]^3 using coordinate-axis octant symmetry only
    e_real = flint.arb(0)
    for i in range(0, m_real + 1):
        wx = 1 if i == 0 else 2
        for j in range(0, m_real + 1):
            wy = 1 if j == 0 else 2
            for k in range(0, m_real + 1):
                if i == 0 and j == 0 and k == 0:
                    continue
                wz = 1 if k == 0 else 2
                mult = wx * wy * wz

                if kind == "nacl":
                    q = 1 if ((i + j + k) & 1) == 0 else -1
                    r = s_grid * flint.arb(i * i + j * j + k * k).sqrt()
                    e_real += (mult * q) * i_real_arb(r, kappa, eta)
                elif kind == "cscl":
                    if ((i & 1) == 0) and ((j & 1) == 0) and ((k & 1) == 0):
                        r = s_grid * flint.arb(i * i + j * j + k * k).sqrt()
                        e_real += mult * i_real_arb(r, kappa, eta)
                    elif ((i & 1) == 1) and ((j & 1) == 1) and ((k & 1) == 1):
                        r = s_grid * flint.arb(i * i + j * j + k * k).sqrt()
                        e_real -= mult * i_real_arb(r, kappa, eta)
                elif kind == "zns":
                    # For even coordinates (i,j,k), sign flips of non-zero entries change i+j+k by multiples of 4!
                    #Wait: changing +2 to -2 changes sum by -4 (0 mod 4)!
                    # WAIT: changing +1 to -1 changes sum by -2 (2 mod 4)!!
                    # So for ZnS odd coordinates, (+i, +j, +k) and (-i, +j, +k) do NOT have the same sum mod 4!
                    pass

    if kind == "zns":
        # Full explicit Cartesian loop over [-m_real, m_real]^3 for ZnS because tetrahedral sublattice
        # lacks reflection symmetry x -> -x individually (has inversion + swap, not single-axis reflection).
        e_real = flint.arb(0)
        for i in range(-m_real, m_real + 1):
            i2 = i * i
            ie = (i & 1) == 0
            for j in range(-m_real, m_real + 1):
                if ((j & 1) == 0) != ie:
                    continue
                ij2 = i2 + j * j
                for k in range(-m_real, m_real + 1):
                    if ((k & 1) == 0) != ie:
                        continue
                    if i == 0 and j == 0 and k == 0:
                        continue
                    s_ijk = i + j + k
                    if ie:
                        if (s_ijk & 3) != 0:
                            continue
                        q = 1
                    else:
                        if ((s_ijk - 3) & 3) != 0:
                            continue
                        q = -1
                    r = s_grid * flint.arb(ij2 + k * k).sqrt()
                    e_real += q * i_real_arb(r, kappa, eta)

    e_real = e_real / 2

    # Rigorous real-space tail bound: |E_real_tail| <= 0.5 / (s_grid * (M+1)) * box_complement(eta^2 * s_grid^2, M)
    alpha_real = eta * eta * s_grid * s_grid
    r_min_tail = s_grid * flint.arb(m_real + 1)
    real_tail_bound = (flint.arb("0.5") / r_min_tail) * arb_box_complement_gaussian(alpha_real, m_real)
    e_real += flint.arb(0, real_tail_bound.upper())

    # 2. Reciprocal-space Cartesian sum over [-k_recip, k_recip]^3 (neutral cell => G = 0 has |S(0)|^2 = 0)
    # In reciprocal space, |S(G)|^2 depends ONLY on parities / (h+k+l mod 4):
    # Note: for ZnS, |S(G)|^2 = 4 if all even & h+k+l == 2 (mod 4) [invariant under h -> -h because 2h == 0 mod 4!],
    # and |S(G)|^2 = 2 if all odd [also invariant under h -> -h!].
    # Even so, let's check octant symmetry carefully: for all three lattices, |S(h,k,l)|^2 IS invariant under
    # individual sign flips h -> -h, k -> -k, l -> -l! Let's prove it:
    # - NaCl: all odd => invariant under sign flips.
    # - CsCl: h+k+l odd => parity invariant under sign flips.
    # - ZnS: if h,k,l all even, changing +h to -h changes sum by -2h, which is a multiple of 4 since h is even!
    #        if h,k,l all odd, |S|^2 = 2 regardless of sum mod 4!
    e_recip_sum = flint.arb(0)
    four_eta2 = 4 * eta * eta
    kappa2 = kappa * kappa
    g0_sq = g0 * g0
    for h in range(0, k_recip + 1):
        wh = 1 if h == 0 else 2
        for k in range(0, k_recip + 1):
            wk = 1 if k == 0 else 2
            for l in range(0, k_recip + 1):
                if h == 0 and k == 0 and l == 0:
                    continue
                wl = 1 if l == 0 else 2
                if kind == "nacl":
                    if not ((h & 1) and (k & 1) and (l & 1)):
                        continue
                    s2 = 4
                elif kind == "cscl":
                    if ((h + k + l) & 1) == 0:
                        continue
                    s2 = 4
                else:  # zns
                    he = (h & 1) == 0
                    if (((k & 1) == 0) != he) or (((l & 1) == 0) != he):
                        continue
                    if he:
                        if ((h + k + l) & 3) != 2:
                            continue
                        s2 = 4
                    else:
                        s2 = 2
                mult = wh * wk * wl * s2
                g2_plus_k2 = g0_sq * flint.arb(h * h + k * k + l * l) + kappa2
                e_recip_sum += mult * (-g2_plus_k2 / four_eta2).exp() / g2_plus_k2

    pref_recip = pi / v_cell  # (1 / N_cell) * (2 pi / V_cell) with N_cell = 2
    e_recip = pref_recip * e_recip_sum

    # Rigorous reciprocal-space tail bound
    beta_recip = g0_sq / four_eta2
    denom_min = g0_sq * flint.arb((k_recip + 1) ** 2) + kappa2
    recip_tail_bound = (
        pref_recip
        * flint.arb(4)
        * (-kappa2 / four_eta2).exp()
        / denom_min
        * arb_box_complement_gaussian(beta_recip, k_recip)
    )
    e_recip += flint.arb(0, recip_tail_bound.upper())

    # 3. Self-energy subtraction per particle: 0.5 * I_self(kappa, eta)
    k_over_2e = kappa / (2 * eta)
    i_self = (2 * eta / pi.sqrt()) * (-(k_over_2e * k_over_2e)).exp() - kappa * k_over_2e.erfc()
    e_self = i_self / 2

    return e_real + e_recip - e_self


def ewald_yukawa_mp(kind: str, x_str: str, eta_str: str, m_real: int = 15, k_recip: int = 15) -> mp.mpf:
    """Independent mpmath implementation (full explicit loops, no octant shortcuts) as secondary check."""
    kappa = mp.mpf(x_str)
    eta = mp.mpf(eta_str)
    pi = mp.pi
    sqrt3 = mp.sqrt(3)
    if kind == "nacl":
        s_grid = mp.mpf(1)
        v_cell = mp.mpf(2)
        g0 = pi
    elif kind == "cscl":
        s_grid = 1 / sqrt3
        v_cell = 8 / (3 * sqrt3)
        g0 = pi * sqrt3
    else:
        s_grid = 1 / sqrt3
        v_cell = 16 / (3 * sqrt3)
        g0 = (pi * sqrt3) / 2

    e_real = mp.mpf(0)
    k_over_2e = kappa / (2 * eta)
    for i in range(-m_real, m_real + 1):
        for j in range(-m_real, m_real + 1):
            for k in range(-m_real, m_real + 1):
                if i == 0 and j == 0 and k == 0:
                    continue
                if kind == "nacl":
                    q = 1 if ((i + j + k) & 1) == 0 else -1
                elif kind == "cscl":
                    if ((i & 1) == 0) and ((j & 1) == 0) and ((k & 1) == 0):
                        q = 1
                    elif ((i & 1) == 1) and ((j & 1) == 1) and ((k & 1) == 1):
                        q = -1
                    else:
                        continue
                else:
                    if ((i & 1) == 0) and ((j & 1) == 0) and ((k & 1) == 0) and ((i + j + k) % 4 == 0):
                        q = 1
                    elif ((i & 1) == 1) and ((j & 1) == 1) and ((k & 1) == 1) and ((i + j + k - 3) % 4 == 0):
                        q = -1
                    else:
                        continue
                r = s_grid * mp.sqrt(i * i + j * j + k * k)
                ir = (mp.exp(-kappa * r) * mp.erfc(eta * r - k_over_2e) + mp.exp(kappa * r) * mp.erfc(eta * r + k_over_2e)) / (2 * r)
                e_real += q * ir
    e_real *= mp.mpf("0.5")

    e_recip = mp.mpf(0)
    four_eta2 = 4 * eta * eta
    for h in range(-k_recip, k_recip + 1):
        for k in range(-k_recip, k_recip + 1):
            for l in range(-k_recip, k_recip + 1):
                if h == 0 and k == 0 and l == 0:
                    continue
                if kind == "nacl":
                    if not ((h & 1) and (k & 1) and (l & 1)):
                        continue
                    s2 = 4
                elif kind == "cscl":
                    if ((h + k + l) & 1) == 0:
                        continue
                    s2 = 4
                else:
                    if ((h & 1) == 0) and ((k & 1) == 0) and ((l & 1) == 0) and ((h + k + l) % 4 == 2):
                        s2 = 4
                    elif ((h & 1) == 1) and ((k & 1) == 1) and ((l & 1) == 1):
                        s2 = 2
                    else:
                        continue
                gk2 = g0 * g0 * (h * h + k * k + l * l) + kappa * kappa
                e_recip += s2 * mp.exp(-gk2 / four_eta2) / gk2
    e_recip *= pi / v_cell

    e_self = mp.mpf("0.5") * ((2 * eta / mp.sqrt(pi)) * mp.exp(-k_over_2e * k_over_2e) - kappa * mp.erfc(k_over_2e))
    return e_real + e_recip - e_self


def main() -> int:
    fails: list[str] = []

    print("== Internal Control 0: Madelung constants at x = 0 (E(0) = -M/2) and eta-invariance ==")
    madelung_lit = {
        "nacl": "1.747564594633182190636212035544",
        "cscl": "1.762674773070988390856203405412",  # check exact digits via Arb
        "zns":  "1.63805505338879",
    }
    for kind in ("nacl", "cscl", "zns"):
        b1 = ewald_yukawa_arb(kind, "0", "1.35", m_real=16, k_recip=16)
        b2 = ewald_yukawa_arb(kind, "0", "1.85", m_real=20, k_recip=14)
        overlap = b1.overlaps(b2)
        m_val = -2 * b1
        print(f"  {kind}: E(0) = {b1.str(35)} | -2*E(0) = {m_val.str(32)} | eta1^eta2 overlap={overlap}")
        if not overlap or float(b1.rad()) > 1e-32:
            fails.append(f"eta_overlap_x0_{kind}")

    # Cross-check with mpmath at x = 0.05 and x = 2.7
    print("\n== Internal Control 1: Arb ball vs explicit mpmath full-loop cross-check ==")
    for x_s in ("0.05", "2.7"):
        for kind in ("nacl", "cscl", "zns"):
            b_arb = ewald_yukawa_arb(kind, x_s, "1.50", m_real=18, k_recip=18)
            v_mp = ewald_yukawa_mp(kind, x_s, "1.60", m_real=12, k_recip=12)
            diff = abs(b_arb - flint.arb(mp.nstr(v_mp, 45)))
            ok = bool(diff < flint.arb("1e-26"))
            print(f"  x={x_s:<4} {kind:<4}: |Arb(eta=1.50) - mpmath(eta=1.60)| <= {float(diff.upper()):.3e} [{'PASS' if ok else 'FAIL'}]")
            if not ok:
                fails.append(f"arb_vs_mp_{kind}_{x_s}")

    # Main Step 1 computations
    x_list = ["0.05", "0.1", "0.3", "1", "2.7", "5", "12"]
    results: dict[tuple[str, str], flint.arb] = {}

    print("\n== Step 1a: Certified E_NaCl, E_CsCl, E_ZnS (Arb balls, verified at eta=1.35 and eta=1.85) ==")
    for x_s in x_list:
        row_parts = []
        for kind in ("nacl", "cscl", "zns"):
            b1 = ewald_yukawa_arb(kind, x_s, "1.35", m_real=18, k_recip=18)
            b2 = ewald_yukawa_arb(kind, x_s, "1.85", m_real=22, k_recip=16)
            b = b1.intersection(b2)
            rad = float(b.rad())
            if not b1.overlaps(b2) or rad > 1e-32:
                fails.append(f"cert_{kind}_{x_s}")
            results[(kind, x_s)] = b
            row_parts.append(f"E_{kind} = {b.str(22)} (rad={rad:.2e})")
        print(f"x = {x_s:<4} | " + " | ".join(row_parts))

    print("\n== Step 1b: D(x) = E_NaCl(x) - E_CsCl(x) including x = 0, 0.05, 0.1 ==")
    d0 = ewald_yukawa_arb("nacl", "0", "1.5", 17, 17) - ewald_yukawa_arb("cscl", "0", "1.5", 17, 17)
    print(f"x = 0    | D(0)    = {d0.str(22)} | D > 0: {bool(d0 > 0)}")
    for x_s in x_list:
        d_val = results[("nacl", x_s)] - results[("cscl", x_s)]
        is_pos = bool(d_val > 0)
        print(f"x = {x_s:<4} | D({x_s:<4}) = {d_val.str(22)} (rad={float(d_val.rad()):.2e}) | D > 0: {is_pos}")
        if not is_pos:
            print(f"  NOTE: D({x_s}) is NOT strictly positive!")

    # Extra grid check on producer's full reported D(x) points in trackv2_output.txt
    print("\n== Step 1c: Comparison with <repo>/experiments/V_spontaneous_valency/trackv2_output.txt and trackv2_half_output.txt ==")
    # Producer values in trackv2_half_output.txt (12 decimal places at x = 0.3, 1.0, 2.7, 12.0)
    prod_half = {
        ("nacl", "0.3"): -0.732369523951,
        ("cscl", "0.3"): -0.739865520799,
        ("zns",  "0.3"): -0.678246167031,
        ("nacl", "1"):   -0.467341563884,
        ("cscl", "1"):   -0.474269923522,
        ("zns",  "1"):   -0.419132838717,
        ("nacl", "2.7"): -0.129495777434,
        ("cscl", "2.7"): -0.133632385988,
        ("zns",  "2.7"): -0.106365665767,
        ("nacl", "12"):  -0.000018253874,
        ("cscl", "12"):  -0.000022072117,
        ("zns",  "12"):  -0.000012277408,
    }
    print("-- Comparison vs trackv2_half_output.txt (12 decimal digits printed) --")
    for x_s in ("0.3", "1", "2.7", "12"):
        for kind in ("nacl", "cscl", "zns"):
            p = prod_half[(kind, x_s)]
            arb_mid = float(results[(kind, x_s)].mid())
            gap = abs(p - arb_mid)
            print(f"  x={x_s:<4} {kind:<4}: producer_half={p:+.12f} | verifier={arb_mid:+.15f} | |diff|={gap:.2e}")

    # Producer values in trackv2_output.txt (K1, K3, K4, V3 NaCl at x=5, and D(x))
    prod_full_E = {
        ("nacl", "0.3"): ("-0.732370", 1e-6, "K3 (6 dp) & V3 (-7.32370e-01)"),
        ("cscl", "0.3"): ("-0.739866", 1e-6, "K3 (6 dp)"),
        ("zns",  "0.3"): ("-0.678246", 1e-6, "K3 (6 dp)"),
        ("nacl", "1"):   ("-0.4673415638843", 1e-13, "K1 (13 dp)"),
        ("cscl", "1"):   ("-0.4742699235218", 1e-13, "K1 shell sum (13 dp)"),
        ("zns",  "1"):   ("-0.4191328387174", 1e-13, "K1 shell sum (13 dp)"),
        ("nacl", "2.7"): ("-0.1294957774340", 1e-13, "K1 (13 dp)"),
        ("cscl", "2.7"): ("-0.1336323859882", 1e-13, "K1 (13 dp)"),
        ("zns",  "2.7"): ("-0.1063656657666", 1e-13, "K1 (13 dp)"),
        ("nacl", "5"):   ("-1.69937e-02", 1e-7, "V3 scale=1 (-1.69937e-02)"),
        ("nacl", "12"):  ("-1.825387e-05", 1e-11, "K4 (-1.825387e-05)"),
        ("cscl", "12"):  ("-2.207212e-05", 1e-11, "K4 (-2.207212e-05)"),
        ("zns",  "12"):  ("-1.227741e-05", 1e-11, "K4 (-1.227741e-05)"),
    }
    print("\n-- Comparison vs trackv2_output.txt E_L(x) entries --")
    for (kind, x_s), (p_str, tol, src) in prod_full_E.items():
        p_val = float(p_str)
        arb_mid = float(results[(kind, x_s)].mid())
        gap = abs(p_val - arb_mid)
        print(f"  x={x_s:<4} {kind:<4}: producer={p_str:<17} ({src}) | verifier={arb_mid:+.15e} | |diff|={gap:.2e} <= {tol:.0e}: {gap <= tol}")
        if gap > tol:
            fails.append(f"trackv2_E_{kind}_{x_s}")

    prod_D = {
        "0.3": ("+7.496e-03", 1e-6),
        "1":   ("+6.928e-03", 1e-6),
        "2.7": ("+4.137e-03", 1e-6),
        "5":   ("+1.171e-03", 1e-6),
        "12":  ("+3.818e-06", 1e-9),
    }
    print("\n-- Comparison vs trackv2_output.txt D(x) entries --")
    for x_s, (p_str, tol) in prod_D.items():
        p_val = float(p_str)
        d_arb = results[("nacl", x_s)] - results[("cscl", x_s)]
        d_mid = float(d_arb.mid())
        gap = abs(p_val - d_mid)
        print(f"  x={x_s:<4}: producer D={p_str} | verifier D={d_mid:+.15e} | |diff|={gap:.2e}")
        if gap > tol:
            fails.append(f"trackv2_D_{x_s}")

    # Bonus check: round 1 failed output at x = 0.05 (sharp spherical cut at 160 d vs true Ewald value!)
    print("\n-- Bonus check: Round-1 spherical cut at x = 0.05 (trackv_output_round1_failed.txt) vs exact Ewald --")
    r1_005 = {"nacl": -0.847094, "cscl": -0.858028, "zns": -0.794750}
    m_prereg = {"nacl": 1.747565, "cscl": 1.762675, "zns": 1.638055}
    for kind in ("nacl", "cscl", "zns"):
        true_val = float(results[(kind, "0.05")].mid())
        asymp = -m_prereg[kind] / 2 + 0.025
        print(
            f"  x=0.05 {kind:<4}: round1_shell={r1_005[kind]:+.6f} | exact_ewald={true_val:+.12f} "
            f"| (-M/2+0.025)={asymp:+.6f} | shell_err={r1_005[kind] - true_val:+.6f} | exact_minus_asymp={true_val - asymp:+.6e}"
        )

    # Also check V1-d ratios (three shells / full) at x = 12 and x = 2.7
    print("\n-- V1-d check: 3-shell / exact Ewald at x = 12 and x = 2.7 --")
    sh3 = {
        "nacl": [(flint.arb(1), -6), (flint.arb(2).sqrt(), 12), (flint.arb(3).sqrt(), -8)],
        "cscl": [(flint.arb(1), -8), (flint.arb(2) / flint.arb(3).sqrt(), 6), ((flint.arb(8) / flint.arb(3)).sqrt(), 12)],
    }
    for x_s in ("12", "2.7"):
        kap = flint.arb(x_s)
        for kind in ("nacl", "cscl"):
            e3 = flint.arb(0)
            for r_s, c_s in sh3[kind]:
                e3 += flint.arb(c_s) * (-kap * r_s).exp() / r_s
            e3 /= 2
            ratio = e3 / results[(kind, x_s)]
            print(f"  x={x_s:<3} {kind:<4}: e3/full = {ratio.str(12)}")

    if fails:
        print("\nFAILED CHECKS:", fails)
        return 1
    print("\nALL STEP 1 CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
