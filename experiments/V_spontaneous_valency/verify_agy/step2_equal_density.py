#!/usr/bin/env python3
"""Independent verification Step 2 (Lead V3): Equal-density contact-distance ratios
and Yukawa lattice energies at x = 0.3, 2, 8, 20 (plus x = 0.05, 0.1) via certified
Arb Ewald / theta-splitting.
"""
import sys
import flint

flint.ctx.dps = 65


def arb_tail_1d(alpha: flint.arb, m_cut: int) -> tuple[flint.arb, flint.arb]:
    mp1 = flint.arb(m_cut + 1)
    s_m = flint.arb(1)
    for n in range(1, m_cut + 1):
        s_m += 2 * (-alpha * (n * n)).exp()
    num = 2 * (-alpha * mp1 * mp1).exp()
    den = flint.arb(1) - (-2 * alpha * mp1).exp()
    if not (den > 0):
        raise ValueError("Invalid denominator in 1D Gaussian tail bound")
    return s_m, num / den


def arb_box_complement_gaussian(alpha: flint.arb, m_cut: int) -> flint.arb:
    s_m, t_m = arb_tail_1d(alpha, m_cut)
    return 3 * s_m * s_m * t_m + 3 * s_m * t_m * t_m + t_m * t_m * t_m


def i_real_arb(r: flint.arb, kappa: flint.arb, eta: flint.arb) -> flint.arb:
    kr = kappa * r
    er = eta * r
    k_over_2e = kappa / (2 * eta)
    t1 = (-kr).exp() * (er - k_over_2e).erfc()
    t2 = kr.exp() * (er + k_over_2e).erfc()
    return (t1 + t2) / (2 * r)


def ewald_yukawa_general_arb(
    kind: str,
    kappa: flint.arb,
    d_scale: flint.arb,
    eta_unscaled: flint.arb,
    m_real: int = 18,
    k_recip: int = 18,
) -> flint.arb:
    """Direct geometric Ewald sum for lattice `kind` whose nearest opposite-neighbour
    distance is `d_scale` (so s_grid -> s_grid * d_scale, V_cell -> V_cell * d_scale^3,
    g0 -> g0 / d_scale) at inverse screening length `kappa`.
    Uses eta = eta_unscaled / d_scale so real & reciprocal box convergence stay balanced.
    """
    pi = flint.arb.pi()
    three = flint.arb(3)
    sqrt3 = three.sqrt()
    eta = eta_unscaled / d_scale

    if kind == "nacl":
        s_grid = d_scale
        v_cell = flint.arb(2) * (d_scale ** 3)
        g0 = pi / d_scale
    elif kind == "cscl":
        s_grid = d_scale / sqrt3
        v_cell = (flint.arb(8) / (three * sqrt3)) * (d_scale ** 3)
        g0 = (pi * sqrt3) / d_scale
    elif kind == "zns":
        s_grid = d_scale / sqrt3
        v_cell = (flint.arb(16) / (three * sqrt3)) * (d_scale ** 3)
        g0 = (pi * sqrt3) / (2 * d_scale)
    else:
        raise ValueError(f"Unknown lattice: {kind}")

    e_real = flint.arb(0)
    if kind in ("nacl", "cscl"):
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
                    else:
                        if ((i & 1) == 0) and ((j & 1) == 0) and ((k & 1) == 0):
                            r = s_grid * flint.arb(i * i + j * j + k * k).sqrt()
                            e_real += mult * i_real_arb(r, kappa, eta)
                        elif ((i & 1) == 1) and ((j & 1) == 1) and ((k & 1) == 1):
                            r = s_grid * flint.arb(i * i + j * j + k * k).sqrt()
                            e_real -= mult * i_real_arb(r, kappa, eta)
    else:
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

    e_real /= 2
    alpha_real = eta * eta * s_grid * s_grid
    r_min_tail = s_grid * flint.arb(m_real + 1)
    real_tail_bound = (flint.arb("0.5") / r_min_tail) * arb_box_complement_gaussian(alpha_real, m_real)
    e_real += flint.arb(0, real_tail_bound.upper())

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
                else:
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

    pref_recip = pi / v_cell
    e_recip = pref_recip * e_recip_sum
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

    k_over_2e = kappa / (2 * eta)
    i_self = (2 * eta / pi.sqrt()) * (-(k_over_2e * k_over_2e)).exp() - kappa * k_over_2e.erfc()
    e_self = i_self / 2
    return e_real + e_recip - e_self


def main() -> int:
    fails: list[str] = []
    three = flint.arb(3)
    sqrt3 = three.sqrt()

    # Exact number densities at d = 1
    rho_cscl = (three * sqrt3) / 4
    rho_nacl = flint.arb(1)
    rho_zns = (three * sqrt3) / 8

    # Exact contact-distance ratios at equal density (rho = 1): d_L = rho_L(1)^(1/3)
    d_cscl = rho_cscl ** (flint.arb(1) / 3)
    d_nacl = flint.arb(1)
    d_zns = rho_zns ** (flint.arb(1) / 3)  # equals sqrt(3)/2

    print("== Step 2a: Equal-density site densities and contact-distance ratios ==")
    print(f"  rho_CsCl (d=1) = 3*sqrt(3)/4 = {rho_cscl.str(20)} (PREREG: 1.2990, trackv2.py: 1.2990381)")
    print(f"  rho_NaCl (d=1) = 1           = {rho_nacl.str(20)} (PREREG: 1,      trackv2.py: 1.0)")
    print(f"  rho_ZnS  (d=1) = 3*sqrt(3)/8 = {rho_zns.str(20)} (PREREG: 0.6495, trackv2.py: 0.6495191)")
    print(f"  d_CsCl / d_NaCl = (3*sqrt(3)/4)^(1/3) = {d_cscl.str(20)} (PREREG: 1.0911, trackv2.py: 1.0911236)")
    print(f"  d_NaCl / d_NaCl = 1                   = {d_nacl.str(20)} (PREREG: 1,      trackv2.py: 1.0)")
    print(f"  d_ZnS  / d_NaCl = sqrt(3)/2           = {d_zns.str(20)} (PREREG: 0.8660, trackv2.py: 0.8660254)")

    if not ((d_zns - sqrt3 / 2).contains(0)):
        fails.append("zns_ratio_identity")

    scales_exact = {"zns": d_zns, "nacl": d_nacl, "cscl": d_cscl}
    scales_prod = {"zns": flint.arb("0.8660254"), "nacl": flint.arb("1.0"), "cscl": flint.arb("1.0911236")}

    prod_v3 = {
        "0.3": ("-8.03720e-01", "-7.32370e-01", "-6.67036e-01"),
        "2":   ("-2.76552e-01", "-2.26231e-01", "-1.84589e-01"),
        "8":   ("-2.21704e-03", "-9.56733e-04", "-4.91487e-04"),
        "20":  ("-6.93880e-08", "-6.18126e-09", "-1.19414e-09"),
    }

    print("\n== Step 2b: Equal-density Yukawa energies at x = 0.3, 2, 8, 20 (plus x = 0, 0.05, 0.1) ==")
    for x_s in ("0", "0.05", "0.1", "0.3", "2", "8", "20"):
        kap = flint.arb(x_s)
        vals = {}
        for kind in ("zns", "nacl", "cscl"):
            b1 = ewald_yukawa_general_arb(kind, kap, scales_exact[kind], flint.arb("1.35"), 18, 18)
            b2 = ewald_yukawa_general_arb(kind, kap, scales_exact[kind], flint.arb("1.85"), 22, 15)
            if not b1.overlaps(b2):
                fails.append(f"overlap_{kind}_{x_s}")
            vals[kind] = b1.intersection(b2)

        ordered = bool(vals["zns"] < vals["nacl"]) and bool(vals["nacl"] < vals["cscl"])
        print(
            f"x = {x_s:<4} | E_ZnS = {vals['zns'].str(16)} | E_NaCl = {vals['nacl'].str(16)} "
            f"| E_CsCl = {vals['cscl'].str(16)} | ZnS < NaCl < CsCl: {ordered}"
        )
        if not ordered:
            fails.append(f"order_{x_s}")

        if x_s in prod_v3:
            pz, pn, pc = (float(s) for s in prod_v3[x_s])
            # Also evaluate with producer's 7-digit rounded SC constants to explain any 7th-digit difference
            vz_p = float(ewald_yukawa_general_arb("zns", kap, scales_prod["zns"], flint.arb("1.5"), 18, 18).mid())
            vc_p = float(ewald_yukawa_general_arb("cscl", kap, scales_prod["cscl"], flint.arb("1.5"), 18, 18).mid())
            print(
                f"         vs trackv2_output.txt: "
                f"ZnS prod={pz:+.5e} (diff_exact={abs(pz - float(vals['zns'].mid())):.2e}, diff_SC7={abs(pz - vz_p):.2e}) | "
                f"NaCl prod={pn:+.5e} (diff={abs(pn - float(vals['nacl'].mid())):.2e}) | "
                f"CsCl prod={pc:+.5e} (diff_exact={abs(pc - float(vals['cscl'].mid())):.2e}, diff_SC7={abs(pc - vc_p):.2e})"
            )

    if fails:
        print("\nFAILED CHECKS:", fails)
        return 1
    print("\nALL STEP 2 CHECKS PASSED.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
