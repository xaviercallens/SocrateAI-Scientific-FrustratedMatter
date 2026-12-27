#!/usr/bin/env python3
"""Independent verification Step 5: One mutant of the verifier's choice.

Mutant tested: Omitting the Yukawa screening self-energy correction `-kappa * erfc(kappa / (2 * eta))`
from `I_self(kappa, eta)` in the 3D Yukawa Ewald decomposition (a classic bug when adapting a
Coulomb Ewald solver to Yukawa interactions, keeping only `(2*eta/sqrt(pi)) * exp(-kappa^2/(4*eta^2))`).

Adversarial properties tested by computation:
1. Passes the x = 0 Madelung-constant control to >35 digits (vanishes identically at kappa = 0).
2. Cancels identically out of equal-contact D(x) = E_NaCl(x) - E_CsCl(x) when both lattices share eta!
3. Corrupts every individual E_L(x) for x > 0 by -0.5 * x * erfc(x / (2*eta)), and corrupts equal-density
   energy differences (Lead V3) where contact scales d_L differ across lattices.
4. Killed decisively by our two-eta invariance gate (`eta = 1.35` vs `eta = 1.85` Arb ball overlap check).
"""
import sys
import flint

flint.ctx.dps = 60


def ewald_yukawa_with_mutant_flag(
    kind: str,
    kappa: flint.arb,
    d_scale: flint.arb,
    eta_unscaled: flint.arb,
    drop_yukawa_self_erfc: bool = False,
    m_real: int = 16,
    k_recip: int = 16,
) -> flint.arb:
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
    else:
        raise ValueError(kind)

    k_over_2e = kappa / (2 * eta)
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
                else:
                    if ((i & 1) == 0) and ((j & 1) == 0) and ((k & 1) == 0):
                        q = 1
                    elif ((i & 1) == 1) and ((j & 1) == 1) and ((k & 1) == 1):
                        q = -1
                    else:
                        continue
                r = s_grid * flint.arb(i * i + j * j + k * k).sqrt()
                kr = kappa * r
                er = eta * r
                ir = ((-kr).exp() * (er - k_over_2e).erfc() + kr.exp() * (er + k_over_2e).erfc()) / (2 * r)
                e_real += (mult * q) * ir
    e_real /= 2

    four_eta2 = 4 * eta * eta
    kappa2 = kappa * kappa
    g0_sq = g0 * g0
    e_recip = flint.arb(0)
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
                else:
                    if ((h + k + l) & 1) == 0:
                        continue
                mult = wh * wk * wl * 4
                gk2 = g0_sq * flint.arb(h * h + k * k + l * l) + kappa2
                e_recip += mult * (-gk2 / four_eta2).exp() / gk2
    e_recip *= pi / v_cell

    if drop_yukawa_self_erfc:
        # MUTANT: omits `- kappa * erfc(kappa / (2 * eta))`
        i_self = (2 * eta / pi.sqrt()) * (-(k_over_2e * k_over_2e)).exp()
    else:
        i_self = (2 * eta / pi.sqrt()) * (-(k_over_2e * k_over_2e)).exp() - kappa * k_over_2e.erfc()
    return e_real + e_recip - (i_self / 2)


def main() -> int:
    d1 = flint.arb(1)
    d_cscl_eq = ((flint.arb(3) * flint.arb(3).sqrt()) / 4) ** (flint.arb(1) / 3)

    print("== Step 5: Verifier Mutant Test (Omitting Yukawa self-energy `-kappa*erfc(kappa/(2*eta))` term) ==")

    # 1. Check x = 0 survival
    e0_exact = ewald_yukawa_with_mutant_flag("nacl", flint.arb(0), d1, flint.arb("1.35"), drop_yukawa_self_erfc=False)
    e0_mut = ewald_yukawa_with_mutant_flag("nacl", flint.arb(0), d1, flint.arb("1.35"), drop_yukawa_self_erfc=True)
    print(f"1. At x = 0 (Madelung control): |E_mut(0) - E_exact(0)| = {float(abs(e0_mut - e0_exact).upper()):.3e} (survives x=0 control!)")

    # 2. Check cancellation in equal-contact D(x) at shared eta = 1.35
    x1 = flint.arb("1")
    d_exact = (
        ewald_yukawa_with_mutant_flag("nacl", x1, d1, flint.arb("1.35"), False)
        - ewald_yukawa_with_mutant_flag("cscl", x1, d1, flint.arb("1.35"), False)
    )
    d_mut = (
        ewald_yukawa_with_mutant_flag("nacl", x1, d1, flint.arb("1.35"), True)
        - ewald_yukawa_with_mutant_flag("cscl", x1, d1, flint.arb("1.35"), True)
    )
    print(f"2. Equal-contact D(1) at common eta=1.35: |D_mut(1) - D_exact(1)| = {float(abs(d_mut - d_exact).upper()):.3e} (cancels out of D(x)!)")

    # 3. Corruption of individual E_NaCl(1) and equal-density difference E_NaCl - E_CsCl at x = 1
    en_exact = ewald_yukawa_with_mutant_flag("nacl", x1, d1, flint.arb("1.35"), False)
    en_mut_135 = ewald_yukawa_with_mutant_flag("nacl", x1, d1, flint.arb("1.35"), True)
    en_mut_185 = ewald_yukawa_with_mutant_flag("nacl", x1, d1, flint.arb("1.85"), True)
    print(f"3. Individual energy corruption at x = 1: E_exact = {float(en_exact.mid()):+.12f} vs E_mut(eta=1.35) = {float(en_mut_135.mid()):+.12f} (err = {float((en_mut_135 - en_exact).mid()):+.6f})")

    eq_diff_exact = en_exact - ewald_yukawa_with_mutant_flag("cscl", x1, d_cscl_eq, flint.arb("1.35"), False)
    eq_diff_mut = en_mut_135 - ewald_yukawa_with_mutant_flag("cscl", x1, d_cscl_eq, flint.arb("1.35"), True)
    print(
        f"4. Equal-density (E_NaCl - E_CsCl) at x = 1: exact = {float(eq_diff_exact.mid()):+.8f} vs mutant = {float(eq_diff_mut.mid()):+.8f} "
        f"(corrupted by {float((eq_diff_mut - eq_diff_exact).mid()):+.6f} because eta = eta_0 / d_scale differs!)"
    )

    # 4. Detection/kill by our two-eta invariance control
    eta_gap = abs(en_mut_135 - en_mut_185)
    killed = not en_mut_135.overlaps(en_mut_185) and bool(eta_gap > flint.arb("1e-2"))
    print(
        f"5. Two-eta invariance gate (eta=1.35 vs eta=1.85): |E_mut(1.35) - E_mut(1.85)| = {float(eta_gap.mid()):.6e}, "
        f"Arb overlap = {en_mut_135.overlaps(en_mut_185)} -> MUTANT KILLED: {killed}"
    )

    if not killed:
        print("ERROR: Mutant was NOT killed!")
        return 1
    print("\nSTEP 5 MUTANT TEST PASSED (MUTANT KILLED).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
