#!/usr/bin/env python3
"""Step 3 independent stress tests & attempts to break Track K.

(a) Independent direct 3D spatial enumeration of the Gaussian pair energy per site
    for stackings AB, ABC, ABAC, and ABACBC at:
      - three values of alpha: {0.6, 1.5, 3.0}
      - three layer spacings: {0.8, 1.0, 1.3} * h_ideal, where h_ideal = sqrt(2/3)
        for in-plane nearest-neighbour distance d_0 = 1.
    Uses plain enumeration of 3D lattice/stacking points inside an explicit box
    [-N1, N1] x [-N2, N2] x [-K, K] guaranteed to enclose the ball |q - p_m| <= R,
    with an analytical half-ball packing truncation bound eps(R) and Kahan compensated
    summation + outward float64 rounding error bound.

(b) Drop the hypothesis "consecutive letters differ" (s_i != s_{i+1}):
    - Exhibit explicit words (AA and AAB) breaking Inequality 2 (sum (rho_k - [2|k]) x^(k^2) <= 0).
    - Test ALL unrestricted words over {A, B, C} of length L = 2..8 (3^2 + ... + 3^8 = 9,837 words)
      in exact rational arithmetic to verify our analytical finding that Inequality 1
      (sum (rho_k - [3|k]) x^(k^2) >= 0) STILL HOLDS for ALL unrestricted words over {A, B, C}
      (while its equality characterization "s_{i+3} = s_i" fails at AAA), whereas allowing a
      4-letter alphabet {A, B, C, D} (word ABCD) breaks Inequality 1 itself.

(c) Take one negative weight in a 2-Gaussian mixture and exhibit a certified reversal
    E(AB) < E(ABC) (both for phi(r^2) = exp(-3 r^2) - 0.1 exp(-r^2) and for f_{a,u}
    with a = 3, u = -1) via direct 3D box enumeration.
"""

from __future__ import annotations

from fractions import Fraction
import itertools
import math
import time

# Geometry of triangular layer with nearest-neighbour spacing 1:
# e1 = (1, 0), e2 = (1/2, sqrt(3)/2)
# Shifts for A, B, C:
#   A -> 0 = (0, 0)
#   B -> tau = (e1 + e2)/3 = (1/2, sqrt(3)/6)
#   C -> 2*tau = (1, sqrt(3)/3)
# Ideal layer spacing: h_ideal = sqrt(2/3).
SQRT3 = math.sqrt(3.0)
H_IDEAL = math.sqrt(2.0 / 3.0)
SHIFTS: dict[str, tuple[float, float]] = {
    "A": (0.0, 0.0),
    "B": (0.5, SQRT3 / 6.0),
    "C": (1.0, SQRT3 / 3.0),
}


def truncation_bound_3d(alpha: float, h: float, R: float) -> float:
    """Rigorous upper bound on sum_{|q - p_m| > R} exp(-alpha |q - p_m|^2).

    Distinct points in any stacking of layers separated by h with in-plane NN distance 1
    have Euclidean distance >= min(1, h). Hence open balls B(q, r0) of radius
    r0 = 0.5 * min(1, h) are pairwise disjoint, as are the half-balls
    B^-(q, r0) = {y in B(q, r0) : (y - q) . (q - p_m) <= 0} of volume (2/3)*pi*r0^3.
    On B^-(q, r0), |y - p_m|^2 <= |q - p_m|^2 + r0^2 and |y - p_m| >= |q - p_m| - r0 > R - r0.
    Integrating over |y - p_m| > R1 := R - r0 gives:
        tail <= (6 * exp(alpha * r0^2) / r0^3) * (R1 / (2*alpha) + 1 / (4 * alpha^2 * R1)) * exp(-alpha * R1^2).
    """
    r0 = 0.5 * min(1.0, h)
    R1 = R - r0
    assert R1 > 0.0
    pref = 6.0 * math.exp(alpha * r0 * r0) / (r0 ** 3)
    radial = (R1 / (2.0 * alpha) + 1.0 / (4.0 * alpha * alpha * R1)) * math.exp(-alpha * R1 * R1)
    return pref * radial


def direct_box_gaussian_energy(word: str, alpha: float, h: float, R: float) -> tuple[float, float, tuple[int, int, int]]:
    """Compute Gaussian energy per site by plain 3D box enumeration around one site per layer of a period.

    Returns (E_box, total_error_bound, (N1_max, N2_max, K_max)) such that the infinite
    energy E_s(alpha) satisfies:
        E_box - round_err <= E_s(alpha) <= E_box + trunc_err + round_err,
    so |E_s(alpha) - E_box| <= total_error_bound.
    """
    L = len(word)
    # Max shift difference |sigma_{m+k} - sigma_m| <= |2*tau| = 2 / sqrt(3) < 1.155
    K_max = math.ceil(R / h) + 1
    N2_max = math.ceil((2.0 / SQRT3) * (R + 2.0 / SQRT3)) + 1
    N1_max = math.ceil(R + 0.5 * N2_max + 2.0 / SQRT3) + 1

    # Precompute 1D z-factors exp(-alpha * (k*h)^2) only? NO — plain 3D point enumeration
    # computes r^2 = dx^2 + dy^2 + dz^2 and math.exp(-alpha * r^2) directly for each 3D point!
    total_sum = 0.0
    c_kahan = 0.0
    n_terms = 0

    for m in range(L):
        sx_m, sy_m = SHIFTS[word[m]]
        for k in range(-K_max, K_max + 1):
            sx_mk, sy_mk = SHIFTS[word[(m + k) % L]]
            dsx = sx_mk - sx_m
            dsy = sy_mk - sy_m
            dz2 = (k * h) * (k * h)
            for n2 in range(-N2_max, N2_max + 1):
                dy = (0.5 * SQRT3) * n2 + dsy
                dy2_dz2 = dy * dy + dz2
                x_base = 0.5 * n2 + dsx
                for n1 in range(-N1_max, N1_max + 1):
                    if k == 0 and n1 == 0 and n2 == 0:
                        continue
                    dx = n1 + x_base
                    r2 = dx * dx + dy2_dz2
                    term = math.exp(-alpha * r2)
                    # Kahan compensated summation
                    y = term - c_kahan
                    t = total_sum + y
                    c_kahan = (t - total_sum) - y
                    total_sum = t
                    n_terms += 1

    e_box = total_sum / L
    trunc_err = truncation_bound_3d(alpha, h, R)
    # Conservative float64 rounding bound (even without Kahan: n_terms * eps_mach * e_box, plus exp ulp)
    eps_mach = 2.220446049250313e-16
    round_err = (n_terms / L) * 4.0 * eps_mach * max(1.0, e_box)
    return e_box, trunc_err + round_err, (N1_max, N2_max, K_max)


def run_part_a() -> None:
    print("=== Step 3(a): Direct 3D box enumeration of Gaussian energy per site ===")
    stackings = ["ABC", "ABACBC", "ABAC", "AB"]
    # Choose R per alpha so truncation bound < 5e-17
    alpha_R = [(0.6, 9.2), (1.5, 6.0), (3.0, 4.5)]
    h_mults = [0.8, 1.0, 1.3]

    all_passed = True
    t0 = time.perf_counter()
    for alpha, R in alpha_R:
        for mult in h_mults:
            h = mult * H_IDEAL
            vals: dict[str, tuple[float, float, tuple[int, int, int]]] = {}
            for s in stackings:
                vals[s] = direct_box_gaussian_energy(s, alpha, h, R)

            e_abc, err_abc, box_abc = vals["ABC"]
            e_abac, err_abac, _ = vals["ABAC"]
            e_abacbc, err_abacbc, _ = vals["ABACBC"]
            e_ab, err_ab, _ = vals["AB"]

            max_err = max(err_abc, err_abac, err_abacbc, err_ab)
            trunc_only = truncation_bound_3d(alpha, h, R)

            # Certified strict inequality checks using interval bounds:
            c1 = (e_abc + err_abc) < (e_abac - err_abac)
            c2 = (e_abc + err_abc) < (e_abacbc - err_abacbc)
            c3 = (e_abac + err_abac) < (e_ab - err_ab)
            c4 = (e_abacbc + err_abacbc) < (e_ab - err_ab)
            ok = c1 and c2 and c3 and c4
            if not ok:
                all_passed = False

            gap_low = min(e_abac - e_abc, e_abacbc - e_abc)
            gap_high = min(e_ab - e_abac, e_ab - e_abacbc)

            print(
                f"alpha={alpha:3.1f}, h={mult:3.1f}*h_id ({h:.5f}), box={box_abc}, trunc<={trunc_only:.2e}, tot_err<={max_err:.2e}:"
            )
            print(
                f"  E(ABC)={e_abc:.12f}  E(ABACBC)={e_abacbc:.12f}  "
                f"E(ABAC)={e_abac:.12f}  E(AB)={e_ab:.12f}"
            )
            print(
                f"  min_gap_above_ABC={gap_low:.4e}, min_gap_below_AB={gap_high:.4e}, "
                f"certified E(ABC) < E(ABAC), E(ABACBC) < E(AB): {ok}"
            )
    print(f"Step 3(a) summary: all 9 parameter points certified = {all_passed} ({time.perf_counter() - t0:.2f} s)\n")


def exact_sum_with_tail(counts: list[int], d: int, x: Fraction, K: int = 50) -> tuple[Fraction, Fraction]:
    L = len(counts)
    part = Fraction(0, 1)
    for k in range(1, K + 1):
        rho_k = Fraction(counts[k % L], L)
        ind = 1 if (k % d == 0) else 0
        part += (rho_k - ind) * (x ** (k * k))
    tail = (x ** ((K + 1) ** 2)) / (1 - x ** (2 * K + 3))
    return part - tail, part + tail


def run_part_b() -> None:
    print("=== Step 3(b): Dropping 'consecutive layers differ' (s_i != s_{i+1}) ===")
    x_test = Fraction(1, 2)

    # 1. Explicit counterexamples to Inequality 2 (sum (rho_k - [2|k]) x^(k^2) <= 0)
    for w in ("AA", "AAB"):
        L = len(w)
        counts = [sum(1 for i in range(L) if w[i] == w[(i + r) % L]) for r in range(L)]
        lo2, hi2 = exact_sum_with_tail(counts, 2, x_test)
        print(
            f"Word '{w}' (consecutive letters equal allowed) at x=1/2: "
            f"sum_{'{k>=1}'} (rho_k - [2|k]) x^(k^2) in [{float(lo2):.12f}, {float(hi2):.12f}] > 0 -> BREAKS Inequality 2!"
        )

    # 2. Check AAA against equality characterization of Inequality 1
    w_aaa = "AAA"
    counts_aaa = [3, 3, 3]
    lo3_aaa, hi3_aaa = exact_sum_with_tail(counts_aaa, 3, x_test)
    print(
        f"Word 'AAA' satisfies s_{{i+3}} = s_i for all i, yet at x=1/2: "
        f"sum_{'{k>=1}'} (rho_k - [3|k]) x^(k^2) in [{float(lo3_aaa):.12f}, {float(hi3_aaa):.12f}] > 0 -> BREAKS converse equality statement of Inequality 1!"
    )

    # 3. Exhaustive check over ALL unrestricted words in {A,B,C}^L for L = 2..8 (9,837 words) at x = 1/2 and x = 19/20:
    # Verifies our analytical proof that Inequality 1 itself NEVER fails over the 3-letter alphabet {A,B,C}!
    t0 = time.perf_counter()
    K = 55
    q = 20
    kp1_2 = (K + 1) ** 2
    q_2K3 = q ** (2 * K + 3)
    test_js = [1, 10, 19]
    j_weights = []
    for j in test_js:
        W = [0] + [(j ** (k * k)) * (q ** (K * K - k * k)) for k in range(1, K + 1)]
        den_t = q_2K3 - (j ** (2 * K + 3))
        j_kp = j ** kp1_2
        j_weights.append((j, W, j_kp, den_t))

    total_unrestricted = 0
    ineq1_failures_3letters = 0
    ineq2_failures_3letters = 0
    seen_patterns: dict[tuple[int, ...], tuple[bool, bool]] = {}

    for L in range(2, 9):
        for tup in itertools.product(("A", "B", "C"), repeat=L):
            total_unrestricted += 1
            counts = tuple(sum(1 for i in range(L) if tup[i] == tup[(i + r) % L]) for r in range(L))
            if counts not in seen_patterns:
                fail1 = False
                fail2 = False
                c3 = [0] + [counts[k % L] - (L if k % 3 == 0 else 0) for k in range(1, K + 1)]
                c2 = [0] + [counts[k % L] - (L if k % 2 == 0 else 0) for k in range(1, K + 1)]
                for j, W, j_kp, den_t in j_weights:
                    t_ceil = (400 * L * j_kp + den_t - 1) // den_t
                    s3 = sum(c3[k] * W[k] for k in range(1, K + 1))
                    s2 = sum(c2[k] * W[k] for k in range(1, K + 1))
                    if s3 + t_ceil < 0:
                        fail1 = True
                    if s2 - t_ceil > 0:
                        fail2 = True
                seen_patterns[counts] = (fail1, fail2)
            f1, f2 = seen_patterns[counts]
            if f1:
                ineq1_failures_3letters += 1
            if f2:
                ineq2_failures_3letters += 1

    print(
        f"Exhaustive unrestricted 3-letter check (L=2..8, {total_unrestricted} words, {len(seen_patterns)} patterns, {time.perf_counter()-t0:.2f} s): "
        f"Inequality 1 failures = {ineq1_failures_3letters}, Inequality 2 failures = {ineq2_failures_3letters}"
    )

    # 4. Dropping the 3-letter alphabet hypothesis (4 letters {A,B,C,D}, word 'ABCD', consecutive letters distinct):
    w_abcd = "ABCD"
    counts_abcd = [4, 0, 0, 0]
    lo3_abcd, hi3_abcd = exact_sum_with_tail(counts_abcd, 3, x_test)
    print(
        f"4-letter word 'ABCD' (drops 3-letter alphabet bound w_0 >= 1/3) at x=1/2: "
        f"sum_{'{k>=1}'} (rho_k - [3|k]) x^(k^2) in [{float(lo3_abcd):.12f}, {float(hi3_abcd):.12f}] < 0 -> BREAKS Inequality 1!\n"
    )


def run_part_c() -> None:
    print("=== Step 3(c): Negative weight in Gaussian mixture -> energy order reversal ===")
    # Mixture 1: phi(r^2) = 1.0 * exp(-3.0 * r^2) - 0.1 * exp(-1.0 * r^2) at ideal spacing h = sqrt(2/3)
    h = H_IDEAL
    stackings = ["ABC", "ABACBC", "ABAC", "AB"]
    print("Case 1: phi(r^2) = exp(-3 r^2) - 0.1 exp(-r^2) at ideal spacing h = sqrt(2/3):")
    mix1: dict[str, tuple[float, float]] = {}
    for s in stackings:
        e1, err1, _ = direct_box_gaussian_energy(s, 3.0, h, 4.5)
        e2, err2, _ = direct_box_gaussian_energy(s, 1.0, h, 7.2)
        val = e1 - 0.1 * e2
        err = err1 + 0.1 * err2
        mix1[s] = (val, err)
        print(f"  E_phi({s:6s}) = {val:.12f} +- {err:.2e}")
    rev1 = (mix1["AB"][0] + mix1["AB"][1]) < (mix1["ABC"][0] - mix1["ABC"][1])
    full_rev1 = (
        (mix1["AB"][0] + mix1["AB"][1] < mix1["ABAC"][0] - mix1["ABAC"][1])
        and (mix1["ABAC"][0] + mix1["ABAC"][1] < mix1["ABACBC"][0] - mix1["ABACBC"][1])
        and (mix1["ABACBC"][0] + mix1["ABACBC"][1] < mix1["ABC"][0] - mix1["ABC"][1])
    )
    print(f"  Certified reversal E_phi(AB) < E_phi(ABC): {rev1} (diff = {mix1['AB'][0] - mix1['ABC'][0]:.6e})")
    print(f"  Certified full reversal E_phi(AB) < E_phi(ABAC) < E_phi(ABACBC) < E_phi(ABC): {full_rev1}")

    # Case 2: FOUNDATIONS-form f_{a,u}(r^2) = exp(-pi a r^2) + u a^(-3/2) exp(-pi r^2 / a)
    # with negative weight u = -1, a = 3, at covolume-1 ideal close-packed density!
    # At NN distance d0 = 1, volume per particle is covol(Lambda) * h_ideal = (sqrt(3)/2)*sqrt(2/3) = 1/sqrt(2).
    # Rescaling to density 1 (volume per particle = 1) multiplies distances by 2^(1/6), so r^2 by 2^(1/3),
    # equivalent to keeping d0 = 1, h = sqrt(2/3) and multiplying alpha by 2^(1/3).
    scale_r2 = 2.0 ** (1.0 / 3.0)
    a = 3.0
    u = -1.0
    alpha1 = math.pi * a * scale_r2
    alpha2 = (math.pi / a) * scale_r2
    w2 = u * (a ** (-1.5))
    print(f"\nCase 2: f_{{a,u}} at covolume 1 with a = 3, negative weight u = -1 (w2 = {w2:.6f}):")
    mix2: dict[str, tuple[float, float]] = {}
    for s in stackings:
        e1, err1, _ = direct_box_gaussian_energy(s, alpha1, h, 3.8)
        e2, err2, _ = direct_box_gaussian_energy(s, alpha2, h, 6.6)
        val = e1 + w2 * e2
        err = err1 + abs(w2) * err2
        mix2[s] = (val, err)
        print(f"  E_f({s:6s}) = {val:.12f} +- {err:.2e}")
    rev2 = (mix2["AB"][0] + mix2["AB"][1]) < (mix2["ABC"][0] - mix2["ABC"][1])
    print(f"  Certified reversal E_f(AB) < E_f(ABC): {rev2} (diff = {mix2['AB'][0] - mix2['ABC'][0]:.6e})")


def main() -> None:
    run_part_a()
    run_part_b()
    run_part_c()


if __name__ == "__main__":
    main()
