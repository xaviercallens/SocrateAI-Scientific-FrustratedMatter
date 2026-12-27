#!/usr/bin/env python3
"""Independent exact-arithmetic verification of Track K Proposition inequalities.

Checks all periodic words s: Z/L -> {A, B, C} with consecutive letters different
(cyclically, s_i != s_{(i+1) mod L}) for L = 2..8 (all 510 words), and also
canonical words starting with 'AB' for L = 2..12 (1365 words) to compare with
the producer's L <= 12 bound.

Uses 100% exact Python arbitrary-precision integer arithmetic over the common
denominator L * 20^(K^2) (no floating-point inside any check).
Truncates at K = 70 with rigorous exact rational tail bound:
    |sum_{k >= K+1} (rho_k(s) - [d|k]) x^(k^2)| <= x^((K+1)^2) / (1 - x^(2K+3))
since |rho_k(s) - [d|k]| <= 1 and for k = K + 1 + m (m >= 0),
    k^2 = (K+1)^2 + 2(K+1)m + m^2 >= (K+1)^2 + (2K+3)m.
"""

from __future__ import annotations

from decimal import Decimal, getcontext
import itertools
import math
import sys
import time

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(100000)

getcontext().prec = 50

LETTERS = ("A", "B", "C")
K_CUT = 70


def enumerate_all_valid_words(min_len: int, max_len: int) -> list[str]:
    words: list[str] = []
    for length in range(min_len, max_len + 1):
        for tup in itertools.product(LETTERS, repeat=length):
            ok = True
            for i in range(length):
                if tup[i] == tup[(i + 1) % length]:
                    ok = False
                    break
            if ok:
                words.append("".join(tup))
    return words


def enumerate_ab_valid_words(min_len: int, max_len: int) -> list[str]:
    words: list[str] = []
    for length in range(min_len, max_len + 1):
        if length == 2:
            words.append("AB")
            continue
        stack: list[str] = ["AB"]
        while stack:
            cur = stack.pop()
            if len(cur) == length:
                if cur[-1] != "A":
                    words.append(cur)
                continue
            last = cur[-1]
            for ch in ("C", "B", "A"):
                if ch != last:
                    if len(cur) + 1 == length and ch == "A":
                        continue
                    stack.append(cur + ch)
    return words


def match_counts_by_residue(word: str) -> list[int]:
    """Return n_r = #{i in Z/L : s_i == s_{(i+r) mod L}} for r = 0..L-1."""
    L = len(word)
    counts = [0] * L
    for r in range(L):
        c = 0
        for i in range(L):
            if word[i] == word[(i + r) % L]:
                c += 1
        counts[r] = c
    return counts


def is_cubic_word(word: str) -> bool:
    """Definition in Proposition: s_{(i+3) mod L} == s_i for every i in Z/L."""
    L = len(word)
    return all(word[(i + 3) % L] == word[i] for i in range(L))


def is_hex_word(word: str) -> bool:
    """Definition in Proposition: s_{(i+2) mod L} == s_i for every i in Z/L."""
    L = len(word)
    return all(word[(i + 2) % L] == word[i] for i in range(L))


def exact_decimal_str(num: int, den: int, digits: int = 15) -> str:
    val = Decimal(num) / Decimal(den)
    return f"{val:.{digits}f}"


def exact_sci_str(num: int, den: int) -> str:
    val = Decimal(num) / Decimal(den)
    return f"{val:.6E}"


def run_suite(words: list[str], label: str) -> None:
    t0 = time.perf_counter()
    print(f"=== Suite: {label} (total words = {len(words)}, cutoff K = {K_CUT}) ===")
    by_len: dict[int, int] = {}
    for w in words:
        by_len[len(w)] = by_len.get(len(w), 0) + 1
    lengths = sorted(by_len.keys())
    print("Counts by period L:", {L: by_len[L] for L in lengths})

    q = 20
    q_K2 = q ** (K_CUT * K_CUT)
    q_K2_minus_4 = q ** (K_CUT * K_CUT - 4)

    # For x = j/20:
    # W[k] = j^(k^2) * 20^(K^2 - k^2), so x^(k^2) = W[k] / 20^(K^2).
    # Tail bound B_K(j/20) = (j/20)^((K+1)^2) / (1 - (j/20)^(2K+3)).
    # Scaled by L * 20^(K^2):
    # L * 20^(K^2) * B_K(j/20) = (400 * L * j^((K+1)^2)) / (20^(2K+3) - j^(2K+3)).
    x_data = []
    q_2K3 = q ** (2 * K_CUT + 3)
    kp1_2 = (K_CUT + 1) ** 2
    for j in range(1, 20):
        W = [0] * (K_CUT + 1)
        for k in range(1, K_CUT + 1):
            k2 = k * k
            W[k] = (j ** k2) * (q ** (K_CUT * K_CUT - k2))
        den_tail = q_2K3 - (j ** (2 * K_CUT + 3))
        j_kp1_2 = j ** kp1_2
        tail_ceil_by_L = {
            L: (400 * L * j_kp1_2 + den_tail - 1) // den_tail for L in lengths
        }
        x_data.append((j, j ** 4, W, tail_ceil_by_L))

    worst_tail_L12 = x_data[-1][3][lengths[-1]]
    print(
        f"Worst-case tail bound at x=19/20, K={K_CUT}: "
        f"{exact_sci_str(worst_tail_L12, lengths[-1] * q_K2)}"
    )

    violations_3 = []
    violations_2 = []
    cubic_words_found = []
    hex_words_found = []

    # Track minimum positive values of (sum1 / x^4) and (-sum2 / x^4).
    # Note: (S_scaled / (L * 20^(K^2))) / (j^4 / 20^4) = S_scaled / ((L * j^4) * 20^(K^2 - 4)).
    # Since 20^(K^2 - 4) is identical across all (word, j), we compare exact rationals
    # num / small_den where small_den = L * j^4!
    min1_lo: tuple[int, int] | None = None
    min1_hi: tuple[int, int] | None = None
    min1_ties: list[tuple[str, int]] = []

    min2_lo: tuple[int, int] | None = None
    min2_hi: tuple[int, int] | None = None
    min2_ties: list[tuple[str, int]] = []

    # Also track top-5 distinct words with smallest sum1/x^4 and (-sum2)/x^4
    best1_by_word: list[tuple[int, int, str, int]] = []
    best2_by_word: list[tuple[int, int, str, int]] = []

    # Group words with identical match-count vector `counts` to avoid redundant big-int dot products,
    # while checking every single word individually for cubic/hex characterization!
    pattern_cache: dict[tuple[int, ...], tuple[list[tuple[int, int, int, int, int]], list[tuple[int, int, int, int, int]]]] = {}

    for w in words:
        L = len(w)
        counts = match_counts_by_residue(w)
        key = tuple(counts)
        cubic = is_cubic_word(w)
        hexa = is_hex_word(w)

        lcm3 = math.lcm(L, 3)
        identically_zero_3 = all(
            counts[k % L] == (L if (k % 3 == 0) else 0) for k in range(1, lcm3 + 1)
        )
        lcm2 = math.lcm(L, 2)
        identically_zero_2 = all(
            counts[k % L] == (L if (k % 2 == 0) else 0) for k in range(1, lcm2 + 1)
        )

        if cubic != identically_zero_3:
            violations_3.append((w, 0, "algebraic_cubic_mismatch"))
        if hexa != identically_zero_2:
            violations_2.append((w, 0, "algebraic_hex_mismatch"))

        if cubic:
            cubic_words_found.append(w)
        if hexa:
            hex_words_found.append(w)

        if key not in pattern_cache:
            c3 = [0] + [counts[k % L] - (L if k % 3 == 0 else 0) for k in range(1, K_CUT + 1)]
            c2 = [0] + [counts[k % L] - (L if k % 2 == 0 else 0) for k in range(1, K_CUT + 1)]
            res3 = []
            res2 = []
            for j, j4, W, tail_ceil_by_L in x_data:
                t_ceil = tail_ceil_by_L[L]
                s3_int = sum(c3[k] * W[k] for k in range(1, K_CUT + 1))
                s2_int = sum(c2[k] * W[k] for k in range(1, K_CUT + 1))
                res3.append((j, L * j4, s3_int, s3_int - t_ceil, s3_int + t_ceil))
                res2.append((j, L * j4, s2_int, -s2_int - t_ceil, -s2_int + t_ceil))
            pattern_cache[key] = (res3, res2)

        res3, res2 = pattern_cache[key]

        w_min1: tuple[int, int, int] | None = None
        for j, sden, s3_int, lo3, hi3 in res3:
            if identically_zero_3:
                if s3_int != 0:
                    violations_3.append((w, j, "nonzero_on_cubic"))
            else:
                if lo3 <= 0:
                    violations_3.append((w, j, "not_certified_pos"))
                if w_min1 is None or hi3 * w_min1[1] < w_min1[0] * sden:
                    w_min1 = (lo3, sden, j)
                if min1_lo is None or hi3 * min1_lo[1] < min1_lo[0] * sden:
                    min1_lo = (lo3, sden)
                    min1_hi = (hi3, sden)
                    min1_ties = [(w, j)]
                elif not (lo3 * min1_hi[1] > min1_hi[0] * sden):
                    if lo3 * min1_lo[1] < min1_lo[0] * sden:
                        min1_lo = (lo3, sden)
                    if hi3 * min1_hi[1] < min1_hi[0] * sden:
                        min1_hi = (hi3, sden)
                    min1_ties.append((w, j))
        if w_min1 is not None:
            best1_by_word.append((w_min1[0], w_min1[1], w, w_min1[2]))

        w_min2: tuple[int, int, int] | None = None
        for j, sden, s2_int, lo2, hi2 in res2:
            if identically_zero_2:
                if s2_int != 0:
                    violations_2.append((w, j, "nonzero_on_hex"))
            else:
                if lo2 <= 0:
                    violations_2.append((w, j, "not_certified_neg"))
                if w_min2 is None or hi2 * w_min2[1] < w_min2[0] * sden:
                    w_min2 = (lo2, sden, j)
                if min2_lo is None or hi2 * min2_lo[1] < min2_lo[0] * sden:
                    min2_lo = (lo2, sden)
                    min2_hi = (hi2, sden)
                    min2_ties = [(w, j)]
                elif not (lo2 * min2_hi[1] > min2_hi[0] * sden):
                    if lo2 * min2_lo[1] < min2_lo[0] * sden:
                        min2_lo = (lo2, sden)
                    if hi2 * min2_hi[1] < min2_hi[0] * sden:
                        min2_hi = (hi2, sden)
                    min2_ties.append((w, j))
        if w_min2 is not None:
            best2_by_word.append((w_min2[0], w_min2[1], w, w_min2[2]))

    dt = time.perf_counter() - t0
    print(f"Elapsed: {dt:.3f} s (distinct autocorrelation patterns = {len(pattern_cache)})")
    print(f"Total (word, x) pairs checked: {len(words) * 19}")
    print(f"Violations in inequality 1 (cubic lower bound): {len(violations_3)} -> {violations_3[:5]}")
    print(f"Violations in inequality 2 (hex upper bound):   {len(violations_2)} -> {violations_2[:5]}")
    print(f"Cubic equality words ({len(cubic_words_found)}): {cubic_words_found}")
    print(f"Hex equality words ({len(hex_words_found)}): {hex_words_found}")

    assert min1_lo is not None and min1_hi is not None
    assert min2_lo is not None and min2_hi is not None
    lo1_str = exact_decimal_str(min1_lo[0], min1_lo[1] * q_K2_minus_4, 12)
    hi1_str = exact_decimal_str(min1_hi[0], min1_hi[1] * q_K2_minus_4, 12)
    print(
        f"Least (sum1 / x^4): certified in [{lo1_str}, {hi1_str}] "
        f"across {len(min1_ties)} symmetry-equivalent (word, j) pairs: {min1_ties[:12]}"
    )

    lo2_str = exact_decimal_str(min2_lo[0], min2_lo[1] * q_K2_minus_4, 12)
    hi2_str = exact_decimal_str(min2_hi[0], min2_hi[1] * q_K2_minus_4, 12)
    print(
        f"Least (-sum2 / x^4): certified in [{lo2_str}, {hi2_str}] "
        f"across {len(min2_ties)} symmetry-equivalent (word, j) pairs: {min2_ties[:12]}"
    )

    # Sort best_by_word using exact integer scaling by 10^30 (fast, zero float/Decimal overhead)
    SCALE = 10 ** 30
    best1_sorted = sorted(
        best1_by_word, key=lambda item: (item[0] * SCALE) // (item[1] * q_K2_minus_4)
    )
    best2_sorted = sorted(
        best2_by_word, key=lambda item: (item[0] * SCALE) // (item[1] * q_K2_minus_4)
    )
    print("Smallest 5 (word, x) for sum1 / x^4:")
    seen1 = set()
    for num, sden, w, j in best1_sorted:
        val_s = exact_decimal_str(num, sden * q_K2_minus_4, 10)
        if (len(w), val_s) not in seen1:
            seen1.add((len(w), val_s))
            print(f"  L={len(w):2d} word={w:12s} x={j:2d}/20  sum1/x^4 = {val_s}")
        if len(seen1) >= 5:
            break

    print("Smallest 5 (word, x) for (-sum2) / x^4:")
    seen2 = set()
    for num, sden, w, j in best2_sorted:
        val_s = exact_decimal_str(num, sden * q_K2_minus_4, 10)
        if (len(w), val_s) not in seen2:
            seen2.add((len(w), val_s))
            print(f"  L={len(w):2d} word={w:12s} x={j:2d}/20 -sum2/x^4 = {val_s}")
        if len(seen2) >= 5:
            break
    print()


def main() -> None:
    all_2_8 = enumerate_all_valid_words(2, 8)
    run_suite(all_2_8, "ALL words over {A,B,C}, periods L = 2..8")

    ab_2_12 = enumerate_ab_valid_words(2, 12)
    run_suite(ab_2_12, "Canonical 'AB...' words, periods L = 2..12 (comparison with producer)")


if __name__ == "__main__":
    main()
