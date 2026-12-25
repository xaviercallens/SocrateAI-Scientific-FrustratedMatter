# Track M — Möbius inversion and zeros: result (25 Dec 2026)

All tiers below are **proposed**; none is set. Producer: Claude (Anthropic). Not verified by anyone else: see VERIFY.md.

## Predictions (frozen on 23 Dec 2026, rock salt)

| Id | Frozen statement | Measured | Outcome | Tier proposed |
|---|---|---|---|---|
| M1 | p(1e7) in [1.70 ; 2.24] | p(1e7) = 1.948399 | **held** | X |
| M2 | \|Z(2.5) · sum_{n<=1e6} b_n n^(-2.5) − 1\| < 1e-3 | 3.8e-6 (5.1e-7 at 1e7) | **held** | X |
| M3 | partial products at s = 1.6 for N = 1e5, 1e6, 1e7 differ by more than 0.1 | 1.611, 0.215, 1.883 | **held** | X |
| M4 | order of the slopes: zinc blende <= rock salt <= CsCl | not computed | **not executable as preregistered** | — |

Local slope over one decade, p(N) = log10(A(N)/A(N/10)), A(N) = sum_{n<=N} |b_n|:

| N | 1e3 | 1e4 | 1e5 | 1e6 | 1e7 |
|---|---|---|---|---|---|
| p(N) | 1.938927 | 1.963294 | 1.950481 | 1.948377 | 1.948399 |

A(1e7) = 3.050950965e12; the largest |b_n| is 1.06e10 at n = 9,175,040. Full grid (8 points per decade): `out/run_nacl_1e7.txt`.

## Why M4 could not be run
The brief defines b by b_1 = 1/c_1. For CsCl and zinc blende article 1 states a(1) = 0 (first shell at n = 3), so that inverse
does not exist. The reciprocal of the sum is a general Dirichlet series over the numbers m/3^k; its coefficients cannot be
tabulated to 1e7 by the method used here. Nothing was substituted. A new definition needs a dated amendment and the owner's
decision.

## Reading without prediction
The largest real part of a zero of Z_NaCl known for 0 < t <= 200 is 1.7521 (the certified zero of article 1; the other rows of
its Table 2 come from floating-point scans and are all below it). The slope stays near 1.95 over four decades, clearly above
1.752 and below the certified half-plane 2.24.

What this suggests, and what it does not show. By the theorem of Hewitt and Williamson (read in a secondary source, see
`docs/LITERATURE_2026-12-23.md`), the abscissa of absolute convergence of 1/Z is the least sigma such that |Z| is bounded below
on Re s >= sigma. If p(N) converges to about 1.95 — **which a finite computation cannot establish** — then |Z_NaCl| is bounded
below on Re s >= sigma for every sigma above about 1.95 and is not bounded below to the left of it: the certified half-plane 2.24
of article 1 would not be sharp, and Z would take values arbitrarily close to zero near Re s = 1.95, although no zero is known
there for t <= 200. This is a conjecture read off a float computation (tier X at best), not a result.

## Physical reading (tier C at best, with its window)
For a pair interaction with a tail r^(-m), the Möbius inversion of the charge-signed rock-salt sum converges absolutely if
m >= 4.48 and cannot if m <= 3.50; both statements follow from article 1 and the theorem above. In between it was undecided; the
computation suggests the threshold is near m = 3.90, without proving it. For an exponential tail (Born–Mayer) the inversion
always converges, so the statement says nothing about the short-range potentials used in practice: this limits its reach.
The literature read does not contain this link (kill criterion not met on what was read; one paper that states a convergence
condition could not be read).

## What is not shown
A local slope is not a limit. Double precision with compensated summation was checked against exact rationals for n <= 2000
only; rounding beyond that is not bounded (M2 is a consistency check at 1e6 and 1e7). The reference values of Z come from
numerical quadrature without a rigorous error bound.

## Reproduce
```sh
cd experiments/M_moebius_zeros/rust && cargo build --release          # no dependency
./target/release/moebius_nacl 10000000 ../out/nacl1e7                  # about 2 min, 400 MB
python3 -I ../check_exact.py ../out/nacl1e7_b2000.txt                  # exit 0
./target/release/moebius_nacl 100000 ../out/flip2 flip2 && python3 -I ../check_exact.py ../out/flip2_b2000.txt   # exit 1 (negative control)
python3 -I ../zref.py 2.5 1.6                                          # needs mpmath
```

## Addendum, 25 December 2026 — after the cross-family verification (`../VERIFY_agy_M_E_2026-12-25/`)
The text above is unchanged. Corrections:
- The sentence on Hewitt and Williamson should read: for sigma >= sigma_a(Z), the series of 1/Z converges absolutely on
  Re s > sigma as soon as |Z| is bounded below by a positive constant on Re s >= sigma; the abscissa is the infimum of such
  sigma. For NaCl sigma_a(Z) = 3/2, so nothing changes in what follows.
- In `out/run_nacl_1e7.txt` the slope column is over one decade only from n = 100 on (the grid has 6 points, not 8, in the
  first decade). The slopes quoted above are at powers of ten and are not affected.
- The verifier recomputed A(N) up to 1e7 in exact rationals: the printed values agree to 4.3e-13 (relative). The remark
  above about unbounded rounding of the float sum is settled for this range by that recomputation.
No tier is set.
