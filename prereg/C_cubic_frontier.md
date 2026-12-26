# PREREG — track C: the zero frontier of the unsigned cubic lattice sums, and the convergence of lattice Möbius inversion

Frozen on 26 December 2026 before any run of this track. Producer: Claude (Anthropic), with AI assistance declared.
No tier is set by the producer.

## Question
For Z_L(s) = sum a_L(n) n^(-s), with L = simple cubic (a(n) = r_3(n)) and L = fcc (a(n) = r_3(2n), n = half the squared
length in the lattice D_3), let sigma*_L be the supremum of the real parts of the zeros. By Bohr's equivalence theorem and
the theorem of Hewitt and Williamson (as read in track M, secondary source), the Dirichlet inverse of Z_L converges
absolutely for Re s > sigma*_L and not below. The Dirichlet inverse of Z_L is the series used by the lattice inversion
method of materials physics (Chen, 1990) to recover a pair potential from a cohesive energy: for a tail r^(-m), s = m/2.
So sigma*_L would be a convergence threshold of that method. Whether this is already known is being searched
(literature pass running when this text was frozen; result to be recorded in LOG.md before any claim of novelty).

## What is known before the run (coarse estimate, computed before freezing)
- Dominance abscissa (first shell equals the sum of all others): 2.2895 for sc (the same as rock salt, since the moduli of
  the coefficients are the same), 2.0426 for fcc. So sigma*_sc <= 2.2895, sigma*_fcc <= 2.0426, and the real line gives
  no zero (positive coefficients).
- Rock salt (track B): 1.9369 < sigma* <= 1.966875; dominance minus sigma* is about 0.33 to 0.35.

## Frozen predictions
- C1 (float, tier X): with the optimiser of track B (unchanged), 27 starts at N = 1e4 then warm refinement at N = 1e5:
  sigma_opt(sc) in [1.85, 2.10]; sigma_opt(fcc) in [1.62, 1.88].
- C1b (direction, the physically interesting one): sigma_opt(sc) < 2.00, i.e. a zero is NOT found for a tail r^(-4) on
  the simple cubic lattice. My confidence is low (about 55 %).
- C2 (certified, Arb): a Rouché disc with left edge >= sigma_opt - 0.03 for each lattice, with the checker of track B
  generalised to the lattice (version 2 controls included).
- C3 is not a prediction: no upper bound is attempted in this round.

## Controls (all run, including in the dry run)
- K1: coefficient tables against brute-force lattice counts for n <= 2000 (sc and fcc); fcc first coefficients 12, 6, 24.
- K2 (positive control): the generalised code with lattice = rock salt reproduces sigma_opt = 1.93986 +- 0.001 at N = 1e4.
- K3 (negative control): for each lattice, no zero is found at the dominance abscissa + 0.02.
- K4: the generalised Rouché checker reproduces the rock-salt disc at N = 1e5 (radius 0.015) with the same margin, and
  its planted run with 8 samples fails.
- Failures are logged under the original text; nothing is re-fitted. Budget: 3 hours, cores 4 and 5.

## What will not be claimed
No value of sigma*_L; no statement on bcc (its first squared length is 3, the series is not an ordinary Dirichlet
series in an integer variable); no statement on real materials or on potentials with exponential tails; no link with the
Riemann hypothesis.
