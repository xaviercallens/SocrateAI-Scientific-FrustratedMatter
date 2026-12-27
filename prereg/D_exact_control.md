# PREREG — track D: an exact control of the method on the second Davenport–Heilbronn function

Frozen on 26 December 2026 before any run of the optimiser or of the Rouché checker on this function.
Producer: Claude (Anthropic), AI assistance declared. No tier is set by the producer.

## Object (defined here; the comparison with the published definition is a separate check)
chi = the Dirichlet character mod 5 with chi(2) = i. tau = -(2 + sqrt(10 - 2 sqrt 5))/(sqrt 5 - 1) = -3.52014702134...
f(s) = (1/2)[(1 - i tau) L(s, chi) + (1 + i tau) L(s, chi-bar)] = sum a(n) n^(-s), a(n) = 1, tau, -tau, -1, 0 for
n = 1, 2, 3, 4, 0 mod 5. Absolutely convergent for Re s > 1. This is my reading of the function called tau_- in
Bombieri–Ghosh (2011); a sub-agent is reading their text; any difference will be recorded in LOG.md and, if the object
differs, this round is a control on the object defined here only.

## Exact value (computed before freezing, by my own derivation)
For a completely multiplicative unimodular psi, f_psi(sigma) = 0 iff L_psi(chi)/L_psi(chi-bar) = -(1 + i tau)/(1 - i tau);
the Euler factors of the primes = 1, 4 mod 5 cancel, those of the primes = 2, 3 mod 5 contribute an argument of at most
2 arctan(p^(-sigma)) each. Hence the supremum of the real parts of the zeros is the root of
sum_{p = 2,3 mod 5} arctan(p^(-sigma)) = pi/2 - arctan|tau|. `exact_root.py` (primes to 3e5, remainder bounded) gives a
root between 2.3822861059505 and 2.3822861866557. Published value (as reported by the sub-agent from the paper,
not read by me): 2.3822861089. Reference used below: sigma_exact = 2.38228611.

## Coarse estimate of the truncation effect (before freezing)
Tail of the series beyond N at sigma = 2.38: about 1.81 N^(-1.38)/1.38, i.e. 4e-6 at N = 1e4 and 2e-7 at N = 1e5.
The truncated sum is not a product, so its optimum can sit on either side of the exact value, by an amount of the
order of the tail divided by the slope of |F| in sigma (order 1).

## Frozen predictions
- D1: the optimiser of track B, unchanged (27 starts, N = 1e4), gives |sigma_opt - sigma_exact| < 1e-3; all 27 starts
  within 2e-3 of each other. After warm refinement at N = 1e5: |sigma_opt - sigma_exact| < 2e-4.
- D2: the Rouché checker (pure Arb) certifies exactly one zero of the Bohr-equivalent series in a disc centred at the
  N = 1e5 optimum with radius 0.002: left edge >= sigma_exact - 0.0025.
- D3 (negative control with an exact meaning): a disc of radius 0.002 centred at sigma_exact + 0.01 with the same
  phases has winding number 0; and no start finds a zero at sigma_exact + 0.01 (least |F| > 1e-6).
- If D1 fails by more than 1e-2 (the optimiser stops well below the exact value), this is a finding about the method:
  the lower bounds of tracks B and C remain valid (they are certified zeros), but their float optima would lose their
  meaning as estimates of the frontier. It will be written as such.

## Controls
K1: coefficients a(n) against the definition through chi for n <= 2000 (Rust table against a Python computation with
complex characters). K2: rock salt reproduced by the same binary (1.9399 at N = 1e4; already run this morning for track C:
re-run). K3: the tail bound used by the checker lies above the partial sum plus a lower bound of the rest and within
10 % of it (version-2 control). K4: planted run with 8 samples must fail.
