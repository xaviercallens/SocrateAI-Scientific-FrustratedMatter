# Track B — the right-most zeros of the rock-salt sum on the Bohr torus (frozen 26 Dec 2026, before any run)

Written with AI assistance (Claude, Anthropic) at the owner's request. Tiers are proposed only; none is set by an AI.

## Object and question
Z(s) = sum_{n>=1} c_n n^(-s), c_n = (-1)^n r_3(n), absolutely convergent for Re s > 3/2 (FOUNDATIONS, Setting).
sigma* = supremum of the real parts of the zeros of Z. Known before this track:
- certified zero-free half-plane Re s >= 2.24, by box certificates on the Bohr torus (article 1, Theorem 1; dominance alone gives 2.29);
- certified zero at 1.75209738616538 + 9.41645709877172 i (article 1), the right-most zero known for 0 < t <= 200;
- track M (float, verified by a second family): the local slope of sum_{n<=N} |b_n|, b the Dirichlet inverse of c, is
  1.9484 at N = 1e7, stable to 3 digits over four decades. By Hewitt–Williamson and Bohr this suggests sigma* near 1.95.
So 1.752 <= sigma* <= 2.24 is what is proved; "sigma* is about 1.95" is a conjecture read off a float computation.

## Method and why it applies
Bohr equivalence (Apostol, Modular Functions and Dirichlet Series, ch. 8): for a completely multiplicative chi with
|chi(p)| = 1, Z_chi(s) = sum c_n chi(n) n^(-s) takes the same set of values as Z in every open half-plane Re s > sigma_1 >= 3/2.
Hypotheses: ordinary Dirichlet series, absolute convergence (checked: Re s > 3/2). No Euler product is needed.
Hence (i) a zero of some Z_chi with real part beta proves that Z has zeros with real part > beta - eps for every eps > 0;
(ii) |Z_chi| > 0 for every chi on Re s >= sigma_0 proves the half-plane. Method (ii) is that of article 1; (i) is new here.
Prior art: the method is classical (Bohr; Avellar–Hale 1980; Bombieri–Mueller 2008; Bombieri–Ghosh 2011; Righetti 2016).
A literature check for this particular sum is running; its result is appended to LOG.md before RESULT.md is written.
If sigma* is already known for this sum, the track becomes a cross-check and says so.

## Rough estimates made before freezing (no computation)
Dominance threshold 2.29; certified 2.24; Möbius slope 1.948; right-most zero 1.752. Truncation at N moves a torus
optimum by about tail/|dF/dsigma| ~ (2 pi N^(1.5-sigma)/(sigma-1.5)) / 30, i.e. about 1e-3 at N = 1e6, sigma = 1.95.
Rouché radius for a certified zero: about 2 T_N / |Z'| with T_N the absolute tail; for N = 1e7, T_N ~ 0.025, |Z'| ~ 5: r ~ 0.01.

## Frozen predictions
- **B1 (float, tier X).** Truncate at N = 1e6, phases of all primes <= N free. sigma_opt(N) = the largest sigma at which
  the optimiser (coordinate descent on the phases, at least 200 starts on the phases of 2, 3, 5) reaches |F| < 1e-9.
  Prediction: sigma_opt(1e6) in [1.92 ; 1.98]. The conjecture "sigma* = Möbius slope" is counted as supported only if
  |sigma_opt(1e6) - 1.948| <= 0.01, and as contradicted if sigma_opt(1e6) > 1.96 (a zero right of the slope would contradict
  the reading of track M) or if B3 certifies a half-plane below 1.93. A local optimiser gives a lower estimate only:
  sigma_opt < 1.92 is "missed", not a refutation of the conjecture. Also reported: sigma_opt at N = 1e4, 1e5, 1e7 if it fits the budget.
- **B2 (certified, tier B* proposed: f64 with explicit error bounds, prime powers from Arb).** A Bohr-equivalent series
  Z_chi (chi given by rational phases on primes <= P, chi = 1 beyond) has a zero in a disc |s - s0| <= r whose left edge
  Re s0 - r is >= 1.90, proved by Rouché against the truncated sum with a rigorous tail. Missed if the best left edge is < 1.90.
  Any certified left edge above 1.7521 is still reported as an improvement of the proved lower bound.
- **B3 (upper side).** Grouped bound: with S = the primes <= 5 (branched) and every other n grouped by its S-rough part k,
  |Z_chi(sigma)| >= |A(theta)| - sum_k |B_k(theta)| - T_N for all chi. Prediction: this certifies Re s >= 2.10
  (ball arithmetic or exact rational Lipschitz bounds, tier B proposed). Missed if the best certified abscissa is > 2.10;
  the float estimate of where the grouped bound first fails is reported without prediction.

## Controls (all run in the dry run; a failure stops the round)
- K1 coefficients: r_3(n) against brute-force lattice counting for n <= 2000, and r_3(1..6) = 6, 12, 8, 6, 24, 24.
- K2 positive witness for the evaluator: at the certified zero of article 1, with theta_p = t log p, |F_N| <= T_N (rigorous tail) for N = 1e5, 1e6.
- K3 positive witness for the optimiser: on f(s) = 1 + 0.9*2^(-s) + 0.8*3^(-s) + 0.5*5^(-s) (free phases, no relation),
  sigma_opt must equal the root of 0.9*2^(-x) + 0.8*3^(-x) + 0.5*5^(-x) = 1 to 1e-6.
- K4 negative witness: at sigma = 2.30 (right of the dominance threshold) the optimiser must not reach |F| < 1e-9.
- K5 Rouché checker: (a) a disc of the same radius centred 0.1 to the right of s0 must fail; (b) a mutant with the tail set
  to zero must be flagged by a control that compares T_N with the actual remainder between N/10 and N;
  (c) the f64 error-bound evaluator against an Arb evaluation at N = 1e4 at three points: Arb ball inside the f64 enclosure.
- K6 grouped bound: at sigma = 2.5 it must exceed the plain bound of article 1 on 1000 random theta, and a mutant that
  drops one group must be caught by the identity A + sum_k B_k = F at chi = 1.

## Budget and rules
Rust for every loop (float search and the f64 certificate), python-flint for the prime powers and the cross-checks.
Cores 4,5, one job at a time, nice 19; at most 5 hours of computing for the whole track. No tier set. Failures are logged
under the original text. Nothing here links to the Riemann hypothesis; no new name is introduced.
