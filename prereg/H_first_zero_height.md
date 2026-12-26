# PREREG — track H: at what height do the zeros near the frontier of the rock-salt sum appear?

Frozen on 26 December 2026 before any run on the rock-salt sum (the code was tried once on a three-term toy series to see
that it runs). Producer: Claude (Anthropic), AI assistance declared. No tier is set by the producer. Everything here is
floating point and Monte Carlo: tier X at best.

## Question
Track B proves that Z(s) = sum (-1)^n r_3(n) n^(-s) has zeros of real part above 1.9369, without locating them. The
right-most zero seen below height about 150 has real part 1.7521. How high must one go to meet a zero of real part
above sigma_0, for sigma_0 = 1.80, 1.85, 1.90, 1.92?

## Existing work (searched before freezing)
- Our own round F35 (FrustratedOptimality repository): Jessen density of the same sum by plain Monte Carlo,
  c = 0.051410 +- 0.000685 zeros per unit height in the strip 1.55 < sigma < 2.30, checked against two certified
  windows (7 zeros against 7.55 predicted over a height of 146.8). It gives the total, not the profile in sigma, and plain
  Monte Carlo cannot see the rare right edge.
- Literature (sub-agent pass of this morning, see track C LOG): Mantovanelli, arXiv:2609.04993, does this for the
  Fibonacci zeta function (exploratory numerics, a closed-form edge). NOT FOUND for an Epstein or lattice sum.

## Method
Bohr lift F_sigma(theta) on the torus of prime phases, truncated at n <= N. By the Kac–Rice formula the density of zeros
per unit height and unit sigma is rho(sigma) = p_sigma(0) E[|F'|^2 given F = 0], where p_sigma is the density of the
complex random variable F_sigma(theta) for uniform theta. We estimate P(|F_sigma| < r) for small r by subset simulation
(levels at the 10 % quantile, Metropolis moves on one prime phase at a time inside each level; Rust, mode `dens` of the
crate of track B), then rho = P/(pi r^2) times the mean of |F'|^2 over the last level.
Rate of zeros of real part above sigma_0: R(sigma_0) = integral of rho from sigma_0 to the frontier (trapezoid on log rho
over the grid below, cut at 1.93). Height scale: H(sigma_0) = 1/R(sigma_0) (mean spacing; a Poisson reading, not a bound).
Grid: sigma = 1.55, 1.60, 1.65, 1.70, 1.75, 1.80, 1.85, 1.88, 1.90, 1.92. N = 1e4, M = 2000 samples per level, thinning
5 sweeps, r = 0.02 times the mean of |F| at level 0 (not smaller than 0.01), three independent seeds per sigma.

## Coarse estimate made before freezing
Total rate 0.0514 per unit height (F35). One zero at 1.752 below height 150, i.e. R(1.75) of order 1/150 if typical.
The frontier of the truncated sum at N = 1e4 is 1.9399 (track B), so 1.92 is 0.02 below it: the estimate there is the
least reliable.

## Frozen predictions
- H1 (positive control against F35): the integral of rho over [1.55, 1.93] lies within 20 % of 0.0514.
- H2: R(1.75) lies between 1/1500 and 1/15 per unit height (the observed zero at height 9.4 is not atypical by more
  than a factor 10 either way).
- H3 (the bet): log10 H(1.90) > 12, i.e. zeros of real part above 1.90 are out of reach of any direct search, and
  log10 H(1.80) lies between 3 and 8. My confidence: about 60 % for each half.
- H4: log10 rho is concave in sigma on the grid from 1.70 on (the decay accelerates towards the frontier).

## Controls (all run; a failed control means NO VERDICT for the predictions that depend on it)
- K1 (planted, exact answer): for the toy series 1 + 0.9·2^(-s) + 0.8·3^(-s) + 0.5·5^(-s) at sigma = 0.75 and 0.78, the
  subset-simulation estimate of log10 P(|F| < r) agrees within 0.15 with an exact quadrature (two phases on a grid, the
  third integrated in closed form).
- K2 (plain Monte Carlo agreement): at sigma = 1.60, P(|F| < r) by subset simulation agrees with a direct count over
  2e6 uniform samples within 3 standard errors of the direct count or 25 %, whichever is larger.
- K3 (r^2 law): between the last two levels, the slope of log P against log r lies in [1.7, 2.3] at every sigma.
- K4 (truncation): at sigma = 1.85, log10 rho at N = 3e4 differs from N = 1e4 by less than 15 % of its value.
- K5 (seeds): the three seeds agree within 10 % on log10 P at every sigma; the spread is reported as the error.
- K6 (negative control): at sigma = 2.00, to the right of the certified frontier, the simulation must fail to reach
  r (the threshold stalls above r): if it "finds" probability mass at |F| < r there, the code is wrong.

## What will not be claimed
No rigorous bound on any height. No statement for the untruncated series near 1.93. No statement on other crystals.
Nothing about where in height the zeros are (only how rare). No link with the Riemann hypothesis.
