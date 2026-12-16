# P0 preregistration: make the bridge rigorous (dictionary + weighted tropical limit)
Date 2026-12-16. Author: Claude Code session (producer, workflow track P0). Verifier: to be assigned (not the producer).
FOUNDATIONS ids used: T4 (max-min = m.c.c.), T5 (Pareto front of (N, N*) = Bain arc; uses Gauss [L]).
Conjecture touched: D1 (docs/DICTIONARY.md), first step only. Experiment directory: experiments/P0_bridge/.

## Hypotheses (one sentence each)
H-dict. The map v(r) = A1 e^{-r^2/s1^2} + A2 e^{-r^2/s2^2} at density rho -> (covolume-one lattice, two theta
series) of docs/DICTIONARY.md is exact, including the u = 1 curve (rho* = (pi s1 s2)^{-3/2}, a = s2/s1,
u = (A2/A1) a^{3/2}) and the general-density form (alpha, beta, weight lambda = 1/(alpha beta)).
H-trop. For fixed weight lambda > 0, with W_{a,lambda,u}(L) = (theta_L(a) - 1) + u (theta_{L*}(lambda a) - 1) and
log(u)/(pi a) -> s, one has -log W/(pi a) -> min(N(L), lambda N(L*) - s) for every lattice L, uniformly on
{N >= c, N* >= c}, with an explicit O(1/a) error; near-minimisers of W accumulate on maximisers of
F_{lambda,s} = min(N, lambda N* - s), and (by T5) the maximiser is unique and lies on the Bain arc for every
(lambda, s).

## Route
1. [C] Exact algebraic derivation of the dictionary (written in experiments/P0_bridge/RESULT.md), at rho* and at a
   general density, including the Poisson constant.
2. [B] Arb (python-flint, own script, rigorous tail bounds via a certified lower bound on the smallest eigenvalue of
   the Gram matrix) on >= 10 random lattices: (i) physical sum = A1 x family sum at rho*; (ii) direct sum of the
   family = theta form via Poisson (involves L*); (iii) the same at two non-self-dual densities.
   Planted controls that must FAIL with a certified nonzero difference: u = (A2/A1) a^{-3/2} (wrong exponent);
   density 1.01 rho*; Poisson without the constant.
3. [C] Hand proof of H-trop: two-sided bound e^{-pi a m_a} <= W <= e^{E(L)} e^{-pi a m_a}, m_a = min(N, lambda N* - s_a),
   from theta_L(t) - 1 <= e^{-pi (t - t0) N} (theta_L(t0) - 1); compactness (Mahler) for the ground-state statement;
   reduction of the weighted max-min to the arc via T5 (+ Gauss for the endpoints).
4. [B at sample points] Arb: certify 0 <= m_a - (-log W/(pi a)) <= E(L)/(pi a) on random lattices and Bain-arc points,
   a in {10, 20, 40, 80, 160}, lambda in {0.9, 1, 1.03, 1.1}, u in {0.1, 1, 10}. Planted control: the unweighted
   min(N, N*) in place of the weighted one must violate the certified bound for lambda != 1 at large a.
5. [X] Kill search: random lattices + local ascent of F_{lambda,s} for >= 9 values of (lambda, s); compare the best
   value with the arc optimum F*(lambda, s).
6. [X, B at one point] On the Bain arc, argmin over tau of W_{a,lambda,1}(BCT(tau)) at a = 40, 80, 160 versus the
   tropical prediction tau*(lambda).

## Metric
One number: the worst certified relative violation over all Arb checks of steps 2 and 4 (target: 0 violations, every
enclosure decided; baseline: tools/check_dictionary.py float agreement 3.2e-15, no tail bound, no L* check).
Secondary: best F_{lambda,s}(L) - F*(lambda, s) found in step 5 (target <= 1e-9; baseline: F12-H1 it03, s only, lambda = 1).

## Kill criterion (fixed now)
A lattice off the Bain arc with F_{lambda,s}(L) > F*(lambda, s) + 1e-9 (float), confirmed in Arb, for some lambda > 0.
Before declaring it: re-check T5's hypotheses (covolume one, d = 3, Gauss input, definition of domination) and whether
the candidate is an arc lattice in a non-reduced basis. A certified failure of the dictionary identity (step 2) also
stops the track (then DICTIONARY.md is wrong and must be corrected first).

## Budget
<= 12 iterations, <= 2 CPU hours total, one process at a time, each run < 30 min, cores 2,3, nice 19, ulimit -v 4 GB.

## Tiers expected
Dictionary: [C] derivation + [B] sample checks. Tropical limit for fixed L and uniform on compacta: [C].
Weighted max-min on the arc: [C] given T5 [B] and Gauss [L] (inherits B). Sample-point checks [B]; kill search [X].

## What a positive result would NOT show
- Nothing at finite a beyond the explicit O(1/a) error: the tropical limit says nothing about which lattice wins at
  a given finite a (C4 stays open; F12-H1(c) showed the correction Gamma/(pi a) is large, 25% at a = 40).
- Nothing among non-lattice configurations (C8 open), nothing at T > 0, nothing about real materials.
- Conjecture D1 (continuous density slide at finite a) is not proved: only its a -> infinity skeleton.
- The [B] checks are at sample points, not for all lattices.
