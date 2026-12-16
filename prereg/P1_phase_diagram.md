# P1 preregistration: zero-temperature LATTICE phase diagram of two-Gaussian potentials in (density, A2/A1)
Date 2026-12-16. Author: Claude Code session (producer, workflow track P1). Verifier: to be assigned (not the producer).
FOUNDATIONS ids used: T1, T2, T3 (exact statements at the self-dual point rho = rho*, u = 1 of each width ratio),
X1 and conjecture C4 (BCT family for u != 1; NOT assumed, this track tests it numerically), D1 (density dependence)
as corrected by P0 (experiments/P0_bridge/RESULT.md and VERIFY.md: the slide goes BCC -> FCC with increasing density;
docs/DICTIONARY.md is NOT edited here, the correction is a human gate). P0-P (tropical limit a -> infinity) is the
reference prediction. Experiment directory: experiments/P1_phase_diagram/.

**Scope: lattices only (one particle per cell), T = 0.** P2 covers only local stability of m.c.c. at a = 16 and
density one; nothing here says anything about non-lattice states (C8 open).

## Setting and coordinates (fixed now)
v(r) = A1 e^{-r^2/s1^2} + A2 e^{-r^2/s2^2}, a := s2/s1, number density rho, rho* = (pi s1 s2)^{-3/2}.
Dictionary (P0-D, exact): at covolume one, E/A1 = (theta_L(alpha) - 1) + (A2/A1)(theta_L(beta) - 1) with
lam = (rho/rho*)^{4/3}, alpha = a lam^{-1/2}, beta = 1/(a lam^{1/2}). Amplitude coordinate u := (A2/A1) a^{3/2}
(so u = 1 is the self-dual amplitude; A2/A1 = u a^{-3/2} is a fixed shift of log u for each a).
Plane coordinates: x = log10(rho/rho*), y = log10(u). Window W = [-0.2, 0.2] x [-2, 2] (area 1.6 decades^2).
The self-dual locus of each width ratio is the single point (x, y) = (0, 0) of this plane (it is a curve only when a
varies).
Width ratios a = s2/s1 in {3, 6, 10, 11, 16, 24, 40}. Priority order if the budget is short: 16, 11, 40, 10, 24, 6, 3.

## Hypotheses (one sentence each)
H1. For each a > a_c = 10.7445 (11, 16, 24, 40) the numerical global lattice minimiser is an intermediate BCT
(1 < c/a < sqrt2, Bain arc interior) on a region of positive area of W containing (0, 0), and BCC / FCC on its low- /
high-density side (P0 direction).
H2 (exploratory, no direction predicted). For a < a_c (3, 6, 10), (0, 0) is FCC/BCC (T3); whether an intermediate BCT
region exists elsewhere in W is open.
H3. The finite-a BCT region approaches the tropical strip of P0-W/P0-P (Theorem W with s_a = log(u lam^{3/4})/(pi
alpha)) as a grows, with O(1/a) corrections (P0 it04).

## Route
1. [X] Rust driver experiments/P1_phase_diagram/p1scan (uses the FO frustopt library read-only as a path dependency;
   own target dir in scratch/; no FO file edited): global lattice minimisation at each grid point by the frustopt
   multistart (saddle-free Newton, random Minkowski-reduced starts + seeds FCC, BCC, mcc), Potential terms
   (1, alpha), (A2/A1, beta). Output per point: best minimiser (Gram, V, Hessian, hits), margin to the next local
   minimum, energies of FCC, BCC, mcc, and the Bain-arc argmin (1-D).
2. [X] Classification of the best lattice: FCC / BCC (first 40 norms, rel. 1e-6), BCT(c/a) by a 1-D fit of the first 40
   norms (rel. mismatch < 1e-6), else "other". Intermediate BCT := BCT with 1 < c/a < sqrt2 and not FCC/BCC.
3. [X] Coarse grid 81 (x) x 41 (y) per a, nrand = 40 random starts (+3 seeds). Then, for each y row, bisection in x of
   every class change found on the coarse grid to |dx| <= 1e-4 (global multistart at each bisection point).
   Fallback if a full a takes > 25 min: halve the grid in x and y and record it as an amendment.
4. [X] Controls (planted where a check could pass vacuously):
   (c1) (0, 0) at a = 16, 24, 40, 11 must give m.c.c. (T1, T2); at a = 3, 6, 10 an FCC/BCC tie (T3).
   (c2) exact duality at rho = rho* (x = 0): y -> -y maps L to L* (c/a -> sqrt2/(c/a), FCC <-> BCC); checked on the grid.
   (c3) classifier planted inputs: slightly strained FCC/BCC (must NOT be "intermediate BCT"), an orthorhombic and a
        simple-tetragonal lattice (must be "other"), BCT(c/a = 1.2) (must be intermediate BCT).
   (c4) search robustness: at >= 20 points near region boundaries, rerun with 400 starts and the Gauss sampler; count
        changes of the best class.
5. [B] Arb (python-flint, rigorous tails, experiments/P0_bridge/arblat.py) at >= 4 selected grid points inside the BCT
   region (at least two with u != 1 and at least one with rho != rho*): certify that a BCT lattice with exact rational
   (c/a)^2 strictly between 1 and 2 has strictly lower energy than FCC, BCC and m.c.c. at that point. Planted control:
   the same comparison at a point where the grid says FCC (resp. BCC) must certify the reverse inequality.

## Metric (one number per a, fixed now)
A_BCT(a) = area (decades^2) of the part of W where the numerical global lattice minimiser is an intermediate BCT,
computed per y-row from the bisected boundaries (trapezoid in y). Also reported as a fraction of W.
Target: A_BCT(a) > 0 for at least one a, with the region not reduced to (0, 0) (i.e. containing grid points with
u != 1 or rho != rho*). Baseline: 0 (T1-T3 speak only at the point (0, 0) of each a: measure zero; P0-P gives a strip
only in the limit a -> infinity).
Secondary: (i) Jaccard overlap between the numerical BCT region and the tropical strip of H3, per a; (ii) number of
certified [B] points; (iii) control outcomes (c1-c4).

## Kill criterion (fixed now, from PROGRAMME.md)
No intermediate BCT region outside the self-dual point: A_BCT(a) = 0 and no grid point other than (0, 0) has an
intermediate-BCT minimiser, for every a studied. Then the physics reduces to a measure-zero set; report it as the
main result. A failure of the classifier controls (c3) or of (c1) stops the track until fixed (pipeline bug, not a kill).

## Budget
<= 12 iterations, <= 2 CPU hours total, one process at a time in the foreground, each run < 30 min (checkpointed,
resumable JSONL), `ulimit -v 4000000; taskset -c 2,3 nice -n 19`, OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1,
Python with -I. Builds (cargo, -j1) are not counted as iterations but their CPU is logged.

## Tiers expected
Phase diagram, areas, boundaries, Jaccard: [X] (float global search, not exhaustive). Selected-point comparisons:
[B] ("BCT(tau) beats FCC, BCC and m.c.c. at this point"), which is NOT a certificate that BCT(tau) is the global lattice
minimiser there. Statements at (0, 0) inherit T1-T3 ([B]/[C]). Nothing is accepted until an independent verifier re-runs it.

## What a positive result would NOT show
- Anything about non-lattice configurations (C8 open; P2 covers only local stability of m.c.c. at a = 16, rho = rho*).
- That the grid minimiser is the true global lattice minimiser (multistart is not exhaustive; [X] only), or that
  the BCT family of C4 is proved.
- Anything at T > 0, anything about real materials, anything outside W or at width ratios not computed.
- A certified point shows only that one BCT lattice beats FCC, BCC and m.c.c. there, not that it beats all lattices.
