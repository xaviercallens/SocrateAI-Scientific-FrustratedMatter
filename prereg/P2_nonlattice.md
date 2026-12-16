# P2 preregistration: m.c.c. mechanical stability on the whole Brillouin zone, and cluster phases
Date 2026-12-16. Author: Claude Code session (producer, workflow track P2). Verifier: to be assigned (not the producer).
FOUNDATIONS ids used: T1, T2 (m.c.c. is the unique lattice ground state at a = 16), T7 (setting of the a = 16 point),
C8/N (open; this track does NOT close it). Source code reused by copy (never edited in FO): FO
experiments/F15_night/N (phonon.py, cert_config.py, nlib.py). Binding notes of the F15-N verifier: the non-lattice end
points of the F15-N search are stalled points, not minima; phonon positivity was certified only at sampled q; the
q-continuum and the strain coupling are not certified; the search is weak for k >= 5.
Experiment directory: experiments/P2_nonlattice/.

## Hypotheses (one sentence each)
H-BZ. At a = 16, density one, the dynamical matrix D(q) of m.c.c. for f_16 is positive definite for EVERY wave vector
q not in the dual lattice (whole Brillouin zone, acoustic region q -> 0 included).
H-strain. At a = 16 the lattice-energy Hessian of m.c.c. on covolume-one homogeneous strains (5 dimensions, symmetric
traceless) is positive definite; together with H-BZ and a block-diagonal reduction, m.c.c. is a strict local minimum
(modulo translations and rotations) against every periodic perturbation of every supercell.
H-cluster. For f_{a,1} at density one, any periodic configuration in which every particle has a neighbour at squared
distance below an explicit delta_c(a) (cluster crystals in particular) has energy strictly above m.c.c.

## Route
1. [C] Exact split D(q) = 4 pi^2 e^{-pi a |q|^2} q q^T + R(q) (the xi = 0 term of the Poisson-summed wide part is the
   only large term near Gamma), closed form of R via pairs +-xi (cosh/sinh), and a 2x2 Schur lemma: D(q) > 0 if R is
   positive on q-perp with margin mu and (Lambda - |R|) mu > |R|^2.
2. [C + B] Region B (0 < |q| <= r0): explicit lower bound w^T R(q) w >= |q|^2 Psi(q_hat, w) for unit w perp q, Psi a
   finite sum (rigorous tails); certify min Psi > 0 by Arb branch-and-bound over (q_hat, w) in angle boxes; certify
   the Schur condition with an explicit bound |R(q)| <= K |q|^2.
3. [C + B] Region A (q at distance >= r0 from the dual lattice): D(q) >= 4 pi^2 sum_{xi in F} h(xi - q) - eps I with
   eps = 4 pi a (theta(a) - 1) + 4 pi^2 tr S_0 (Arb), and for a triple F the bound
   lambda_min >= min_i e^{-pi a |y_i|^2} * 4 det(Y)^2 / (sum |y_i|^2)^2, evaluated in Arb on boxes covering the
   reciprocal cell; boxes inside the r0-ball of a dual point are handed to region B; bisection otherwise.
4. Planted controls (must NOT certify): the same pipeline on (i) a narrow-part sign flip, (ii) simple cubic (known
   unstable at sampled q, F15-N V9), (iii) r0 chosen too large for region B. A control that certifies is a pipeline bug.
5. [B] Lattice Hessian of m.c.c. at a = 16 on symmetric traceless strains (5x5, Sylvester minors in Arb), [C] the
   reduction (inversion symmetry: forces vanish at every homogeneous strain, so strain-displacement cross terms vanish).
6. [C + B] H-cluster: m >= (1/k) sum_i e^{-pi a d_i^2} (narrow part only, positive dual part dropped), hence
   delta_c(a) = -log(m_mcc)/(pi a), certified in Arb at a = 16, 24, 40; literature [L] for the Q+ criterion
   (Likos et al. 2001), to be read before citing.
7. Only if 1-6 are done and budget remains: a = 24, 40 versions of steps 2-3. Step (c) of the task (a stronger k = 5..8
   search) is out of scope for this prereg.

## Metric
One number: the fraction of the reciprocal cell (volume) covered by a certified box (target 1.0, i.e. every q not in
the dual lattice certified, with region B covering the ball |q| <= r0 entirely; baseline: F15-N N1, 4095 + 240 isolated
points, volume fraction 0). Secondary: the smallest certified margin (min Psi and min region-A ratio), and the number
of planted controls that correctly fail (target 3 of 3).

## Kill criterion (fixed now)
From PROGRAMME.md: a lower-energy periodic configuration certified [B]. Within this track it can only appear as a
certified NEGATIVE eigenvalue of D(q) at some q (which gives a lower-energy periodic configuration in a supercell by a
small displacement; then certify that configuration with cert_config.py before declaring), or a certified negative
direction of the strain Hessian. A failure to certify (undecided boxes) is NOT a kill: it is reported as a gap.

## Budget
<= 12 iterations, <= 2 CPU hours total, one process at a time in the foreground, each run < 30 min,
`ulimit -v 4000000; taskset -c 2,3 nice -n 19`, OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1, Python with -I.

## Tiers expected
H-BZ: [C] (lemmas) + [B] (Arb boxes) => proposed [B] for "D(q) > 0 for every q at a = 16". H-strain: [B] 5x5 + [C]
reduction. H-cluster: [C] + [B] constant; Q+ context [L]. Nothing here is accepted until an independent verifier re-runs it.

## What a positive result would NOT show
- That m.c.c. is the ground state among periodic (or general) configurations: local stability is not global
  optimality; C8/N stays open. A strict local minimum can coexist with lower configurations far away.
- Anything at a != 16 unless step 7 is done; anything at u != 1, at densities other than one, at T > 0.
- H-cluster excludes only configurations where EVERY particle has a close partner (or, in the pair form, any close
  pair at the stated k-dependent threshold); it says nothing about non-cluster structures.
- Nothing about the F15-N stalled points (they remain stalled points, not minima) and nothing new for k = 5..8.
