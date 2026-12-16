# P5 preregistration: m.c.c. against every FCC/BCC coexistence along the whole self-dual curve, and what this says about Torquato-Stillinger 2008
Date 2026-12-16. Author: Claude Code session (producer, workflow track P5). Verifier: to be assigned (not the producer).
FOUNDATIONS ids used: T7 (a = 16 coexistence certificate, F12-H3), T2/T3 and F9-H2 Theorem B (sign of the lattice gap
D(a), a_c bracket), T1 (context), C8/N (OPEN; not closed here), P2 results (P2-local, P2-cluster; proposed, verified
accept_with_notes), FO F15-N (certified gaps of the best non-lattice configurations found; search [X]).
Code reused by copy, never edited in FO: F12_tropical/H3/arbtheta.py and h3lib.py (copied into
experiments/P5_duality/from_FO/). Experiment directory: experiments/P5_duality/.

## Literature reading fixed now [L]
Torquato & Stillinger, PRL 100 (2008) 020602, arXiv:0710.5315v3 (read in full by this session, 2026-12-16). The paper
has no numbered sections. Relevant items: definition of U and of a ground state (p. 2, before eq. (1): U is twice the
energy per particle plus v(0); "a classical ground-state configuration is one that minimizes U"); admissible potentials
(p. 2, after eq. (2)); Lemma, eq. (3); Theorem 1, eqs. (4)-(6) (duality relations); Theorem 2 (Maxwell double tangent in
the U - 1/rho plane, p. 4); note [16] (coexistence ground states not periodic); definition of completely monotone and the
Conjecture (pp. 8-9). In d = 3 the Conjecture names FCC for rho <= rho_1, BCC for rho >= rho_2, and FCC/BCC coexistence
between (rho_2 > rho_1 in d = 3).

## Hypotheses (one sentence each)
H-curve. There is an explicit a_+ with 0 < a_+ - a_c <= 1e-6 such that for EVERY a >= a_+ (and, by the symmetry
f_{1/a} = a^{3/2} f_a, every a <= 1/a_+) the m.c.c. lattice at density one has strictly lower energy per particle than
FCC, BCC and every FCC/BCC coexistence (any densities, any number of phases, mean density one).
H-window. The lattice threshold a_c of T2/T3 is NOT the coexistence threshold: there is an explicit a_- > a_c at which
an explicit FCC/BCC coexistence (one chord) has strictly lower energy than m.c.c. at density one; hence the threshold
lies in (a_-, a_+) and T2 alone does not decide the comparison on (a_c, a_-].
H-sep. [C] Any finite mixture of periodic configurations (any k, any cells) with mean density one and energy <= that of
m.c.c. has sum_i lambda_i (v_i - 1)^2 / v_i <= m_mcc(1) (every phase is within about sqrt(m_mcc) of density one).
H-nonlat. At a = 16, 24, 40, the certified best non-lattice configurations of F15-N and the cluster bound of P2 lie
above m.c.c.; we also place them relative to the FCC/BCC envelope.

## Route
1. [C] General-a version of F12-H3 Lemma 1 + Lemma 2: with sigma = S(a)/2, S = theta_FCC(a) + theta_BCC(a) - 2, the
   theta' terms cancel and b(a) := m_FCC'(1) + sigma = -(m_BCC'(1) + sigma); then
   env_a(1) - E_mcc(1) >= D(a) - b(a)^2 (1 + delta)/4 provided the far-region conditions hold (checked for all a >= 10).
2. [B] Reproduce T7 at a = 16 (control: must give 1.4391083936549e-26) and evaluate the margin at a = 11, 12, 24, 40, 64.
3. [B] Near a_c: enclose D' and b^2 on [a_c - 1e-6, a_c + 1e-6] (ball in a), deduce a_+; certify a chord below E_mcc at
   a_- (and on [a_c_lo, a_-] by ball cover).
4. [B] Cover [a_c + 1e-6, A1] by ball-in-a evaluations of D(a) - b(a)^2 (1 + delta)/4 > 0 (adaptive bisection).
5. [C + B] Tail lemma for a >= A1: monotone normalised theta ratios, constants certified at A1 only.
6. [B] Re-certify (copied FO cert_config.py) the F15-N best non-lattice configurations at a = 16, 24, 40; compare with
   E_mcc and with env bounds at the same a.
7. Planted controls (must NOT certify): a = 10.5 (< a_c), the near-window with the b^2 term dropped (would wrongly claim
   a_+ = a_c), m.c.c. replaced by FCC (margin 0), a wrong sigma sign; a chord control below a_c.
8. Decision text on TS 2008 with explicit hypotheses (readings of "ground state" and of the coexistence interval).

## Metric
One number: the certified threshold a_+ such that H-curve holds for all a >= a_+; reported as a_+ - a_c (target
<= 1e-6; baseline: T7 = the single point a = 16, plus the density interval of F12-H3 Theorem 2). Secondary: the width
a_+ - a_- of the bracket of the coexistence threshold; number of planted controls that correctly fail (target all).

## Kill criterion (fixed now)
K1 (PROGRAMME P5): a non-lattice periodic competitor certified [B] below m.c.c. at a studied point: then m.c.c. is not
the ground state there and this family gives no TS statement through m.c.c. (report as main result). K2: the a = 16
reproduction does not give a positive margin (would contradict T7): stop and report. A failure to certify part of the
a-range is NOT a kill; it is reported as a gap.

## Budget
<= 12 iterations, <= 2 CPU hours, one process at a time in the foreground, each run < 30 min,
`ulimit -v 4000000; taskset -c 2,3 nice -n 19`, OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1, Python with -I.

## Tiers expected
H-curve: [C] (lemmas) + [B] (Arb). H-window: [B]. H-sep: [C]. H-nonlat: [B] at single configurations, search [X].
TS reading: [L]. All proposed; nothing accepted without an independent verifier.

## What a positive result would NOT show
- That m.c.c. is the ground state at any a (C8 open): only that the states NAMED by the TS 2008 conjecture at density
  one are beaten by a lattice. No claim of a "counterexample" to TS 2008 is made in this track (programme rule; human
  gate), and the logical status of this observation is stated with its hypotheses only.
- Anything at T > 0, at u != 1, at densities other than one (except the a = 16 interval already in T7), about
  non-periodic configurations, or about real materials.
- That the coexistence threshold is unique in (a_-, a_+).
