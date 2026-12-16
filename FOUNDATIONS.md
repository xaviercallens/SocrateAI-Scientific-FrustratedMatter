# FOUNDATIONS - the mathematics this repository stands on

Source: SocrateAI-Scientific-FrustratedOptimality v3.5.0 (DOI 10.5281/zenodo.25251979), written "FO" below. Paths are
relative to that repository. Every entry was accepted by an independent verifier in FO, usually "accept with notes";
the notes are in the VERIFY.md files and must travel with the statement. Nothing here is peer reviewed.

## Setting
Self-dual two-scale Gaussian, for a > 0 and u > 0:
    f_{a,u}(r^2) = exp(-pi a r^2) + u a^{-3/2} exp(-pi r^2 / a),       f_a := f_{a,1}.
f_{a,u} is completely monotone in r^2. For a lattice L in R^3 of covolume one (density one), Poisson summation gives,
up to a constant, the lattice energy V_{a,u}(L) = (theta_L(a) - 1) + u (theta_{L*}(a) - 1).
N(L) = minimal squared norm of L; L* = dual lattice; m.c.c. = body-centred tetragonal lattice with c/a = 2^{1/4},
isodual, N = (1 + sqrt2)/2. a_c = 10.7445... is the scale where FCC/BCC and m.c.c. have equal energy (FO F9-H2).

## Theorems (proved, verified)
| id | statement | tier | source in FO |
|---|---|---|---|
| T1 | m.c.c. is the unique lattice ground state of f_16 among covolume-one lattices in R^3 | B (+ C, L) | experiments/F11_rust_phase (RESULT_C, VERIFY_C) |
| T2 | For every a > a_c, and by duality every a < 1/a_c, m.c.c. is the unique lattice ground state of f_a (nothing at a = a_c) | C + B; the last window (a_c, 10.79296875] has one B* part | F12_tropical/H4, F13_conjectures/T1, F15_night/W and H |
| T3 | Below a_c, m.c.c. is not the lattice ground state: FCC/BCC have strictly lower energy | B | F9_frontier H2, F13 T1 negative control |
| T4 | max over L of min(N(L), N(L*)) = (1 + sqrt2)/2, attained only at m.c.c.; the maximum is a strict cone | B | F12_tropical/H1 (Theorem A) |
| T5 | The Pareto-optimal lattices for (N(L), N(L*)) are exactly the BCT lattices of the Bain arc, from BCC to FCC | B + C (Gauss L) | F13_conjectures/T3 |
| T6 | On the Bain path, duality is an exact Ising symmetry with field -tanh(log(u)/2); no tricritical point for a >= 1; every transition of the path ground state is first order | C + B | F12_tropical/H2 |
| T7 | At a = 16, density one: m.c.c. has lower energy than FCC, BCC and every FCC/BCC coexistence (margin 1.4e-26 of the energy, 0.168 of its lattice-dependent part). Not called a counterexample to Torquato-Stillinger (lattices only; m.c.c. not shown to be the ground state among all configurations) | C + B | F12_tropical/H3 |
| T8 | d = 4: the max-min lattice is D4, uniquely. d = 5: max min(N, N*) >= 7/5 > 4^{1/5}, so neither D5 nor D5* is the max-min lattice | C + L; B + C | F13_conjectures/T2 |
| T9 | Scale frustration Phi_3 > 3e-4: no lattice is optimal at every scale for this family (with FCC as comparator) | B (domain lemmas L) | F8_decisive/A2_phi3 |

## Numerical facts (not theorems)
| id | statement | tier | source |
|---|---|---|---|
| X1 | For u != 1 and a > a_c, a continuous family of BCT ground states, c/a strictly between 1 and sqrt2, through m.c.c. at u = 1; its u-window widens with a (grid inner bounds) | X (reproduced) | F11_rust_phase (RESULT_E, VERIFY_E) |
| X2 | d = 5: Bavard's isodual Lambda_5 (value 7/5) is the best max-min lattice found; certified strict local maximum; global only [X] | X (+B local) | F13_conjectures/T2 |
| X3 | At a = 40, 80 the lowest lattice energies found are D4 (d = 4) and Lambda_5 (d = 5) | X | F13_conjectures/T2 |

## Open conjectures (FO experiments/STRUCTURING_HYPOTHESIS.md)
| id | statement | status (2026-12-15) | physics that depends on it |
|---|---|---|---|
| C3-sharp | m.c.c. is the unique lattice ground state for every a > a_c | PROVED for lattices (now T2), 2026-12-16 | exact phase boundary P1 |
| C4 | For u != 1 the ground state slides along the Bain arc (the BCT family X1) | open | whole T = 0 phase diagram P1 |
| C5' | The conical maximum forces the first-order transitions | open | Bain-path physics P4 |
| C6 | In dimension d the large-scale ground state is the max-min lattice M_d | d = 3, 4 done (T2, T8); d = 5 open (X2; 7/5 <= M_5 <= sqrt2, F15-D lemmas); d = 6, 7 open | none in 3D; d > 3 is mathematics |
| C7 | The minimax lattice of Phi_3 is the max-min lattice | open | - |
| C8 / N | m.c.c. stays the ground state among non-lattice periodic configurations | open; F15-N: nothing below m.c.c. for k = 2..8 points per cell at a = 16, 24, 40 [X, weak for k >= 5]; m.c.c. phonons positive at sampled wave vectors [B] | everything physical: P2 is a prerequisite |
| B2 | Moebius of frustration (arithmetic bridge) | Leech numerics agree (12.928 vs 12.926) [X]; hand proof for even unimodular ranks 8-24 [C], probably classical | none (number theory) |

## What the mathematics does NOT give
- No statement at temperature T > 0.
- No statement among non-lattice configurations (C8 open), so T1-T2 are "lattice ground state" results only.
- Theorems hold for u = 1 exactly; for u != 1 only floating-point evidence (X1).
- No claim about any real material.
