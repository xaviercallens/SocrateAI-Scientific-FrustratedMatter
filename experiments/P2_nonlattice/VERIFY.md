# P2_nonlattice verification
Verifier: independent Claude Code session (workflow track P2, verifier role; did not produce RESULT.md). Date 2026-12-16.
Inputs read: AGENTS.md, prereg/P2_nonlattice.md (d351f4f), LOG.md, RESULT.md, cert_bz.py, p2arb.py, p2fun.py,
strain_cluster.py, it12_controls.sh, from_FO/phonon.py, producer outputs it09/it11/it12/it12b.
Every run: `ulimit -v 4000000; taskset -c 2,3 nice -n 19`, OMP/OPENBLAS threads 1, python -I, one process at a time, in
the foreground. Verifier CPU in total: about 38 min.

**Verdict: accept_with_notes.** Every decisive computation re-runs with the same output, to the last digit printed. The
hand lemmas hold; I re-derived them below. An independent real-space computation (mpmath, no Poisson summation, no
producer code) agrees with every certified statement and never contradicts a producer bound. The notes are about
wording (one overclaim in a heading) and two small rigor nits that change nothing. Tiers stay PROPOSED. Promotion is a
human decision.

## 1. Re-runs of the producer's decisive computations
| # | command (from experiments/P2_nonlattice) | verifier output | result |
|---|---|---|---|
| R1 | `cert_bz.py mcc 16 0.15 0.25 0.025 B` (producer code, unchanged; inner ball and shells to 0.25) | verify/v01_regionB_to0.25.txt | identical to it11: inner 1130 boxes, min_psi 4.47908e-25, K_in 8.390e-14, Schur passes; shells 5350 / 9200 / 17322 / 37218 boxes, same min_muT. 215 s |
| R2 | `verify/rerun_shell.py 0.25 0.275`: the last shell, the producer's functions with the exact cert_bz.py parameters. I split the run only because the full region-B run, 549 s, is too close to the tool's 600 s foreground limit | verify/v02_regionB_shell_0.25_0.275.txt | identical to it11: 89 976 boxes, min_muT 1.54588e-26, certified. 251 s |
| R3 | `P2_TLIM=560 cert_bz.py mcc 16 0.15 0.275 0.025 A`, a FRESH run: I first moved the producer's checkpoint to scratch/producer_regionA_ckpt_moved_by_verifier.pkl, so this is not a resumed run | verify/v03_regionA_fresh.txt | identical to it09: 129 511 boxes, 62 447 certified, 2 309 inside rB-balls, 0 undecided, covered 1.0, min log10 margin 5.87e-5. 166 s. Note: 129 511 = 2 x 64 756 - 1, so the leaves of the bisection tree are exactly the 62 447 + 2 309 boxes, and coverage follows from the stack being exhausted, not from the float sum of volumes |
| R4 | `./it12_controls.sh` (3 planted controls + strain_cluster.py) | verify/v04_controls_and_strain.txt | identical to it12/it12b: sign flip NOT CERTIFIED, rho = 0.3 NOT CERTIFIED, sc A and B NOT CERTIFIED; strain minors and diagonal identical; FD check = 2Q to 8 digits in both directions (the nan of it12 is gone); delta_c identical |

## 2. Independent re-implementation (verify/, verifier's own code)
`verify/indep_D.py` (mpmath, dps 50) computes D(q) **directly in real space**. The wide Gaussian
a^{-3/2} e^{-pi r^2/a} is summed over |l|^2 < 520, the dropped part is below 1e-40, and 1 - cos is written as 2 sin^2
to avoid cancellation. No Poisson summation is used. It imports the producer's bound functions only to test them against
this ground truth. `verify/indep_strain_cluster.py` (mpmath, dps 70) computes the strain Hessian by finite differences
of the real-space energy, and the cluster constants and the F15-N energy formula by direct sums. All of this is [X]
(high-precision floating point). It is a cross-check, not a certificate.

| check | output | result |
|---|---|---|
| Poisson form used by Lemma S vs real space, 6 q | v05 | max entry difference <= 3.5e-16 e^{-pi a N} (about 1e-42), entries up to 1e25 e^{-pi a N}: the formula D = D_n + 4pi^2[sum h(xi-q) - sum h(xi)] is right |
| Near Gamma: 120 q (20 per region: inner ball, 5 shells; random and axis directions, shell endpoints, r down to 1e-3) | v06 | lambda_min(D) > 0 at all 120 (min 0.55 e^{-pi a N} at r = 1e-3). The producer's pointwise bounds are never above the truth: inner Psi lower bound <= true transverse eigenvalue / r^2 (min ratio 1.056); shell muT <= true transverse eigenvalue (min ratio 1.234); the true A = u^T R u and |x|^2 lie inside the producer's enclosures (0 violations). Every true value is far above the certified minima: inner min(T/r^2) = 84 402 vs certified 100; shells: min true T = 6 601, 9 597, 32 549, 48 512, 58 781 vs certified 1.58, 0.32, 1.25, 6.7, 3.5 (all in units of e^{-pi a N}) |
| Whole cell: 110 q (10 special points incl. q = xi/2 and zone-boundary points, 100 random) | v07 | lambda_min(D) > 0 at all (min 3 820 e^{-pi a N}); the region-A inequality lambda_min(D) >= 4pi^2 det(G_F)/e2(G_F) - eps(q) holds at all 110 (F = every dual point with \|xi - q\|^2 < 1.45, eps from the producer's eps_box). Min ratio 1.0000001: in generic directions the bound is nearly exact (G_F is close to rank one), and it still never crosses the truth |
| Planted faults, direct detector | v08 | simple cubic: 18 of 19 q negative (most negative -1.3e-19 at t = (1/2, 1/2, 0)); m.c.c. with the narrow part sign-flipped: negative near Gamma (-8.7e-25 at t = (0.05, 0, 0)). The detector can fail a lattice. This also confirms that controls 1 and 3 are genuinely unstable inputs |
| Planted faults, bound comparator | v06, v07 | a bound inflated ADDITIVELY by 1e-23 (inner) or with eps set to 0 (region A) is NOT flagged at the sampled points, because the true values have large slack there. MULTIPLICATIVE inflation is detected: a factor above 1.056 (inner), 1.234 (shells) or 1.0000001 (region A) gives a violation at a sampled point. So the comparator has power, but only against errors of this relative size |
| Strain Hessian, FD of the real-space energy (h = 1e-6) | v10 | B = Hessian/2 diagonal in the producer's basis: 9538.3776, 430.66999, 9538.3776, 27898.951, 27898.951 (e^{-pi a N}); off-diagonal <= 1e-32; leading minors 9538.38, 4.10789e6, 3.91826e10, 1.09315e15, 3.04979e19, identical to the producer's Arb minors; gradient about 0 (<= 1e-20) |
| Cluster constants, direct theta sums, a = 16, 24, 40 | v09 | m_mcc, delta_c (1.15194758154, 1.17033418006, 1.18504322117) and the pair thresholds agree to every digit; isoduality theta_L = theta_L* to 1e-69 relative |
| F15-N energy formula (start of the P2-cluster proof) on k = 2 configurations in a covolume-2 cell, real space vs 1 - a^{-3/2} + narrow + (1/k^2) sum e^{-pi a\|xi\|^2}\|S\|^2 | v09 | agrees to 1e-44 on 4 configurations; m >= (1/k) sum_i e^{-pi a d_i^2} holds in each case |

## 3. Hand re-derivations [C]
- **Poisson form and Lemma S.** I derived both from scratch. Hess(f_w) has Fourier transform -4pi^2 k k^T e^{-pi a|k|^2},
  and covolume one gives D_w = 4pi^2[sum_xi h(xi - q) - sum_{xi != 0} h(xi)]. The xi = 0 term is 4pi^2 c q q^T. Pairing
  +-xi gives (xi-q)(xi-q)^T e^{s} + (xi+q)(xi+q)^T e^{-s} = 2[(xi xi^T + q q^T) cosh s - (xi q^T + q xi^T) sinh s], and
  each summand of the producer's formula is even in xi, so the stated R(q), w^T R w, A = u^T R u and X = w^T R u (the
  code in shell_AX and shell_box) are all correct.
- **Lemma Q** (Schur form with ||R|| <= K) and **Lemma Q'**. D > 0 iff, for every unit w perp u, the 2x2 form on
  span(u, w) is positive. With T(w) >= mu_T, |X(w)|^2 <= |x|^2 and Lam = 4pi^2 r1^2 e^{-pi a r2^2} <= 4pi^2 r^2 c, the
  test (Lam + A) mu_T > |x|^2 with Lam + A > 0 is sufficient. Correct.
- **Inner-ball bounds.** c cosh s - 1 >= c s^2/2 + (c - 1) >= c s^2/2 - pi a r^2. 1 - cos x >= x^2/2 - x^4/24 holds for
  all x, and multiplying it by the non-negative 4pi^2 a^2 (l.w)^2 keeps the inequality. 1 - cos x <= x^2/2 for the
  -2 pi a part. x^4 <= (2pi)^4 rho^2 r^2 (l.u)^4. The dropped-term tails are >= -4pi^3 a r^2 e|x|^2. All checked.
  K_in: |c cosh s - 1| <= r^2 (pi a + 2pi^2 a^2 |xi|^2 C), c|sinh s| <= |s| cosh s, ||xi q^T + q xi^T|| <= 2|xi| r.
  Correct.
- **Shell bounds.** g(y) = y/2 - y^2/24 is increasing on [0, 6], and the code requires 4pi^2 r2^2 |l|^2 <= 6. It uses
  cosh(s) >= cosh(2 pi a r1 xi.u) and c >= e^{-pi a r2^2}, and 1 - cos <= min(2, x^2/2), with the min resolved
  conservatively when the ball straddles 2. **det(P + M) = det P + tr(adj(P) M) + det M** holds for 2x2 matrices.
  adj(p p^T) = p_perp p_perp^T, so tr(adj P M) = sum W_k (M11 p2^2 - 2 M12 p1 p2 + M22 p1^2), and Cauchy-Binet gives
  det P = sum_{k<j} W_k W_j (p_k x p_j)^2. With det > 0 and tr > 0, lambda_min >= det/tr. All checked. The tails of
  A and X: |terms| <= 3|xi|^2 e^{-kappa pi a |xi|^2} with kappa = 1 - 2 r2/sqrt(R2). Correct.
- **Region A.** D_n >= -2 pi a sum e_l (1 - cos) I. Dropping dual terms is allowed because they are PSD. S_0 <= (Gershgorin
  lambda_max + tail trace) I. Cauchy-Binet gives det G and e2(G), and lambda_1 lambda_2 lambda_3 <= lambda_1 e2. Endpoint
  weights are monotone in |y|^2. The parallelepiped lies in a ball when its 8 vertices do (the ball is convex), and
  periodicity reduces this ball to the region-B case. The half cell t1 in [0, 1/2] is enough because D(-q) = D(q).
  Correct.
- **Symmetry.** m.c.c. = body-centred tetragonal (a = 2^{1/4}, c = sqrt 2). Its point group 4/mmm contains the mirrors
  x -> -x, y -> -y, x <-> y and z -> -z, and D(gq) = g D(q) g^T. So th in [0, pi/2], ph in [0, pi/4] is a fundamental
  domain for q_hat, and the full transverse 2x2 block covers every w. Correct.
- **Enumeration and tails.** The search box |n_c| <= R |column c of M^{-1}| + 1 is complete. The packing count with
  rho0 = sqrt(nu)/2 is valid, and nu is the certified minimal norm (attained inside R2). Correct, apart from nit N2.
- **P2-local reduction.** At every homogeneous strain of a Bravais lattice each site is an inversion centre, so all forces
  vanish identically in the strain. Hence the mixed strain-displacement derivatives vanish at u = 0. The displacement
  block Bloch-decomposes into D(q), q in (supercell lattice)*/L*. q = 0 gives the three translations, and rotations are
  removed by taking X symmetric (polar decomposition). The strain gradient is exactly zero: T1/T2 (m.c.c. is the lattice
  minimum, so it is an interior critical point) or, directly, isoduality plus 4/mmm symmetry. The Arb "ball contains 0"
  is consistent with this but is not itself the proof (note N3). Correct.
- **P2-cluster.** I re-derived the F15-N formula for k points in a covolume-k cell (and checked it numerically, see v09).
  The dual sum is >= 0 because the wide Gaussian has a positive Fourier transform. Keeping one nearest term per i gives
  m >= (1/k) sum e^{-pi a d_i^2}. In the pair form, (i, j, l) and (j, i, -l) are distinct because l = 0 with i = j is
  excluded, hence the factor 2/k. m_mcc = 2(theta - 1) by isoduality. Correct.

## 4. Claim-by-claim table
| claim | producer's proposed tier | verifier finding | verifier recommends |
|---|---|---|---|
| P2-BZ: D(q) > 0 for every q not in L*, m.c.c., f_16, density one | [B] + [C] | re-run identical (R1-R3); lemmas re-derived; independent real-space check agrees (230 q, 0 contradictions) | [B] (inherits [C] lemmas), as proposed |
| P2-strain: 5x5 strain Hessian positive definite, gradient 0 | [B] | re-run identical (R4); independent FD agrees to every printed digit | [B], as proposed; gradient = 0 rests on T1/T2 or symmetry (N3) |
| P2-local: strict local minimum mod translations and rotations against every periodic perturbation of every supercell, a = 16 | [C] + [B] inputs | reduction re-derived and correct | [C] with [B] inputs, with the wording of note N4 |
| P2-cluster: every particle within squared distance delta_c(a) of a neighbour implies E > E_mcc (any periodic configuration, density one, u = 1); constants at a = 16, 24, 40 | [C] + [B] constants | proof re-derived; formula checked numerically; constants reproduced independently | [C] + [B], as proposed; the heading "cluster phases excluded" overclaims (N1) |
| Planted controls (3 of 3 NOT CERTIFIED) | - | reproduced; the independent detector confirms that sc and the sign-flipped m.c.c. really have negative eigenvalues | ok; control 3 is weak, as the producer says |
| Kill not fired; C8/N open | - | agreed: nothing here gives a lower configuration, and nothing here closes C8/N | - |

## 5. Notes
- **N1 (overclaim, wording).** The RESULT.md heading ("cluster phases excluded") and the commit message of 5d177f1
  ("cluster phases excluded at density one") say more than the theorem. The theorem is a T = 0 energy comparison at
  density one and u = 1. It covers configurations in which EVERY particle has a partner closer than delta_c (or, in the
  pair form, a single pair below the k-dependent threshold), and it compares their energy with m.c.c. It says nothing
  about cluster PHASES at T > 0 (rule 5), at other densities, or at fixed pressure. Suggested wording: "cluster
  configurations (each particle with a neighbour at squared distance < delta_c(a)) have energy above m.c.c. at T = 0,
  density one". Section 1 of RESULT.md already states the condition correctly.
- **N2 (rigor nit, no effect).** p2arb.Lat.tail (and phonon.py's tail) sums the shells j = 0..399 and adds no bound for
  j >= 400. The missing remainder is below e^{-kappa pi a (R2 + 400)} x poly, under 1e-7000 here for every kappa used. It is rigorously negligible,
  but strictly speaking it is not included in the ball. A one-line geometric remainder would close it.
- **N3 (logic).** "The gradient is a ball around 0" shows consistency, not criticality. Exact criticality, which P2-local
  needs, comes from T1/T2 or from isoduality plus 4/mmm symmetry. RESULT should name that source.
- **N4 (scope of P2-local).** The strict local minimum holds separately for each supercell: the neighbourhood size is not
  uniform in the supercell size, and the claim says nothing about non-periodic perturbations or about global optimality.
  RESULT section 6 states the global part correctly; the uniformity caveat should be added. It is T = 0 only.
- **N5 (thin margins).** The certified margins are thin in places: shell [0.175, 0.2] muT = 0.32 e^{-pi a N}, and the
  region-A log10 margin 5.9e-5. This is expected, because bisection stops at the first box that passes. The true
  quantities are 4 to 5 orders larger (section 2), so the thinness reflects box overestimation, not a near-instability.
- **N6 (prereg deviation, documented).** Region A uses a per-box eps with Gershgorin lambda_max(S_0) and an angularly
  separated subset F, where the prereg had a global eps with tr S_0 and a triple F. Region B uses 2D q_hat B&B with an
  exact 2x2 block, where the prereg had a 3D Psi B&B. Both changes are recorded in LOG.md, and both are valid
  strengthenings or equivalents.
- **N7.** The literature pointer (Likos et al.) is not used in any proof. No novelty claim is made, and none should be
  made before docs/LITERATURE.md has a review. The verifier made no novelty assessment.
- Not verified, because nothing was claimed: a = 24, 40 for P2-BZ and P2-strain; T > 0; k = 5..8 search.

## 6. Files
verify/rerun_shell.py, verify/indep_D.py, verify/indep_strain_cluster.py; outputs verify/v01..v10_*.txt.
