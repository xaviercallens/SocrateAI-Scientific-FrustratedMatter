# P0_bridge verification

Verifier: independent Claude Code session (workflow verifier for track P0; did not produce any P0 file).
Date 2026-12-16. Read: AGENTS.md, prereg/P0_bridge.md (commit 93a1395), LOG.md, RESULT.md, docs/DICTIONARY.md,
FOUNDATIONS.md, and the exact statement and VERIFY notes of T5 (FO experiments/F13_conjectures/T3/RESULT.md section 1,
VERIFY.md section V3). Producer files were not edited. Compute: one process at a time, `ulimit -v 4000000; taskset -c
2,3 nice -n 19`, OMP/OPENBLAS threads = 1; total about 24 min CPU (of 120 allowed).

## Verdict: accept_with_notes

The hand proofs (dictionary (*), Lemma 1, Theorem T, Corollary T', Theorem W cases (i)-(iii), Theorem G) are correct as
written; I re-derived each step (section V1). All four producer runs reproduce (V2). An independent Arb implementation
(own enumeration, own tail bound, own exact minimum, no producer code imported) confirms the dictionary, the two-sided
bound, and, by a direct physical-energy sum that does not use the dictionary or Poisson at all, the direction of the
density slide (BCC at lower density, FCC at higher density, opposite to D1's wording). Seven planted faults all make the
independent check FAIL (V3). The notes (V5) are wording and bookkeeping, not errors.

## Claim-by-claim table

| id | claim | producer's proposed tier | verifier finding | tier I support (human gate decides) |
|---|---|---|---|---|
| P0-D | dictionary (*), lam = (rho/rho*)^(4/3), u_eff = (A2/A1) q^(3/2), constant A2 (q^(3/2) - 1); u = 1 curve | [C] + [B] at samples | derivation re-done by hand, correct; it01 reproduced (PASS, 6.83e-48, 39/39 controls); independent Arb check at 6 lattices x 3 potentials x 3 densities: every difference contains 0, worst relative bound 1.6e-93; 3 planted faults detected | [C] verified; [B] at sample points |
| P0-T | Theorem T: e^{-pi a m_a} < W <= e^{E(L)} e^{-pi a m_a}, a >= 1, lam a >= 1; Corollary T' (pointwise, uniform where E bounded) | [C], [B] at 900 points | proof correct (V1.2); it02 reproduced 900/900, control 339/675; independent 108/108 certified, 0 undecided; dropping the e^{pi N} factor (fault Esmall) breaks 108/108, flipping the sign of s_a breaks 58/108 | [C] verified; [B] at sample points |
| P0-W | weighted max-min uniquely at BCT(tau*(lam, s)) for every lam > 0, s real | [C] given T5 [B] + Gauss [L] | proof correct against T5's exact wording ("isometric to an arc lattice or strictly dominated by one"); needs N strictly increasing / N* strictly decreasing on [1, 2] (checked: derivatives (2+tau)^2 (2 tau - 2)/tau^2 > 0 and (tau+1)^2 (tau - 2)/tau^3 < 0 on (1, 2)). Cases (ii)-(iii) use the UNIQUENESS part of Gauss (see note 1). it03 reproduced: max excess 0 in 21 combos | [C] verified, conditional on T5 [B+C, FO accept_with_notes] and Gauss uniqueness [L] |
| P0-G | near-minimisers of W converge to BCT(tau*) as a -> infinity | [C] + W, inherits [B]; arc O(1/a) [X] | proof correct (positivity split s < 0 / s >= 0, Mahler applied to L_a or L_a*, continuity of F, subsequence argument); it04 reproduced to all printed digits | [C] verified (+ Mahler [L]); arc rate [X] only |
| P0-P | two-Gaussian potential, lattices only, T = 0, s2/s1 -> infinity: BCC for rho <= (27/32)^(1/4) rho* = 0.95843 rho*, FCC for rho >= (32/27)^(1/4) rho* = 1.04339 rho*, Bain slide in between | inherits [B] | thresholds recomputed; s = log(c0 lam^(3/4))/(pi alpha) -> 0 checked; direction confirmed independently at finite s2/s1 = 20 by direct physical sums (rho/rho* = 0.85: BCC; 1: BCT(7/5), nearest sample to m.c.c.; 1.15: FCC; each argmin certified strict among 5 arc samples) | limit statement verified, inherits the chain (T5, Gauss, Mahler); NOT a finite-a statement, NOT among non-lattices, NOT T > 0 |
| D1 correction | D1's "from FCC to BCC as the density increases" is reversed | reported, DICTIONARY not edited | confirmed: in the limit (Theorem W at s = 0, lam increasing in rho) and at a = 20 by direct sums; planted fault d1 (D1's direction as expectation) fails 2/3 | correction should be applied to docs/DICTIONARY.md after the human gate |

## V1. Hand re-derivations

V1.1 Dictionary. Lambda = rho^(-1/3) L, |x|^2 = rho^(-2/3)|y|^2, so e^{-|x|^2/s_i^2} = e^{-pi alpha_i |y|^2} with
alpha_1 = alpha = rho^(-2/3)/(pi s1^2), alpha_2 = beta = rho^(-2/3)/(pi s2^2). Poisson at covolume one,
theta_L(beta) = beta^(-3/2) theta_{L*}(1/beta), gives A2 (theta_L(beta) - 1) = A2 q^(3/2) (theta_{L*}(q) - 1) + A2 (q^(3/2) - 1),
q = 1/beta. lam = q/alpha = pi^2 s1^2 s2^2 rho^(4/3) = (rho/rho*)^(4/3) since rho*^(-4/3) = (pi s1 s2)^2. alpha/beta = a^2
gives alpha = a lam^(-1/2), q = a lam^(1/2). At lam = 1: u_eff = (A2/A1) a^(3/2) = u, A2/A1 = u a^(-3/2), which is
f_{a,u} with the constant u (1 - a^(-3/2)). All as in RESULT section 2.

V1.2 Theorem T. Lower bound: +-y pairs give W >= 2 e^{-pi a N} + 2 u e^{-pi lam a N*}, and
u e^{-pi lam a N*} = e^{-pi a (lam N* - s_a)}; strict because of the factor 2. Upper bound: Lemma 1 (termwise) with
t0 = 1 <= a and t0 = 1 <= lam a; each term <= K e^{pi max(N, N*)} e^{-pi a m_a}. Consistency: K >= 2 e^{-pi N} so
2 K e^{pi N} >= 4 > 1 (E > 0 automatically). Corollary T': |m_a - F| <= |s_a - s|; on {N >= c, N* >= c} the packing
count (1 + 2r/sqrt c)^3 bounds theta(1) - 1 and Hermite bounds N, N* by 2^(1/3), so E is bounded. Correct.

V1.3 Theorem W. On the arc F(tau) = min(N(tau), lam N*(tau) - s) with h strictly increasing, so tau* is the unique arc
maximiser in all three cases. (i) F(L) >= F* gives N(L) >= N(tau*) and (lam > 0) N*(L) >= N*(tau*); T5 gives an arc A
with N(A) >= N(L), N*(A) >= N*(L), one strict; strict monotonicity forces tau_A = tau*, then all four inequalities are
equalities, contradicting the strict one. (ii) tau* = 2: F* = 2^(1/3) forces N(L) >= 2^(1/3), and Gauss uniqueness
gives L = FCC. T5 alone would NOT suffice here (an L with N(L) = N(FCC), N*(L) < N*(FCC) is dominated by FCC without
contradiction), so uniqueness of the Gauss maximiser is genuinely used. (iii) symmetric via L*. h(1) < h(2) excludes the
overlap of (ii) and (iii). Thresholds at s = 0: (27/32)^(1/3) = 0.944941, (32/27)^(1/3) = 1.058267; in density
(power 3/4): 0.958433, 1.043387. Correct.

V1.4 Theorem G. Chain F(L_a) + |s_a - s| >= m_a(L_a) > Phi_a(L_a) >= Phi_a(L0) - o(1) >= F* - o(1) is valid
(W(L_a) <= e^{o(a)} W(L0)). Positivity: s < 0 gives F* > 0 (bound on N(L_a)); s >= 0 gives F* + s > 0 (bound on
N(L_a*)). Mahler + homeomorphism of duality + continuity of N, N* + uniqueness from W give convergence of the whole
sequence by the sub-subsequence argument. Correct.

V1.5 Direction. lam = (rho/rho*)^(4/3) increases with rho; tau*(lam, 0) increases with lam (h decreases in lam);
tau = 1 is BCC, tau = 2 is FCC. So increasing density moves BCC -> FCC. D1's wording is reversed.

## V2. Reproduction of the producer's decisive runs (outputs in scratch/vrf_it0*.txt, git-ignored)

| run | expected | obtained | CPU |
|---|---|---|---|
| it01_dictionary.py 1 10 | PASS, 6.83e-48, 0/39 controls failed | identical (only timing lines differ) | 571 s |
| it02_tropical_bounds.py 2 8 | 900/900, control 339/675, PASS | identical (one timing digit) | 5 s |
| it03_kill_search.py 3 10000 40 | max excess <= 1e-15, not triggered | identical: max excess +0.000e+00, not triggered | about 7.5 min |
| it04_bain_argmin.py | tau_a vs tau* table | identical to every printed digit | 84 s |

## V3. Independent implementation: verify/v01_independent.py (python-flint Arb, 320 bits, pure Python)

Own code throughout: exact rational Gram, exact minimum by the bound x_i^2 <= R (G^-1)_ii, own Sylvester-bisection
lower bound mu0 on lambda_min, and a DIFFERENT tail bound from the producer's (shell count 24 n^2 + 2 with a ratio
bound, instead of the producer's product of 1D sums). Lattices: BCC, BCT(7/5), BCT(3/2), FCC (N, N* checked against the
closed forms) and two non-arc rational lattices.
- Part A (dictionary): 3 potentials (s1, s2, A1, A2) x 3 densities (rho*, rho*/2, 3 rho*/2) x 6 lattices = 54
  identities, physical side summed with the physical widths: all contain 0, worst relative bound 1.6e-93.
- Part B (Theorem T): 6 lattices x a in {8, 20, 60} x lam in {0.9, 1, 1.1} x u in {0.1, 10} = 108 cases, all certified,
  none undecided.
- Part C (direction, no dictionary): direct physical sums at s2/s1 = 20, A2/A1 = (s1/s2)^(3/2), over 5 arc samples.
  Energy gaps (relative to the argmin): rho = 0.85 rho*: BCC lowest, FCC +4.7e-29; rho = rho*: BCT(7/5) lowest, BCC and
  FCC tied at +8.1e-33 (duality symmetry visible); rho = 1.15 rho*: FCC lowest, BCC +2.0e-29. All strict, certified.
Result: `VERDICT PASS` (verify/v01_output_none.txt), 46 s.

Planted faults (each must FAIL; outputs verify/v01_output_<fault>.txt):

| fault | what is wrong | result |
|---|---|---|
| lam23 | lam = r^(2/3) instead of r^(4/3) | FAIL 36/54 (exactly the 36 off-rho* identities; at rho* both agree, as they should) |
| uexp | u_eff = (A2/A1) q^(-3/2) | FAIL 54/54 |
| noconst | Poisson constant dropped | FAIL 54/54 |
| Esmall | E without the pi max(N, N*) term of Lemma 1 | FAIL 108/108 |
| signs | s_a -> -s_a | FAIL 58/108 |
| d1 | expect D1's direction (FCC low, BCC high density) | FAIL 2/3 (the rho* case is unchanged) |

## V4. Overclaim search

- Lattice vs all configurations: every theorem and P0-P say "lattices" / "lattice minimisers"; FOUNDATIONS and section
  6 keep C8 open. OK.
- T = 0 vs T > 0: stated in the header, P0-P and section 6. OK.
- Sampled vs continuum: the [B] checks are labelled "at sample points"; the continuum statements are [C]. OK.
- Conjecture used without saying so: none. T5 is a verified FO theorem (not a conjecture); Gauss and Mahler are
  labelled [L]. C4 and D1 are explicitly not claimed at finite a.
- Novelty: none claimed (RESULT section 6). AGENTS rule 7 respected.

## V5. Notes (must travel with the statements)

1. Gauss uniqueness. Theorem W (ii)-(iii) uses that FCC is the UNIQUE covolume-one lattice with N = 2^(1/3). The FO T5
   verifier recorded that T5 itself uses only the bound N <= N(FCC). Uniqueness is classical (Gauss 1831; e.g.
   Conway-Sloane, Cassels) and correctly marked [L], but it is an extra literature input of P0, not inherited from T5's
   verification; cite it explicitly with a reference in the paper text.
2. T5 carries FO's accept_with_notes (localisation audited on a 4% sample, not formalised, not peer reviewed). P0-W,
   P0-G and P0-P inherit that; "inherits [B]" should be read as "[C] + T5 [B+C, notes] + Gauss [L] + Mahler [L]".
3. Undisclosed prereg deviation (minor): prereg step 6 asked for "[X, B at one point]"; it04 is float only and no Arb
   point check of the arc argmin is reported. The O(1/a) arc rate is [X] only (as RESULT says), and a (tau_a - tau*)
   bounded up to a = 1280 is numerical evidence, not a proof.
4. P0-P's "slides continuously" is a statement about the limit object tau*(lam, 0) (continuous in lam), not about
   finite s2/s1. The amplitude rule A2/A1 = c0 (s1/s2)^(3/2) is sufficient but not necessary: any rule with
   log(u_eff)/alpha -> 0 (e.g. A2/A1 fixed) gives the same limit; the stated version is narrower, not an overclaim.
5. Physical intuition paragraph in RESULT section 1 ("narrow Gaussian in its low-density regime") is heuristic; the
   rigorous content is V1.5.
6. docs/DICTIONARY.md D1 (lines 31-33) must be corrected after the human gate: the direction, and also the analogy
   "two-scale analogue of the FCC -> BCC sequence of the Gaussian core model", which now has the opposite orientation in
   density. PROGRAMME.md lines 8 and 14 cite D1 without its direction (no change needed there).

Tier promotion is NOT done here (human gate).
