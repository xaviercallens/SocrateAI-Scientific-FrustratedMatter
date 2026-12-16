# P5_duality result: m.c.c. against every FCC/BCC coexistence along the whole self-dual curve; what this says about Torquato-Stillinger 2008
Producer report (Claude Code session, 2026-12-16), NOT verified. Prereg: ../../prereg/P5_duality.md (commit 84fd29b,
unchanged). Log: LOG.md (6 iterations of 12, well under 1 CPU minute of 120). Every tier below is PROPOSED; none is
accepted until an independent verifier re-runs section 7.

Setting: f_a(r^2) = e^{-pi a r^2} + a^{-3/2} e^{-pi r^2/a} (u = 1, the self-dual curve), density one (rho = rho* in
physical units, docs/DICTIONARY.md), T = 0. Energy per particle as in F12-H3 / F15-N (pair sum, no factor 1/2; sign and
ratio statements are unaffected). E_L(v) = 1/v - a^{-3/2} + m_L(v) for a lattice L of specific volume v.
Since f_{1/a} = a^{3/2} f_a [C], every statement for a also holds for 1/a. Coexistence ("env") = lower convex envelope
in v of the bulk energy curves, i.e. every finite mixture sum lambda_i E_{L_i}(v_i) with sum lambda_i v_i = 1
(interface energy neglected, which favours coexistence; this is TS 2008's Maxwell double-tangent construction).
a_c = F9-H2's crossing D(a_c) = 0, bracket [a_c_lo, a_c_hi] = [10.74452094275914230141521001577962643713392,
...400] (signs D(a_c_lo) < 0 < D(a_c_hi) re-certified here, it02). D(a) = E_FCC(1) - E_mcc(1) = E_BCC(1) - E_mcc(1).

## 1. What Torquato-Stillinger 2008 says [L, arXiv:0710.5315v3, read in full 2026-12-16]
The paper (PRL 100, 020602) has no numbered sections; page numbers are those of arXiv v3.
- p. 2 (before eq. (1)): U(r^N) = (1/N) sum_{i,j} v(r_ij) "is twice the total potential energy per particle [plus the
  self-energy v(0)]"; "A classical ground-state configuration is one that minimizes U(r^N)"; ensemble setting, disordered
  ground states allowed. After eq. (2): admissible = stable, radial, bounded, absolutely integrable.
- Eq. (3) (Lemma, Parseval) and Theorem 1, eqs. (4)-(6): duality relations between the lattice sums of v on Lambda and of
  v-tilde on the reciprocal lattice; (5), (6) are inequalities between ground-state energies of v and v-tilde.
- Theorem 2 (p. 4): in a density range where the ground states are a side-by-side coexistence of two structures with
  different Bravais parents, the inequalities (5), (6) are strict; proof by "the Maxwell double-tangent construction in
  the U - rho^{-1} plane". Note [16]: such ground states are not periodic.
- Conjecture (pp. 8-9), verbatim: "The Gaussian potential, exponential potential, the dual of the exponential potential,
  and any other admissible potential function that is completely monotonic (CM) in distance or squared distance share
  the same ground-state structures in R^d for 2 <= d <= 8 and d = 24, albeit not at the same densities. For any such
  potential function, the ground states are the Bravais lattices corresponding to the densest known sphere packings [21]
  for 0 <= rho <= rho_1 and the reciprocal Bravais lattices for rho_2 <= rho < infinity, where rho_1 and rho_2 are the
  density limits of phase coexistence of the low- and high-density phases, respectively. Whenever, the Bravais and
  reciprocal lattices are self-dual (d = 2, 4, 8 and 24) rho_1 = rho_2, otherwise rho_2 > rho_1 (which occurs for
  d = 3, 5, 6 and 7)."
- Scope: f_a is admissible and CM in squared distance (F12-H3 section 1, checked by its verifier); d = 3 is listed. In
  d = 3 the named states are FCC (rho <= rho_1), BCC (rho >= rho_2), FCC/BCC coexistence in between. For f_a itself, the
  duality relation (4) is the identity E_{L*}(1/v) + kappa = v (E_L(v) + kappa) of F12-H3 Lemma 0.
- Known: the Conjecture is false in d = 5 and 7 (Cohn-Kumar, arXiv:0811.1236, read in FO). d = 3 is not addressed there.

## 2. Statements and proposed tiers
**P5-curve (main).** For every a >= a_+ := a_c_hi + 1.23042854637103991e-13 (and every a <= 1/a_+), at density one,
E_mcc(1) is strictly below the energy of FCC, of BCC and of every FCC/BCC coexistence of mean density one; moreover
E_mcc(1) lies on the lower convex envelope of the three curves FCC, BCC, m.c.c. (so m.c.c. at density one does not lower its
energy by splitting into FCC, BCC or m.c.c. at other densities). Certified margin env_FB(1) - E_mcc(1) >= eta(a) =
D(a) - max_L beta_L(a)^2 (1 + 1e-6)/4 > 0, with beta_L = m_L'(1) + m_mcc(1)/2. Values: eta/D = 1 - O(1e-11) for
a >= 11 (it01); at a = 16 the T7 numbers are reproduced (1.4391083936549192946e-26).
Proposed tier: [C + B] (lemma [C], section 3; Arb cover of [a_c_hi + 2e-6, 20], near-window bound, tail lemma for a >= 20).
Metric (prereg): a_+ - a_c <= 1.2304285463710399e-13 + 8e-41 (target <= 1e-6; baseline T7: the single point a = 16).
This extends T7 from a = 16 to every a >= a_+ and every a <= 1/a_+. The whole interval (1/a_+, a_+) is NOT covered (it contains (1/a_c, a_c), where FCC and BCC beat m.c.c., T3).

**P5-window.** For every a in [a_c_lo, a_-] with a_- := a_c_hi + 1.2304273e-13, the half/half coexistence of FCC at
v = 1 - s and BCC at v = 1 + s, s = 3.13964998553513351e-16 (exact rational), has strictly lower energy than m.c.c. at
density one. Hence the FCC/BCC-coexistence threshold a_TS (where E_mcc(1) = env_FB(1)) lies in (a_-, a_+^FB) with
a_+^FB = a_c_hi + 1.23042854637099858e-13 (relative bracket width 1.0e-6, set by delta), NOT at a_c.
Consequence [C sketch for the realisation of the coexistence as configurations (weakest link); the bulk Maxwell inequality is [B]; uses T2 and inherits its B* part]: for a in (a_c, a_-], m.c.c. is the unique lattice ground state at density one (T2) but it
is NOT a ground state among all configurations: an FCC/BCC coexistence is lower. On this window the states named by
TS 2008 beat m.c.c. The physical size is nil (window 1.2e-13 in a, energy gain < 1e-31); the point is that the lattice
threshold a_c is not the right threshold for the TS comparison.
Proposed tier: [B] (certified monotonicity g' > 0 on one ball plus g(a_-) < 0, it03) + [C] (realisation of the chord as
a two-domain configuration in the thermodynamic limit: interface energy per particle -> 0 because f_a is integrable with
Gaussian decay; sketch only, standard).

**P5-sep [C].** For any finite mixture of periodic configurations (any k, any cells) with mean specific volume 1,
sum_i lambda_i E_i <= E_mcc(1) implies sum_i lambda_i (v_i - 1)^2/v_i <= m_mcc(1) (7.13e-26 at a = 16).
Proof: for any periodic configuration at volume v, E = 1/v - a^{-3/2} + m with m >= 0 (F15-N section 2, both sums
non-negative because f-hat > 0), and 1/v = 2 - v + (v - 1)^2/v; average with sum lambda_i v_i = 1. So any phase
separation that could beat m.c.c. must keep essentially all its mass within about sqrt(m_mcc) ~ 3e-13 of density one.

**P5-nonlat.** At a = 16, 24, 40 the certified best non-lattice configurations found by FO F15-N (re-certified here with
the copied FO certifier, identical digits) are above m.c.c. AND above FCC = BCC at density one, hence above every
FCC/BCC coexistence: E_X - E_FCC(1) = 1.32e-26 (k = 4) and 2.09e-26 (k = 2) at a = 16, 4.59e-39 at 24, 2.32e-64 at 40;
gap_X/D = 1.92, 2.45, 2.27, 4.64. Order at a = 16: m.c.c. < FCC/BCC coexistence (Maxwell gain 2.36e-48, negligible)
< FCC = BCC < best non-lattice found. Proposed tier: [B] at these 4 single configurations; the search behind them is [X]
(weak for k >= 5, F15-N). From P2 (proposed tiers, verified accept_with_notes): at a = 16 m.c.c. is a strict local
minimum against periodic perturbations of every supercell [C + B]; cluster configurations with every particle closer
than delta_c (1.15195, 1.17033, 1.18504 at a = 16, 24, 40, reproduced in it05) are above m.c.c. [C + B].

**Kill.** K1 (a non-lattice configuration certified below m.c.c.): NOT fired. K2 (a = 16 margin not positive): NOT fired.
Remark on K1 as worded in PROGRAMME.md: a configuration below m.c.c. would also be below the TS-named states wherever
P5-curve holds, so K1 would remove m.c.c. as the witness but would not by itself make the TS-named states ground states.

**Planted controls (it06): 6 of 6 fail as required.** c1 the cover below a_c certifies nothing; c2 at a_c_hi + 1e-14 the
lattice-only test (D > 0) passes but eta < 0 and the chord is below m.c.c. (shows the beta term is necessary); c3 m.c.c.
replaced by FCC gives eta = -2.36e-48; c4 delta = 1e-14 breaks the far-region conditions; c5 the tail lemma at A1 = 12
gives h = -0.573; c6 the convexity test at a = 0.5 fails. Consistency: chord >= eta_FB at a = 11, 16, 24.

## 3. Proof of P5-curve [C], with certified inputs [B]
Tangent-line lemma (F12-H3 Lemma 1 with the tangent of E_mcc at v = 1). m_mcc'(1) = -m_mcc(1)/2 by isoduality (checked
against the F12-H3 derivative formula, it01). Put t = v - 1, l(v) = E_mcc(1) + E_mcc'(1) t. Then exactly
E_L(v) - l(v) = t^2/v + m_L(v) - m_mcc(1) + (m_mcc(1)/2) t.
(a) Near region |t| <= delta = 1e-6: m_L is convex on (0, 2] for L in {FCC, BCC, mcc} when
pi a N(L*) 2^{-2/3} >= 9/2 (F12-H3 Lemma 2; N(L*) >= N_BCC = 1.1906), true for a >= 10. So
E_L - l >= t^2/(1 + delta) + beta_L t + D(a) >= D(a) - beta_L^2 (1 + delta)/4 for L = FCC, BCC, and >= 0 for L = mcc
(beta_mcc = 0).
(b) Far region |t| >= delta: m_L >= 0 and sigma = m_mcc(1)/2 > 0 give E_L - l >= min(delta^2/(1+delta), delta(delta - sigma))
- m_mcc(1), and this exceeds eta(a) whenever delta^2/(1+delta) > m_mcc(1) + S(a) (checked on every box; S, m_mcc are
decreasing in a, so the check at A1 covers a >= A1).
(c) Any mixture with mean volume 1 lies above the affine l at v = 1: env_{FCC,BCC,mcc}(1) >= l(1) = E_mcc(1) (attained),
and for FCC/BCC-only mixtures env_FB(1) >= E_mcc(1) + eta(a).
Range of a, [B]:
- [a_+, a_c_hi + 2e-13]: D(a) >= D(a_c_hi) + D'_min(J1) (a - a_c_hi) (mean value; D(a_c_hi) > 0 certified), D' in
  [8.01136476e-19 +- 4.2e-28] and max beta^2 <= 3.942960813e-31 on J1 = [a_c_lo, a_c_hi + 2e-13]; margin at a_+ >= 9.86e-41.
- [a_c_hi + 2e-13, a_c_hi + 2e-6]: same bound with J2, margin >= 6.15e-32.
- [a_c_hi + 2e-6, 20]: 153 Arb boxes, D enclosed by the mean-value form, 0 undecided (it04).
- [20, infinity): tail lemma (it04 docstring) [C]: R_m(a) = (theta_mcc(a) - 1) e^{pi a N_mcc} and
  K(a) = e^{pi a N_BCC}[(2/3)(|theta_FCC'| + |theta_BCC'|) + (theta_FCC - 1 + theta_BCC - 1 + theta_mcc - 1)/a] are decreasing
  (all norms >= N_BCC); D(a) >= e^{-pi a N_BCC}(8 - 2 R_m(20) e^{-pi a (N_mcc - N_BCC)}), |beta_L| <= a K(20) e^{-pi a N_BCC};
  so eta(a) >= e^{-pi a N_BCC} h(a) with h increasing; [B] h(20) = 2.346 > 0 (R_m(20) = 8.000008925, K(20) = 20.902).
Dependence: arbtheta.py (copied unchanged from FO F12-H3; tail bounds rigorous per the F12-H3 verifier); the a_c bracket
is F9-H2's, but only its two endpoint signs are used and they are re-certified here.

## 4. Decision on Torquato-Stillinger 2008 for f_a, with explicit hypotheses
Hypotheses. (R1) "Ground state" is read as in TS p. 2: a configuration minimising U, i.e. minimal energy per particle in
the thermodynamic limit over ALL configurations; coexistence states are compared through the Maxwell construction
(Theorem 2), interface energy neglected. (R2) In d = 3 "the Bravais lattice of the densest known sphere packing" is FCC
and its reciprocal is BCC. (R3) f_a is admissible and CM in r^2 (F12-H3, verified).
What CAN be said (under R1-R3):
1. [C + B] For every a >= a_+ and every a <= 1/a_+, at density one (rho* in physical units), every state the Conjecture
   can name at that density (FCC, BCC, or an FCC/BCC coexistence, for any choice of rho_1 < rho_2) has energy per particle
   strictly above the m.c.c. lattice. So none of them is a ground state of f_a there. This comparison does not use C8:
   it compares the TS candidates with one explicit configuration.
2. [C + B] F12-H3 Theorem 3 (a = 16; FO, verified): already among FCC and BCC alone, no choice of rho_1 < rho_2 fits the
   order of the two lattices (re-entrance FCC/BCC/FCC/BCC in density). That is a second, independent mismatch.
3. [B] On (a_c, a_TS), a window of length 1.23e-13 just above a_c, the TS-named coexistence is lower than m.c.c.; nothing
   in this track contradicts the Conjecture there, and nothing confirms it (other configurations are not excluded).
4. For a < a_c (and a > 1/a_c) FCC or BCC is below m.c.c. at density one (T3); the lattice-level picture at density one
   is consistent with the Conjecture there ([X], P1-N for a = 3, 6, 10). Nothing is certified about all configurations.
What CANNOT be said:
- What the ground state of f_a is, at any a and any density: C8 is open; m.c.c. is only a strict LOCAL minimum against
  periodic perturbations at a = 16 (P2), the non-lattice search is [X] and weak for k >= 5, non-periodic configurations
  are untested, and phase separation into nearby-density non-m.c.c. phases is only constrained by P5-sep.
- Anything at T > 0, at u != 1, at densities other than one (except T7's interval at a = 16), or about a real material.
Wording. Following FOUNDATIONS T7 and the instruction for this track, this report does NOT call item 1 a counterexample
to TS 2008, because the ground state itself is not known. Open point for the human gate (not decided by the producer):
item 1 is a statement about the Conjecture's own candidates and does not logically depend on C8 (the F12-H3 verifier,
note 2, made the same observation); whether it may be described as disproving the d = 3 Conjecture for this potential is
a wording decision for the owner and a verifier, not for this producer.

## 5. Metric
a_+ - a_c <= 1.2304285463710399e-13 (+ 8e-41 from the bracket) [target <= 1e-6: met; baseline T7: one point a = 16].
Secondary: bracket of a_TS of relative width 1.0e-6 (absolute 1.25e-19); planted controls 6/6 fail as required.

## 6. What is NOT shown (limits)
- Not that m.c.c. is the ground state anywhere (C8 open). The comparison is with FCC, BCC, m.c.c. at other densities and
  their mixtures, plus 4 certified non-lattice configurations and P2's local and cluster statements.
- Other BCT lattices (the Bain family, which win at v != 1, F12-H3 Observation 4) and general lattices at v != 1 are
  NOT included in the envelope: a mixture of such phases near density one is constrained only by P5-sep. Closing this
  needs a uniform-in-L lower bound of m_L(v) for v near 1 (follow-up).
- Only density one on the curve (except a = 16, T7 Theorem 2). Uniqueness of a_TS in (a_-, a_+) is not shown.
- The realisation of a chord by an actual configuration (P5-window) is a [C] sketch (interface energy per particle -> 0).
- delta = 1e-6 limits the bracket's relative width to 1e-6; a smaller delta would sharpen it (not needed).
- T = 0 only (rule 5). No novelty claim (docs/LITERATURE.md); the TS reading is [L] by this producer, and the scope
  check is the F12-H3 one.

## 7. Commands a verifier must re-run (from this directory; one at a time)
Prefix: `ulimit -v 4000000; OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset -c 2,3 nice -n 19`;
ARB=/mnt/data/xdev-cache/venv-arb/bin/python. Each run takes seconds.
1. `$ARB -I it01_points.py` -> it01_output.txt (T7 control at a = 16, sample margins)
2. `$ARB -I it03_bracket.py` -> it03_output.txt (a_+, a_-, bracket; it02_near_ac.py is the looser first version)
3. `$ARB -I it04_cover.py 20` -> it04_output.txt (cover of [a_c_hi + 2e-6, 20], tail lemma)
4. for each of "16 k4_a16.0" "16 k2_a16.0" "24 k2_a24.0" "40 k2_a40.0": `$ARB -I run_cert.py <a> refined/<name>.json`
   -> it05_cert_output.txt; then `$ARB -I it05_compare.py` -> it05_output.txt
5. `$ARB -I it06_controls.py` -> it06_output.txt (6 controls must print certified=False / False)
Suggested independent checks (not done by the producer): re-derive the tangent-line identity and the far-region bounds
of section 3 by hand; an independent mpmath evaluation of D', beta^2 and the chord near a_c (precision >= 60 digits,
values ~1e-31 on a background ~1e-17); check the monotonicity claims of the tail lemma; re-read the TS 2008 quotes;
re-check the sha256 of the files in from_FO/ against FO.

Wording corrected on 16 December 2026 after VERIFY.md (statements narrowed, nothing recomputed). "Above the whole envelope" for the non-lattice configurations holds at mean density one, for the 4 configurations tested.
