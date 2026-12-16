# P5_duality verification (independent verifier, 2026-12-16)
Verifier: Claude Code session, workflow track P5 verifier. I did not produce P5. I read AGENTS.md, prereg/P5_duality.md
(commit 84fd29b, unchanged since), LOG.md, RESULT.md, every producer script, from_FO/arbtheta.py and from_FO/cert_config.py.
I did not edit any producer file. My own code is in verify/; its outputs are verify/out_*.txt, and my re-runs of the
producer's commands are verify/rerun_*.txt.
Every run used `ulimit -v 4000000; OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset -c 2,3 nice -n 19`, one process at
a time, in the foreground, with Python -I. Total CPU was about 13 minutes.

**Verdict: accept_with_notes.** The mathematics and the certificates hold up. I re-derived every hand proof. All 5
decisive producer runs reproduce bit for bit. An independent Arb implementation reproduces the a = 16 control, the a_c
signs, the near-a_c margins, the chord, the cover of [a_c_hi + 2e-6, 20] and the tail constants. The independent exact
Maxwell threshold falls inside the producer's bracket. Planted faults are detected.
The notes below are mostly about wording and tier labels. Two of them (N1, N2) should be fixed before any text enters
a paper. I propose no tier change: all tiers stay proposed, and promotion is the human gate's decision.

## 1. Re-runs of the producer's decisive computations
| # | command (from experiments/P5_duality) | result |
|---|---|---|
| 1 | `it01_points.py` | output identical to it01_output.txt (except the timing line). T7 control 1.4391083936549192946e-26 reproduced |
| 2 | `it03_bracket.py` | identical. a_+ = a_c_hi + 1.23042854637103991e-13; margins 9.8574e-41 and 6.1464e-32 > 0; g' > 0; g(a_-) = -1.1672338e-39 |
| 3 | `it04_cover.py 20` | identical. 153 boxes, 0 undecided; h(20) = 2.346096634 > 0 |
| 4 | `run_cert.py` x 4, then `it05_compare.py` | the JSON lines match it05_cert_output.txt and the comparison matches it05_output.txt, both identical |
| 5 | `it06_controls.py` | identical: 6/6 MUST-FAIL lines fail, 3/3 consistency lines pass |
The sha256 of from_FO/arbtheta.py, h3lib.py and cert_config.py match the FO originals (F12_tropical/H3 and F15_night/N).

## 2. Independent re-implementation (verify/)
`verify/vlib.py` shares no code with p5lib or arbtheta. It computes theta functions by direct enumeration of integer
coefficient vectors |n|_inf <= M for a Gram matrix. The tail bound is explicit and rigorous: G - 0.2 I is certified
positive definite by Sylvester minors, and the 1-D theta bounds give T^3 - P^3 <= 3 T^2 (T - P). Duals are taken as
G^{-1}. FCC* = BCC and mcc isoduality are never assumed; they are checked.
FCC uses the D3 basis, BCC the basis (1,0,0),(0,1,0),(1/2,1/2,1/2), and mcc a body-centred tetragonal basis with
c/a = 2^{1/4}. m_mcc'(1) is computed from its own formula, not set to -m_mcc/2.

`v01_core.py` (67 s), all PASS:
- Poisson identity theta_G(s) = s^{-3/2} theta_{G^-1}(1/s) holds for FCC, BCC and mcc at s = 0.7, 1, 1.4, to within
  8e-54 (the tail radius).
- theta_{FCC*} = theta_BCC to 2e-133. mcc is isodual to 8e-134. m_mcc'(1) = -m_mcc(1)/2 to 6e-141.
- The energy computed by direct summation of f_a with no Poisson step equals 1 - a^{-3/2} + m_L(1) at a = 16, to within
  1e-40, for FCC and mcc. This confirms the producer's energy formula and normalisation independently.
- At a = 16: D = 1.4391083936549192946e-26 and m_FCC(1) = m_BCC(1). This is T7.
- D(a_c_lo) = -2.99e-59 < 0 < D(a_c_hi) = 3.42e-59.
- On J1 = [a_c_lo, a_c_hi + 2e-13]: D' = 8.01136476e-19 and max beta^2 <= 3.94296081267e-31.
  The certified lower bound at the producer's a_+ is 9.8467e-41 > 0 with my enclosures (producer: 9.8574e-41).
  It is 9.8574e-41 for the FCC/BCC form at a_+^FB, and 6.1463e-32 on the rest of J2.
- The chord with the producer's s gives g(a_-) = -1.1672338e-39, the same digits as the producer, and g' in
  [8.0113648e-19 +/- 4e-27] > 0 on [a_c_lo, a_-].
- Soundness check: the certified lower bound never exceeds an explicit chord (an upper bound) at a_c_hi + 1e-14 or at
  a_-. At a_c_hi + 1e-14 the two agree to 5 digits (-9.0563e-32), so the tangent-line bound is sharp there.
- Exact Maxwell (common-tangent / Legendre) threshold [X]: a_TS = a_c_hi + 1.23042731457e-13. It is inside the
  producer's bracket: 1.46e-21 above a_- and 1.23e-19 below a_+^FB. The quadratic coefficients of both curves are
  1 + 1e-14.
  So the window is real and its location is confirmed independently. a_- sits very close to a_TS only because the
  producer floors w to 1e-20 steps; this is legitimate.

`v02_cover.py 2e-6 20` (120 s): my own adaptive cover of [a_c_hi + 2e-6, 20] gives 150 boxes certified, 0 undecided.
Each box checks the mean-value D bound, the beta^2 bound, the far-region inequalities and convexity, using a certified
minimal dual norm nu = 1.19055 = N_BCC from the enumeration. The tail constants at A1 = 20 are R_m = 8.000008925,
K = 20.90206765 and h = 2.346096634 > 0, all identical to the producer's. Point checks of eta > 0 at
a = 20, 25, 30, 50, 80, 120 and 200 pass.

## 3. Planted faults (each must make some check fail)
| fault | where | detected by |
|---|---|---|
| beta term dropped (lattice-only test) | v01 `drop_beta` | "lower <= chord": a certified lower bound of +8.0e-33 against a chord of -9.06e-32 at a_c_hi + 1e-14 |
| mcc axial ratio C off by 1e-9 | v01 `bad_mcc` | isoduality, m_mcc'(1), a=16 control, a_c signs, margin, a_TS (6 checks) |
| Poisson dual term with the wrong sign | v01 `dual_sign` | direct-space energy, m_mcc'(1), control, a_c signs, margin, chord, a_TS (8 checks) |
| a_- moved up by 1e-20 (past a_TS) | v01 `shift_aminus` | chord g(a_-) = +6.8e-39 > 0, and a_TS falls outside the bracket |
| cover started inside the window (a_c_hi + 1e-14) | v02 `1e-14 12 300` | 0 boxes certified (111 undecided, 79 open) |
| tail lemma at A1 = 12 | v02 same run | h(12) = -0.5732 < 0 |
The `bad_mcc`, `dual_sign` and `shift_aminus` outputs were produced before the "lower <= chord" check was added; the
`none` and `drop_beta` outputs are with it. The verifier's first clean run failed its own Poisson tolerance (1e-60
against a rigorous tail radius of 8e-54). This was a tolerance chosen too tight, not a mismatch. It was relaxed to
1e-45 and is recorded here.

## 4. Hand proofs re-derived
- **Energy model.** Poisson with the transform of a^{-3/2} e^{-pi r^2/a}, which is e^{-pi a k^2}, gives
  E_L(v) = 1/v - a^{-3/2} + m_L(v), with m_L as stated. Verified by hand and checked numerically above.
  f_{1/a} = a^{3/2} f_a, so a <-> 1/a holds at the same configuration and density. OK.
- **Tangent-line identity.** E_L(v) - l(v) = t^2/v + m_L(v) - m_mcc(1) + (m_mcc(1)/2) t, using
  1/v - 1 + t = t^2/v and m_mcc'(1) = -(theta_mcc - 1). The m_L'(1) formula follows from differentiating the m_L
  formula. OK.
- **Convexity.** Each term v^{-1} e^{-c v^{-2/3}} has second derivative (2/9) v^{-3} e^{-w} (2w - 9)(w - 1), with
  w = c v^{-2/3}. It is positive when w >= 9/2. The direct-space terms e^{-c v^{2/3}} are always convex. So the
  condition pi a N(L*) vmax^{-2/3} >= 9/2 is correct. OK.
- **Near region.** Minimising t^2/(1+delta) + beta t gives -beta^2 (1+delta)/4. OK.
- **Far region.** For t >= delta: t^2/(1+t) is increasing and sigma t >= 0. For t <= -delta: t^2/v >= t^2 and
  |t|(|t| - sigma) is increasing once |t| > sigma. Requiring both bounds minus c to exceed S >= D >= eta is
  sufficient. OK.
- **Averaging.** For mixtures with sum lambda_i v_i = 1, averaging E_L(v_i) >= l(v_i) + eta gives the claim.
  Phases of mcc satisfy E_mcc >= l, so E_mcc(1) is on the FCC/BCC/mcc envelope. OK.
- **Near-a_c mean value.** D' > 0 on J1 and J2 is certified, so D(a) >= D(a_c_hi) + D'_min (a - a_c_hi) on each ball.
  The bound is increasing in a, so checking it at a_+ (or at a_c_hi + 2e-13 for J2) is enough. The chord step uses
  g' > 0 on one ball and g(a_-) < 0. OK.
- **Tail lemma.** theta_B - 1 >= 8 e^{-pi a N_B} and theta_F - 1 >= 0 give the D bound.
  |beta_L| <= (2/3) a (|theta_F'| + |theta_B'|) + (theta_F - 1 + theta_B - 1 + theta_M - 1) = a K(a) e^{-pi a N_B}.
  R_m and K are decreasing because every vector norm is >= N_B (certified: N_B is the smallest of the three minimal
  norms). h is increasing for a > 2/(pi N_B). The far and convexity conditions are monotone in a. OK.
- **P5-sep.** E >= 1/v - a^{-3/2} for any periodic configuration: the direct part is >= 0, and the Fourier part
  contributes its k = 0 term 1/v plus non-negative terms. Then use 1/v = 2 - v + (v - 1)^2/v and average. OK.
- **Why the window exists** (a robust explanation that confirms H-window). FCC and BCC have equal energy at v = 1 with
  slopes differing by 2b != 0. Their common tangent therefore lies b^2/4 (curvature ~1) below the crossing.
  At a_c, D = 0 < b^2/4.
- **TS 2008 quotes.** I re-read the full text of arXiv:0710.5315v3 independently. The definition of U and of a ground
  state, Theorem 1 (eqs. (4)-(6)), Theorem 2 (Maxwell double tangent), note [16] and the Conjecture are quoted
  verbatim and correctly.
  One remark: the Conjecture names the lattices for rho <= rho_1 and rho >= rho_2, and calls rho_1, rho_2 "the density
  limits of phase coexistence". Reading the gap as FCC/BCC coexistence (R2 plus the implicit coexistence reading) is
  the natural reading, but it is a reading. RESULT states it as hypothesis R1/R2, which is adequate.

## 5. Claim-by-claim table
| claim | producer tier | verifier finding | verifier view of tier (proposal only) |
|---|---|---|---|
| P5-curve: for a >= a_+ (and a <= 1/a_+), at density one, m.c.c. < FCC, BCC and every FCC/BCC coexistence; m.c.c. lies on the FCC/BCC/m.c.c. envelope | [C+B] | proofs re-derived; all certificates reproduced and independently recomputed (cover, near-a_c, tail) | [C+B] supported. Wording N2 |
| a_+ - a_c <= 1.2304285e-13 (metric) | [B] | reproduced; independent margin 9.85e-41 > 0 | supported |
| P5-window: a coexistence beats m.c.c. on [a_c_lo, a_c_hi + 1.2304273e-13] | [B] | g' > 0 and g(a_-) < 0 reproduced independently; exact a_TS is inside the bracket | [B] supported, as a statement about the idealised Maxwell mixture (bulk energies, no interface) |
| ...hence on (a_c, a_-] the T2 lattice ground state is not a ground state among all configurations | "[C+B, uses T2]" + [C sketch] | logically right, but this conclusion needs the chord to be realised as configurations | weakest link is the [C sketch], so the consequence is [C sketch]; it also inherits T2's B* part. See N1 |
| bracket a_- < a_TS < a_+^FB, relative width 1e-6 | [B] | confirmed; a_TS = a_c_hi + 1.23042731457e-13 [X] | supported |
| P5-sep | [C] | proof re-derived; correct for finite mixtures of periodic phases with interfaces neglected | [C] supported |
| P5-nonlat: 4 F15-N configurations re-certified; each lies above FCC = BCC at density one | [B] at 4 points; search [X] | bit-identical re-run; gap_X - D > 0 rigorously | [B] at those 4 configurations. "Above the whole envelope" means at mean density one only (N4) |
| TS 2008 reading | [L] | quotes checked against the full arXiv v3 text | [L] supported |
| TS decision (item 1) under R1-R3, no counterexample claimed | [C+B] | correct under R1-R3; it does not use C8; it correctly avoids the word "counterexample" | supported; the wording decision is left to the human gate |
| Kill K1, K2 not fired | - | confirmed | - |
| planted controls 6/6 | - | reproduced; only c1 and c2 exercise the certificate logic (N5); my 6 faults are detected | - |

## 6. Notes
- **N1 (tier label).** RESULT section 2 labels the P5-window consequence "[C + B, uses T2]". The statement "m.c.c. is
  not a ground state among all configurations on (a_c, a_-]" needs a real configuration below m.c.c. That rests on the
  [C sketch]: the interface energy per particle tends to 0.
  The rule is that a statement inherits its weakest tier, so the consequence is [C sketch]. The [B] part is the bulk
  inequality only. The "lattice ground state" half inherits T2, which has a B* part on (a_c, 10.79296875].
  Also, with a gain below 1e-38 per particle, the realisation needs astronomically large domains.
  It is a mathematical, not a physical, statement. RESULT already says the physical size is nil.
- **N2 (wording overclaim).** RESULT section 2 says "This extends T7 from a = 16 to the whole self-dual curve except a
  window of length 1.23e-13 above a_c." That is false as written. The excluded set is the whole interval
  (1/a_+, a_+), which contains (1/a_c, a_c), where FCC/BCC beat m.c.c. (T3). It should read: "to every a >= a_+ and
  every a <= 1/a_+". The formal statement P5-curve is worded correctly; only this summary sentence is wrong.
- **N3 (scope, already stated by the producer).** "Every coexistence" means FCC and BCC phases only, at any densities
  and in any number. Bain-family BCT and other lattices at v != 1 are not in the envelope. Non-lattice phases are
  constrained only by P5-sep. All statements are at T = 0, at u = 1, and at density one (except T7's a = 16 interval).
  None of them says what the ground state of f_a is, because C8 is open. RESULT section 6 says all this correctly.
- **N4.** For P5-nonlat, "above the whole envelope" holds at mean density one only, for these 4 single configurations.
  The search behind them is [X] and weak for k >= 5.
- **N5 (controls).** Producer controls c3-c6 evaluate conditions at wrong parameters. They are not mutations of the
  certificate code. Only c1 and c2 test the pipeline's ability to fail. My planted faults (section 3) cover the gap,
  including mutations of the lattice data and of the Poisson formula.
- **N6 (inherited, FO code).** In from_FO/cert_config.py, `shells()` sums 2000 shells and does not bound the remainder
  beyond R2 + 2000. That remainder is below e^{-pi a 2000}, so it is negligible, but strictly it is not enclosed.
  This is pre-existing FO code that was already verified there. A one-line geometric bound would close it.
- **N7.** The P5-curve threshold a_+ uses the mcc-tangent form. The FCC/BCC form gives a_+^FB, smaller by 4e-27. Both
  were reproduced. The metric target (<= 1e-6) is met by 7 orders of magnitude.
- **N8.** For P5-curve, the TS decision item 1 "does not use C8" is correct: it compares the Conjecture's own candidates
  with one explicit configuration.
  Whether this may be described as disproving the d = 3 Conjecture for f_a depends on reading R1 (ground state =
  minimiser over all configurations at fixed density). Under R1 the logic is sound: a configuration with lower energy
  than every named candidate means no named candidate is a ground state at that density.
  I agree that the wording decision belongs to the human gate.

## 7. Verifier commands (from experiments/P5_duality)
`$ARB -I verify/v01_core.py [none|drop_beta|bad_mcc|dual_sign|shift_aminus]`, then `$ARB -I verify/v02_cover.py 2e-6 20`
and `$ARB -I verify/v02_cover.py 1e-14 12 300` (the planted-fault run). Use the prefix above.

result: accept_with_notes. The certificates are reproduced and independently confirmed, and the bracket is confirmed by
an exact Maxwell computation. Fix the tier label of the window consequence (N1) and the "whole self-dual curve"
sentence (N2). Tiers stay proposed.
