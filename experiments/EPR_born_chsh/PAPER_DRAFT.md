# Symplectic Contraction, Complementarity Circles, and Self-Testing Rigidity of Frustrated Bell Inequalities in Discrete Born Geometry

**Working Manuscript — Track `experiments/EPR_born_chsh` (`SocrateAI-Scientific-FrustratedMatter`)**
**Date**: 28 December 2026
**Epistemological Status**: Every mathematical theorem below is mechanized in Lean 4 (`v4.26.0` + Mathlib `v4.26.0`, **0 `sorry`**, standard axioms only: `propext`, `Classical.choice`, `Quot.sound`, **46/46 fail-closed mutants killed**) and cross-checked by 256-bit Arb ball arithmetic (`flint3-sys`) and stdlib Python. Under project governance (`AGENTS.md` Rule 4, `H-TIER`), `FrustratedCycle.lean` and `FrustratedCycleReal.lean` have passed independent cross-model V2 verification; all `Born*` Lean modules and the Arb checker carry **proposed tier `[A]` / `[B]`** pending independent cross-model V2 replay (`tools/verify_all.sh`). Physical interpretations linking Born geometry to EPR/T-duality remain explicitly classified as **modeling hypotheses (Tier `[C]`)**.

---

## Abstract

We present a self-contained, modular Lean 4 + Mathlib formalization (**14 modules, 170+ theorems, 0 `sorry`**) and 256-bit Arb ball-arithmetic verification suite investigating how the **symplectic 2-form $\omega$** of discrete Born geometry $(I, J, K;\, \eta, \omega, H)$ constrains frustrated bipartite Bell inequalities and quantum correlation boundaries. While the neutral $O(2,2)$ pairing $\eta(u, v) = H(u, Jv)$ on Lagrangian slices ($\omega = 0$) reproduces known Euclidean/quantum optima — unweighted CHSH ($2\sqrt{2}$), Lovász $\vartheta(Ci_8[1,4]) = 2 + \sqrt{2}$, the Lawson–Linden–Popescu weighted 4-cycle series-resistance criterion ($1/w \ge \sum 1/w_j$), the Tsirelson–Landau–Masanes (TLM) `(2,2,2)` boundary, and the Woodhead–Acín–Pironio asymmetric CHSH bound $2\sqrt{1+\beta^2}$ — we prove four genuinely symplectic structural theorems whenever $\omega$ is active:

1. **Symplectic-floor elevation of frustration thresholds** (`BornCHSH`, `BornSixCycle`, `BornDFTBridge`): imposing $|\omega(u_0, Jv_j)| \ge \delta > 0$ strictly lowers the weighted 4-cycle at its critical threshold $w = 1/3$ by $S_{(1,1,1,1/3)} \le 8/3 - \delta^4/6$ (and the 6-cycle at $w = 1/5$ by $24/5 - \delta^4/10$), with explicit rational non-vacuity witnesses ($\delta = 3/5$) and dynamical activation via $O(2,2)$ $B$-field shear (`bShear 1`).
2. **Singularity of the $\Phi = \pi$ frustration threshold & dimensional collapse** (`BornCHSH_Phi`, `BornCyclesPhi`): under symplectic holonomy $\Phi \in (0, \pi)$, the $U(1)$ sector beats every classical sign assignment for all positive weights on every $(N+1)$-cycle ($N \ge 1$), proving that the series-resistance threshold is singular at $\Phi = \pi$ ($\sin \pi = 0$), while the full 4D Born optimum collapses identically to $d = 1$ ($S_w^B(\Phi) = S_w^{U(1)}(\Phi)$).
3. **Born–Hermitian / Symplectic TLM boundary** (`BornTLM`): orthogonal projection off the complex line $\operatorname{span}\{u_i, I u_i\}$ yields the global symplectic tightening
   $$|(c_{00}c_{01} + \omega_{00}\omega_{01}) - (c_{10}c_{11} + \omega_{10}\omega_{11})| \le \sqrt{(1 - c_{00}^2 - \omega_{00}^2)(1 - c_{01}^2 - \omega_{01}^2)} + \sqrt{(1 - c_{10}^2 - \omega_{10}^2)(1 - c_{11}^2 - \omega_{11}^2)},$$
   which reduces identically to real TLM on Lagrangian slices ($\omega = 0$) and strictly contracts the correlation boundary whenever $\omega \ne 0$.
4. **Universal Born–Symplectic Complementarity Lifting & Self-Testing Rigidity** (`BornRigidity`, `BornUniversalLift`): the algebraic $SO(2) \cong U(1)$ rotation `rotCS c s u = c·u + s·I_born u` ($c^2 + s^2 = 1$) lifts **any** Tsirelson bound $B_\eta(u, v) \le C$ for **any** finite $(m, n)$ bipartite Bell matrix $M$ to the complementarity circle $B_\eta^2 + B_\omega^2 \le C^2$, forces $B_\omega = 0$ at every saturating point, traces the full orbit $(c C, -s C)$, enforces Bell–Symplectic monogamy ($|B_\omega| > L \implies |B_\eta| < L$ whenever $C^2 \le 2 L^2$), and yields zero-square-root quantitative self-testing bounds ($S_\eta^2 + 2 H(u_0, u_1)^2 \le 8$, $S_\eta^2 + 2 H(v_0, v_1)^2 \le 8$, and exact asymmetric overlap $H(v_0, v_1) = (\beta^2 - 1)/(\beta^2 + 1)$).

---

## 1. Honest Positioning Against Prior Art (`AGENTS.md` Rule 7)

Full bibliographic annotations (status `FULL`/`ABSTRACT`/`SNIPPET`) are maintained in `docs/LITERATURE_2026-12-28_born_chsh_epr.md`. **No novelty is claimed for the following established results**, which are formalized here as the unified foundation:
- Unweighted CHSH and Tsirelson's bound $2\sqrt{2}$ (already in Mathlib `Mathlib/Algebra/Star/CHSH.lean`).
- The Cabello–Severini–Winter (CSW) exclusivity graph $Ci_8[1,4]$ with $\alpha = 3$ and Lovász $\vartheta = 2 + \sqrt{2}$ (PRL 112, 040401, 2014).
- The weighted 4-cycle no-quantum-advantage boundary $1/w \ge 1/u + 1/v + 1/t$ (Lawson–Linden–Popescu, arXiv:1011.6245, 2010) and its isomorphism with the Josephson $\pi$-ring / flux-qubit inductance criterion at $\Phi = \pi$ (Bulaevskii et al. 1977; Orlando et al. 1999; Mooij et al. 1999).
- Chained Braunstein–Caves $2n$-cycle bounds $2n\cos(\pi/2n)$ (Ann. Phys. 202, 22, 1990).
- The real `(2,2,2)` TLM correlation boundary (Tsirelson 1987; Landau 1987, 1988; Masanes quant-ph/0309137; PRA 109, 022408, 2024).
- The asymmetric CHSH bound $2\sqrt{1+\beta^2}$ and its self-testing geometry (Woodhead–Acín–Pironio, *Quantum* 5, 443, 2021; Sekatski et al., *Quantum* 5, 444, 2021; Wooltorton–Brown–Colbeck, PRL 132, 210802, 2024; Barizien–Bancal, PRL 133, 010201, 2024).
- The para-quaternionic Born triple $(I, J, K)$ itself (Freidel–Leigh–Minic, PLB 730, 302, 2014; arXiv:2410.15402, 2025).

**Specific contributions of this artifact**:
1. A unified, zero-`sorry`, modular Lean 4 + Mathlib proof library (`≤ 390` lines per module) bridging $O(2,2)$ Double Field Theory (`OddMetricInvariance`), discrete Born geometry $(I, J, K;\, \eta, \omega, H)$, exact `↔` general $N$-cycle frustration thresholds (rational stereographic necessity without trigonometry), CSW Lovász $\vartheta$ SOS duality, TLM, asymmetric CHSH, and self-testing rigidity.
2. The quantitative symplectic-floor threshold-elevation bounds (`8/3 - δ⁴/6`, `24/5 - δ⁴/10`) and their dynamical activation by $O(2,2)$ $B$-field shear.
3. The **Born–Hermitian / Symplectic TLM boundary** (`born_TLM_hermitian_bound`) and **Universal Born–Symplectic Complementarity Lifting Theorem** (`born_universal_symplectic_lift`) with exact $SO(2)$ orbit and Bell–Symplectic monogamy for arbitrary $(m, n)$ bipartite Bell matrices.

---

## 2. Discrete Born Geometry Architecture

On the doubled target space $V = \mathbb{R}^2 \times \mathbb{R}^2 \cong \mathbb{C}^2$ (`BornVec`), we define:
- Neutral $O(2,2)$ metric: $\eta(u, v) = u_x \cdot v_{\tilde{x}} + u_{\tilde{x}} \cdot v_x$.
- Symplectic 2-form ($Sp(4)$): $\omega(u, v) = u_x \cdot v_{\tilde{x}} - u_{\tilde{x}} \cdot v_x$.
- Generalized positive-definite metric: $H(u, v) = u_x \cdot v_x + u_{\tilde{x}} \cdot v_{\tilde{x}}$.
- Para-quaternionic Born triple $(I, J, K)$:
  - $J(x, \tilde{x}) = (\tilde{x}, x)$ ($J^2 = +\mathrm{id}$, $\eta(u, v) = H(u, Jv)$),
  - $I(x, \tilde{x}) = (-\tilde{x}, x)$ ($I^2 = -\mathrm{id}$, $H(Iu, w) = \omega(u, w)$, $H(u, Iu) = 0$),
  - $K = I \circ J$ ($K^2 = +\mathrm{id}$),
  satisfying pairwise anti-commutation $IJ = -JI$, $KJ = -JK$, $KI = -IK$ (`BornTLM.lean`).

Every bipartite correlator pair $(\eta(u_i, v_j),\, \omega(u_i, Jv_j))$ equals the real and imaginary parts of the Hermitian inner product $h(u_i, Jv_j) = H(u_i, Jv_j) + i\,\omega(u_i, Jv_j)$.

---

## 3. Complete Formal Theorem Index (14 Lean 4 Modules, 0 `sorry`)

| Module | Lines | Core Theorems | Mutants Killed | Status |
|---|---:|---|---:|---|
| `FrustratedCycle.lean` | 172 | `frustrated`, `signs_le`, `chsh_le_two`, `one_third`, `one_third_sharp` | 5/5 | V2 Verified `[A]` |
| `FrustratedCycleReal.lean` | 88 | `vectors_le_signs`, `one_third_real` (arbitrary real inner-product spaces) | 5/5 | V2 Verified `[A]` |
| `OddMetricInvariance.lean` | 117 | $O(2,2)$ invariance of $\eta_2$ under $T_1, T_2, \text{bShear}$ (`Agora-LeanMaster`) | ASH PASS | Verbatim `[A]` |
| `BornCHSH.lean` | 367 | Born algebra, $\alpha(Ci_8[1,4]) \le 3$, $|S| \le 2\sqrt{2}$, `eta_omega_bound`, P3 $8/3 - \delta^4/6$ + non-vacuity | 8/8 | Proposed `[A]` |
| `BornCHSH_Series.lean` | 221 | `born_weighted_le_signs`, `born_series_resistance_necessary`, `born_series_resistance_iff` | incl. | Proposed `[A]` |
| `BornCHSH_Lovasz.lean` | 250 | 4-square SOS dual `lovasz_theta_ci8_le` & Born orthonormal repr `lovasz_theta_ci8_attained` ($2 + \sqrt{2}$) | incl. | Proposed `[A]` |
| `BornDFTBridge.lean` | 195 | `embed_eta`, `embed_T1_T2_eq_J`, `omega_bShear_shift`, `bShear_activates_symplectic_floor_P3` | 5/5 | Proposed `[A]` |
| `BornCHSH_Phi.lean` | 390 | P1 `born_phi_strict_advantage_open_interval`, P2 `born_phi_dimensional_collapse`, N1–N3 | 5/5 | Proposed `[A]` |
| `BornSixCycle.lean` | 260 | 6-cycle $S_6 \le 3\sqrt{3}$ (SOS) + attainment + `4 < 3√3`, 6-cycle P3 $24/5 - \delta^4/10$ + non-vacuity | 5/5 | Proposed `[A]` |
| `BornGeneralCycles.lean` | 309 | `born_general_cycle_series_resistance_iff` ($\forall N \ge 1$, rational stereographic necessity) | 3/3 | Proposed `[A]` |
| `BornCyclesPhi.lean` | 127 | `born_general_cycle_phi_beats_all_signs` ($\forall N \ge 1, \Phi \in (0, \pi)$) | incl. | Proposed `[A]` |
| `BornTLM.lean` | 312 | Triple $(I, J, K)$, `born_TLM_real_bound`, `born_TLM_hermitian_bound` + non-vacuity, Woodhead–Acín–Pironio `2√(1+β²)` | 5/5 | Proposed `[A]` |
| `BornRigidity.lean` | 287 | `S_η² + S_ω² ≤ 8`, monogamy, `S_η² + 2 H(u0,u1)² ≤ 8`, exact Tsirelson & asymmetric rigidity | 5/5 | Proposed `[A]` |
| `BornUniversalLift.lean` | ~260 | `born_universal_symplectic_lift` ($\forall m, n, M$), circle orbit, universal monogamy, 6-cycle `≤ 27`, weighted 4-cycle | 5/5 | Proposed `[A]` |

---

## 4. Independent Numerical & Rigorous Interval Cross-Validation

- **256-bit Arb Ball Arithmetic (`arb_checker/`, `flint3-sys = "=3.6.1"`, proposed Tier `[B]`)**:
  - Certifies C1 (Tsirelson $2\sqrt{2}$ & Lovász $2 + \sqrt{2}$), C2 (P3 closed form + 1,024-box 2D global Arb enclosure at $\delta = 3/5$), C3 (P1 open-interval witness), C4 (N3 & false-bound mutant $8/3 - \delta^2$ killed), C5 (6-cycle $3\sqrt{3}$ & P3 $24/5 - \delta^4/10$ + mutant $24/5 - \delta^2$ killed), C6 (asymmetric CHSH $2\sqrt{1+\beta^2}$ & symplectic TLM contraction $0 < 9/25$), C7 (complementarity circle $S_\eta^2 + S_\omega^2 = 8$ & overlap $(\beta^2 - 1)/(\beta^2 + 1)$), and C8 (6-cycle complementarity circle $27$ & monogamy).
- **Veridials / `rusty-SUNDIALS` (`examples/born_chsh_phase_a.rs`, merged in PR `#137`)**:
  - Cross-validated all negative controls N1–N4 and predictions P1 & P3 against Python/SciPy.
- **Stdlib Python Cross-Validation (`tools/born_tlm_rigidity_check.py`, `tools/born_universal_lift_check.py`)**:
  - 1,000 seeded random $H$-unit quadruples/sextuples + exact orbit witnesses; 100% pass with zero violations.

---

## 5. Epistemological Boundaries & Open Questions

1. **Formal vs. Physical Scope**: Lean 4 certifies mathematical truth inside `BornVec` and real inner-product spaces; it does **not** establish that physical spacetime enforces a symplectic floor $\delta > 0$ or that T-duality physically explains EPR correlations. Those remain falsifiable modeling hypotheses (Tier `[C]`).
2. **Independent Cross-Model Verification (`Producer != Verifier`)**: One-command replay is provided by `experiments/EPR_born_chsh/tools/verify_all.sh`. Promotion of `Born*` modules to certified Tier `[A]` and `arb_checker` to Tier `[B]` awaits independent execution and sign-off by a non-Gemini verifier family (`Claude Code` / `Hermes`).
3. **Open Mathematical Extensions**:
   - Exact characterization of the **symplectic-floor TLM polytope** when $|\omega(u_i, Jv_j)| \ge \delta$ on all 4 correlators simultaneously.
   - Extension of `born_universal_symplectic_lift` to **multipartite** $k$-party Born tensor products (Mermin / WWZB inequalities) and non-zero marginals (Wooltorton–Brown–Colbeck full 3-parameter self-testing family).
