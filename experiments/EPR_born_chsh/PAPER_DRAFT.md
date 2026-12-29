# Symplectic Contraction, Complementarity Circles, Finite-Temperature Hierarchies, and Partial-Entanglement Rigidity of Frustrated Bell Inequalities in Discrete Born Geometry

**Working Manuscript — Track `experiments/EPR_born_chsh` (`SocrateAI-Scientific-FrustratedMatter`)**
**Date**: 29 December 2026
**Epistemological Status**: Every mathematical theorem below is mechanized in Lean 4 (`v4.26.0` + Mathlib `v4.26.0`, **16 modular files all $\le 390$ lines, 204 theorems, 0 `sorry`**, standard axioms only: `propext`, `Classical.choice`, `Quot.sound`, **56/56 fail-closed mutants killed**) and cross-checked by 256-bit Arb ball arithmetic (`flint3-sys`) and exact `4×4` complex Pauli Python stdlib traces. Under project governance (`AGENTS.md` Rule 4, `H-TIER`), `FrustratedCycle.lean` and `FrustratedCycleReal.lean` have passed independent cross-model V2 verification; all `Born*` Lean modules and the Arb checker carry **proposed tier `[A]` / `[B]`** pending independent cross-model V2 replay (`tools/verify_all.sh`). Physical interpretations linking Born geometry to EPR/T-duality remain explicitly classified as **modeling hypotheses (Tier `[C]`)**.

---

## Abstract

We present a self-contained, modular Lean 4 + Mathlib formalization (**16 modules, 204 theorems, 0 `sorry`**), 256-bit Arb ball-arithmetic verification suite (`C1`–`C8`), and exact `4×4` quantum operator realization investigating how the **symplectic 2-form $\omega$** of discrete Born geometry $(I, J, K;\, \eta, \omega, H)$ constrains frustrated bipartite Bell inequalities, finite-temperature thermal spin phases, superconducting Josephson $\pi$-rings, and partially entangled self-testing boundaries. While the neutral $O(2,2)$ pairing $\eta(u, v) = H(u, Jv)$ on Lagrangian slices ($\omega = 0$) reproduces established Euclidean/quantum optima — unweighted CHSH ($2\sqrt{2}$), Lovász $\vartheta(Ci_8[1,4]) = 2 + \sqrt{2}$, the Lawson–Linden–Popescu weighted 4-cycle series-resistance criterion ($1/w \ge \sum 1/w_j$), the Tsirelson–Landau–Masanes (TLM) `(2,2,2)` boundary, Woodhead–Acín–Pironio asymmetric CHSH ($2\sqrt{1+\beta^2}$), and Acín–Massar–Pironio tilted CHSH ($\sqrt{8 + 2\alpha^2}$) — we prove five structural theorems whenever $\omega$ is active:

1. **Symplectic-floor elevation of frustration thresholds** (`BornCHSH`, `BornSixCycle`, `BornDFTBridge`): imposing $|\omega(u_0, Jv_j)| \ge \delta > 0$ strictly lowers the weighted 4-cycle at its critical threshold $w = 1/3$ by $S_{(1,1,1,1/3)} \le 8/3 - \delta^4/6$ (and the 6-cycle at $w = 1/5$ by $24/5 - \delta^4/10$), with explicit rational non-vacuity witnesses ($\delta = 3/5$) and dynamical activation via $O(2,2)$ $B$-field shear (`bShear 1`).
2. **Singularity of the $\Phi = \pi$ frustration threshold & dimensional collapse** (`BornCHSH_Phi`, `BornCyclesPhi`): under symplectic holonomy $\Phi \in (0, \pi)$, the $U(1)$ sector beats every classical sign assignment for all positive weights on every $(N+1)$-cycle ($N \ge 1$), proving that the series-resistance threshold is singular at $\Phi = \pi$ ($\sin \pi = 0$), while the full 4D Born optimum collapses identically to $d = 1$ ($S_w^B(\Phi) = S_w^{U(1)}(\Phi)$).
3. **Born–Hermitian / Symplectic TLM boundary** (`BornTLM`): orthogonal projection off the complex line $\operatorname{span}\{u_i, I u_i\}$ yields the global symplectic tightening
   $$|(c_{00}c_{01} + \omega_{00}\omega_{01}) - (c_{10}c_{11} + \omega_{10}\omega_{11})| \le \sqrt{(1 - c_{00}^2 - \omega_{00}^2)(1 - c_{01}^2 - \omega_{01}^2)} + \sqrt{(1 - c_{10}^2 - \omega_{10}^2)(1 - c_{11}^2 - \omega_{11}^2)},$$
   reducing identically to real TLM on Lagrangian slices ($\omega = 0$) and strictly contracting the boundary whenever $\omega \ne 0$.
4. **Universal Born–Symplectic Complementarity Lifting & Tilted Partial-Entanglement Rigidity** (`BornRigidity`, `BornUniversalLift`, `BornTiltedCHSH`): the algebraic $SO(2) \cong U(1)$ rotation `rotCS c s u = c·u + s·I_born u` ($c^2 + s^2 = 1$) lifts **any** Tsirelson bound $B_\eta(u, v) \le C$ for **any** finite $(m, n)$ bipartite Bell matrix $M$ to the complementarity circle $B_\eta^2 + B_\omega^2 \le C^2$ and enforces Bell–Symplectic monogamy ($|B_\omega| > L \implies |B_\eta| < L$ whenever $C^2 \le 2 L^2$). Extending to **non-zero marginals** ($\alpha \langle A_0 \rangle$, tilted CHSH) yields $I_{\alpha,\eta}^2 + I_{\alpha,\omega}^2 \le 8 + 2\alpha^2$, **unconditional tilted monogamy** ($|I_{\alpha,\omega}| > 2 + |\alpha| \implies |I_{\alpha,\eta}| < 2 + |\alpha|$ for all $\alpha \in \mathbb{R}$), full $SO(2)$ orbit attainment for all $|\alpha| \le 2$, and zero-square-root exact self-testing of Bob's overlap ($H(v_0, v_1) = -\alpha^2/4$), Alice's orthogonality ($H(u_0, u_1) = 0$), symplectic vanishing ($I_{\alpha,\omega} = 0$), and the exact Acín–Massar–Pironio Schmidt parameter $H(u_0, e_0)^2 = \frac{2\alpha^2}{4+\alpha^2} = \cos^2(2\theta)$.
5. **Exact Quantum Operator, Finite-$T$ Thermal & Josephson $\pi$-Ring Realizations** (`BornQuantumPhysics`, `PHYSICS_DEMONSTRATION.md`): operationalizing $\eta, \omega$ via anticommuting Pauli quadratures $\{A_i, A_i^\perp\} = 0$ reproduces Werner-state complementarity, certifies the strict finite-temperature two-qubit antiferromagnetic Heisenberg phase hierarchy $0 < T_{\text{Bell}} = 4J/(k_B \ln(5+4\sqrt{2})) < T_{\text{ent}} = 4J/(k_B \ln 3)$ (with an entangled-but-Bell-local phase across all quadratures), maps $\omega = I/I_c$ identically to the Josephson $\pi$-ring supercurrent (bias-current free-energy shift $+\delta^4/6$), and establishes the quartic experimental falsification bound $\delta^4 \le 6\varepsilon$ alongside linear quadrature sensitivity in $S_\omega$.

---

## 1. Honest Positioning Against Prior Art (`AGENTS.md` Rule 7)

Full bibliographic annotations (status `FULL`/`ABSTRACT`/`SNIPPET`) are maintained in `docs/LITERATURE_2026-12-28_born_chsh_epr.md`. **No novelty is claimed for the following established results**, which are formalized here as the unified foundation:
- Unweighted CHSH and Tsirelson's bound $2\sqrt{2}$ (already in Mathlib `Mathlib/Algebra/Star/CHSH.lean`) and Lean 4 formalization of standard unweighted (zero-marginal) CHSH rigidity (**T. Zhao & N. Yu**, `arXiv:2604.03884`, Apr 2026).
- The Cabello–Severini–Winter (CSW) exclusivity graph $Ci_8[1,4]$ with $\alpha = 3$ and Lovász $\vartheta = 2 + \sqrt{2}$ (*PRL* 112, 040401, 2014).
- The weighted 4-cycle no-quantum-advantage boundary $1/w \ge 1/u + 1/v + 1/t$ (Lawson–Linden–Popescu, `arXiv:1011.6245`, 2010) and its isomorphism with the Josephson $\pi$-ring / flux-qubit inductance criterion at $\Phi = \pi$ (Bulaevskii et al. 1977; Orlando et al. *PRB* 1999; Mooij et al. *Science* 1999; Ryazanov et al. *PRL* 2001; Feofanov et al. *Nat. Phys.* 2010).
- Chained Braunstein–Caves $2n$-cycle bounds $2n\cos(\pi/2n)$ (*Ann. Phys.* 202, 22, 1990).
- The real `(2,2,2)` TLM correlation boundary (Tsirelson 1987; Landau 1987, 1988; Masanes `quant-ph/0309137`; *PRA* 109, 022408, 2024).
- Asymmetric CHSH $2\sqrt{1+\beta^2}$ (Woodhead–Acín–Pironio, *Quantum* 5, 443, 2021; Wooltorton–Brown–Colbeck, *PRL* 132, 210802, 2024) and tilted CHSH $\sqrt{8 + 2\alpha^2}$ with partial-entanglement self-testing (Acín–Massar–Pironio, *PRL* 108, 100402, 2012; Yang–Navascués, *PRA* 87, 050102(R), 2013; Bamps–Pironio, *PRA* 91, 052111, 2015; Gómez et al., *PRA* 99, 032108, 2019; Mehta–Paddock–Wooltorton, *TQC 2025*, `arXiv:2406.04986`).
- Two-qubit antiferromagnetic Heisenberg thermal entanglement $T_{\text{ent}} = 4J/(k_B \ln 3)$ (Arnesen–Bose–Vedral, *PRL* 87, 017901, 2001; Wang `quant-ph/0202108`) and loophole-free Bell benchmarks (Storz et al., *Nature* 617, 265, 2023; Hensen et al., *Nature* 526, 682, 2015; Giustina/Shalm, *PRL* 2015).
- The para-quaternionic Born triple $(I, J, K)$ itself (Freidel–Leigh–Minic, *PLB* 730, 302, 2014; `arXiv:2410.15402`, 2025).

**Specific contributions of this artifact**:
1. A unified, zero-`sorry`, modular **16-file Lean 4 + Mathlib library** (`≤ 390` lines/file) bridging $O(2,2)$ Double Field Theory (`OddMetricInvariance`), discrete Born geometry $(I, J, K;\, \eta, \omega, H)$, exact `↔` general $N$-cycle frustration thresholds, CSW Lovász $\vartheta$ SOS duality, TLM, asymmetric CHSH, **tilted CHSH with non-zero marginals & exact partial-entanglement rigidity (`BornTiltedCHSH`)**, and finite-$T$ Heisenberg / Josephson / experimental falsification (`BornQuantumPhysics`).
2. The quantitative symplectic-floor threshold-elevation bounds (`8/3 - δ⁴/6`, `24/5 - δ⁴/10`), their dynamical activation by $O(2,2)$ $B$-field shear, and the quartic experimental falsification criterion $\delta^4 \le 6\varepsilon$.
3. The **Born–Hermitian / Symplectic TLM boundary** (`born_TLM_hermitian_bound`), the **Universal Born–Symplectic Complementarity Lifting Theorem** (`born_universal_symplectic_lift`) for arbitrary $(m, n)$ Bell matrices, and the **Tilted Born–Symplectic Complementarity Circle & Unconditional Monogamy** for all $\alpha \in \mathbb{R}$.

---

## 2. Discrete Born Geometry & Quantum Operator Dictionary

On $V = \mathbb{R}^2 \times \mathbb{R}^2 \cong \mathbb{C}^2$ (`BornVec`), the triple $(I, J, K)$ satisfies $I^2 = -\mathrm{id}$, $J^2 = K^2 = +\mathrm{id}$, pairwise anti-commutation, $\eta(u, v) = H(u, Jv)$, and $\omega(u, w) = H(Iu, w)$ (`BornTLM.lean`). Every bipartite correlator pair $(\eta(u_i, v_j),\, \omega(u_i, Jv_j))$ is the real and imaginary part of $h(u_i, Jv_j) = H(u_i, Jv_j) + i\,\omega(u_i, Jv_j)$.

In quantum mechanics (`tools/born_physics_demo.py`, `tools/born_tilted_chsh_demo.py`, Tier `[X]`):
- **Unweighted / Werner / Thermal Heisenberg (`BornQuantumPhysics`)**: equatorial Pauli observables $A_i(\alpha_i)$ and conjugate Heisenberg commutator quadratures $A_i^\perp = \frac{i}{2}[A_i, \sigma_z] = -\frac{i}{2}[\sigma_z, A_i] = A_i(\alpha_i + \pi/2)$ satisfy $\{A_i, A_i^\perp\} = 0$, giving $-\operatorname{Tr}(\rho_V\,A_i \otimes B_j) = V\eta(u_i, v_j)$ and $-\operatorname{Tr}(\rho_V\,A_i^\perp \otimes B_j) = V\omega(u_i, Jv_j)$.
- **Tilted CHSH on partially entangled states $|\psi_\theta\rangle = \cos\theta|00\rangle + \sin\theta|11\rangle$ (`BornTiltedCHSH`)**: $A_0 = \sigma_z$, $A_1 = \sigma_x$ with anticommuting conjugate quadrature $A_0^\perp = A_1^\perp = \sigma_y$ generate valid $\pm 1$ observables $A_i(\phi) = \cos\phi\,A_i + \sin\phi\,A_i^\perp$ tracing the exact circle $I_{\alpha,\eta}(\phi)^2 + I_{\alpha,\omega}(\phi)^2 = 8 + 2\alpha^2$ (max error $< 10^{-14}$ across $\alpha \in [0, 2]$) while reproducing the experimental SPDC noise cutoff at $V = 0.997$ (Gómez et al., *PRA* 99, 032108, 2019: violates at $\alpha = 1.5$, local at $\alpha = 1.9$ where $V_{\text{crit}} = 0.99967 > 0.997$).
- **Josephson $\pi$-rings**: $\eta = \cos\Delta\varphi$ (normalized Josephson energy) and $\omega = \sin\Delta\varphi = I/I_c$ (normalized DC supercurrent).

---

## 3. Complete Formal Theorem Index (16 Lean 4 Modules, 0 `sorry`)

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
| `BornUniversalLift.lean` | 283 | `born_universal_symplectic_lift` ($\forall m, n, M$), circle orbit, universal monogamy, 6-cycle `≤ 27`, weighted 4-cycle | 5/5 | Proposed `[A]` |
| `BornQuantumPhysics.lean` | 208 | Werner complementarity, finite-$T$ Heisenberg `0 < T_Bell < T_ent`, Josephson bias `+\delta^4/6`, falsification `\delta^4 \le 6\varepsilon` | 5/5 | Proposed `[A]` |
| `BornTiltedCHSH.lean` | 356 | Tilted CHSH `I_{α,η}² + I_{α,ω}² ≤ 8 + 2α²`, unconditional monogamy, `SO(2)` orbit, exact `cos²(2θ) = 2α²/(4+α²)` rigidity | 5/5 | Proposed `[A]` |

---

## 4. Independent Numerical & Rigorous Interval Cross-Validation

- **256-bit Arb Ball Arithmetic (`arb_checker/`, `flint3-sys = "=3.6.1"`, proposed Tier `[B]`)**:
  - 9/9 release unit tests (`C1`–`C8`) certifying Tsirelson $2\sqrt{2}$, Lovász $2 + \sqrt{2}$, P3 closed form + 1,024-box 2D global Arb enclosure ($\delta = 3/5$), P1 witness, N3 & false quadratic mutants killed, 6-cycle $3\sqrt{3}$ & P3, asymmetric CHSH & symplectic TLM contraction, complementarity circles `8` and `27`.
- **Veridials / `rusty-SUNDIALS` (`examples/born_chsh_phase_a.rs`, merged in PR `#137`)**:
  - Cross-validated N1–N4, P1, and P3 against Python/SciPy.
- **Stdlib Python Cross-Validation (`tools/born_tlm_rigidity_check.py`, `tools/born_universal_lift_check.py`, `tools/born_physics_demo.py`, `tools/born_tilted_chsh_demo.py`)**:
  - Exact `4×4` complex Pauli traces on Werner, finite-$T$ Heisenberg, and partially entangled $|\psi_\theta\rangle$ states (`< 1e-14` error), Josephson $\pi$-ring bifurcations, and 2,000+ seeded random `BornVec` stress tests (0 violations across all suites).

---

## 5. Epistemological Boundaries & Open Questions

1. **Formal vs. Physical Scope**: Lean 4 certifies mathematical truth inside `BornVec` and real inner-product spaces; it does **not** establish that physical spacetime enforces a symplectic floor $\delta > 0$ or that T-duality physically explains EPR correlations. Those remain falsifiable modeling hypotheses (Tier `[C]`), now paired with explicit quartic ($\delta \le (6\varepsilon)^{1/4}$) and linear ($S_\omega$) experimental probes (`PHYSICS_DEMONSTRATION.md`).
2. **Independent Cross-Model Verification (`Producer != Verifier`)**: One-command replay is provided by `experiments/EPR_born_chsh/tools/verify_all.sh`. Promotion of `Born*` modules to certified Tier `[A]` and `arb_checker` to Tier `[B]` awaits independent execution and sign-off by a non-Gemini verifier family (`Claude Code` / `Hermes`).
3. **Remaining Open Mathematical Extensions**:
   - Exact characterization of the **symplectic-floor TLM polytope** when $|\omega(u_i, Jv_j)| \ge \delta$ on all 4 correlators simultaneously.
   - Extension of `born_universal_symplectic_lift` to **multipartite** $k$-party Born tensor products (3-qubit Mermin–GHZ / WWZB inequalities).
