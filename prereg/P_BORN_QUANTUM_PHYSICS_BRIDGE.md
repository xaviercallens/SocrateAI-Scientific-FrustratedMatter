# Preregistration — Phase 11: Quantum-Operator, Finite-Temperature, and Josephson Physical Bridge (`BornQuantumPhysics.lean` & `PHYSICS_DEMONSTRATION.md`)

- **ID**: `P_BORN_QUANTUM_PHYSICS_BRIDGE`
- **Date frozen**: 2026-12-29 (before writing `BornQuantumPhysics.lean`, `born_physics_demo.py`, or `PHYSICS_DEMONSTRATION.md`)
- **Rule compliance**: `AGENTS.md` (preregister first, tiers on every claim, mathematics before physics, zero temperature ≠ finite temperature [Rule 5], honest literature positioning [Rule 7], `Producer != Verifier`, `H-TIER`, `H-GCP`, `taskset -c 2,3 nice -n 10`).
- **Epistemological discipline**:
  - **Tier `[A]` (proposed, Lean 4)**: Exact algebraic/analytic theorems connecting `BornVec` correlators $(\eta, \omega)$ to Werner states $\rho_V$, finite-$T$ two-qubit antiferromagnetic Heisenberg thermal states $\rho(T)$ (`x = e^{-4J/(k_B T)}`), Josephson $(N+1)$-junction $\pi$-ring free energies, and experimental falsification bounds $\delta^4 \le 6\varepsilon$.
  - **Tier `[L]` (peer-reviewed literature)**: Storz et al. (*Nature* 617, 265, 2023), Hensen et al. (*Nature* 526, 682, 2015), Giustina et al. (*PRL* 115, 250401, 2015), Shalm et al. (*PRL* 115, 250402, 2015), Arnesen–Bose–Vedral (*PRL* 87, 017901, 2001), Wang (`quant-ph/0202108`, 2002), Orlando et al. (*PRB* 60, 15398, 1999), Mooij et al. (*Science* 285, 1036, 1999), Feofanov et al. (*Nature Physics* 6, 593, 2010), Freidel–Leigh–Minic (2014–2026).
  - **Tier `[X]` (exact matrix-trace numerical simulation)**: Explicit $4 \times 4$ complex Pauli density-matrix verification of $\operatorname{Tr}(\rho(T) A_i \otimes B_j)$ and conjugate anticommuting quadrature $\operatorname{Tr}(\rho(T) A_i^\perp \otimes B_j)$ with zero BornVec shortcuts.
  - **Tier `[C]` (modeling hypothesis, NOT claimed proved by Lean)**: Whether physical spacetime imposes a universal Born symplectic floor $\delta > 0$ or whether T-duality physically explains EPR nonlocality — explicitly paired with quantitative experimental falsifiers.

## 1. Formal Targets (`experiments/EPR_born_chsh/lean/BornQuantumPhysics.lean`, proposed Tier `[A]`)
1. **Werner-State Complementarity & Thresholds**:
   - `werner_chsh_symplectic_circle`: `(V * S_η)² + (V * S_ω)² ≤ 8 * V²`.
   - `werner_bell_threshold_iff`: for `0 ≤ V`, `2 < V * (2 * √2) ↔ 1 / √2 < V`.
   - `werner_entangled_but_bell_local_window`: for `1 / 3 < V ∧ V ≤ 1 / √2`, `(V * S_η)² + (V * S_ω)² ≤ 4` (entangled yet strictly Bell-local in all quadratures).
2. **Finite-Temperature Two-Qubit Heisenberg Thermal State (`AGENTS.md` Rule 5)**:
   - `thermalVis (x : ℝ) : ℝ := (1 - x) / (1 + 3 * x)` for `x = e^{-4J/(k_B T)} ∈ (0, 1)`.
   - `thermalVis_entanglement_iff`: `1 / 3 < thermalVis x ↔ x < 1 / 3`.
   - `thermalVis_bell_iff`: `1 / √2 < thermalVis x ↔ x < (4 * √2 - 5) / 7`.
   - `thermal_strict_phase_hierarchy`: `0 < (4 * √2 - 5) / 7 ∧ (4 * √2 - 5) / 7 < 1 / 3` (proving `0 < T_Bell < T_ent`).
   - `thermal_chsh_symplectic_circle`: `(thermalVis x * S_η)² + (thermalVis x * S_ω)² ≤ 8 * (thermalVis x)²`.
3. **Josephson 4-Junction $\pi$-Ring Physical Map**:
   - `josephson_bias_current_raises_energy`: with `E_J = -bornWeightedOneThird`, bias supercurrent floor `|ω(u0, J v_j)| ≥ δ` raises the minimum Josephson energy strictly above `-8/3` by at least `+δ⁴ / 6`.
4. **Experimental Falsification Bound**:
   - `born_floor_experimental_upper_bound`: if `S_(1,1,1,1/3) = 8/3 - ε` under symplectic floor `δ`, then `δ⁴ ≤ 6 * ε`.

## 2. Independent Matrix-Trace Physics Demo & Documentation
- `experiments/EPR_born_chsh/tools/born_physics_demo.py` + `tests/test_born_physics_demo.py` (pure Python stdlib, `<= 320` lines, coach-eligible):
  - Explicit $4 \times 4$ complex density-matrix trace verification of EPR-Bohm singlet $|\Psi^-\rangle$, thermal Heisenberg $\rho(T)$ (`T/J` sweep), anticommuting quadratures $\{A_i, A_i^\perp\} = 0$, Josephson $\pi$-ring energy minimization, and Storz 2023 / Hensen 2015 / photonic $V=0.99$ experimental bounds.
- `experiments/EPR_born_chsh/PHYSICS_DEMONSTRATION.md` (pure Markdown, coach-eligible): complete French physical demonstration backed by the verified literature review.

## 3. Kill Criteria & Hygiene
- `BornQuantumPhysics.lean <= 300` lines, `0 sorry`, `0` warnings, `#print axioms` strictly in `{propext, Classical.choice, Quot.sound}`.
- ≥ 5 targeted false mutants on `BornQuantumPhysics.lean` (wrong thermal Bell threshold `1/3` instead of `(4√2 - 5)/7`, replacing `≤ 4` with `≤ 3` on entangled-local window, flipping `δ⁴ ≤ 6ε` to `δ² ≤ 6ε`, dropping `0 < x`, tightening `8 * V²` to `7 * V²`) 100% killed (`rc != 0`).
- Budget: ≤ 15 min CPU (`taskset -c 2,3 nice -n 10`), zero GPU.
