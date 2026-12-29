import BornCHSH
import BornRigidity

/-!
# BornQuantumPhysics: Werner States, Finite-Temperature Heisenberg Phase Hierarchy,
# Josephson π-Ring Energy Shift & Experimental Floor Falsification

Preregistration: `prereg/P_BORN_QUANTUM_PHYSICS_BRIDGE.md` (Phase 11).
Literature positioning (`docs/LITERATURE_2026-12-28_born_chsh_epr.md`):
- Two-qubit thermal Heisenberg Werner state & entanglement threshold `T_ent = 4J/(k_B ln 3)`:
  Arnesen–Bose–Vedral (PRL 87, 017901, 2001); Wang (quant-ph/0202108, 2002).
- Superconducting Josephson π-junction rings & flux qubits:
  Bulaevskii–Kuzii–Sobyanin (1977), Orlando et al. (PRB 60, 15398, 1999),
  Mooij et al. (Science 285, 1036, 1999), Feofanov et al. (Nature Physics 6, 593, 2010).
- Loophole-free superconducting & photonic Bell tests:
  Storz et al. (Nature 617, 265, 2023), Hensen et al. (Nature 526, 682, 2015).

Strict `AGENTS.md` discipline:
- Zero temperature (`T = 0`, `V = 1`) is explicitly separated from finite temperature (`T > 0`,
  `x = exp(-4J / k_B T) ∈ (0, 1)`, Rule 5).
- Lean certifies mathematical consequences inside the Werner/Heisenberg/Josephson/Born models;
  whether Nature enforces a universal symplectic floor `δ > 0` remains a falsifiable Tier [C]
  hypothesis constrained by `born_floor_experimental_upper_bound`.
-/

namespace BornQuantumPhysics

open BornCHSH BornRigidity

/-!
## Part 1: Two-Qubit Werner State Complementarity & Visibility Thresholds
-/

/-- **Werner-State Born–Symplectic Complementarity Circle**:
    For visibility `V ∈ ℝ` (e.g. `ρ_V = V |Ψ⁻⟩⟨Ψ⁻| + (1 - V) I/4`),
    `(V · S_η)² + (V · S_ω)² ≤ 8 V²`. -/
theorem werner_chsh_symplectic_circle (V : ℝ) (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    (V * bornCHSHOf u0 u1 v0 v1) ^ 2 + (V * bornSympCHSH u0 u1 v0 v1) ^ 2 ≤ 8 * V ^ 2 := by
  have h := born_chsh_symplectic_circle u0 u1 v0 v1 hu0 hu1 hv0 hv1
  have hmul := mul_le_mul_of_nonneg_left h (sq_nonneg V)
  nlinarith

/-- Exact CHSH violation visibility threshold for Werner states: `2 < 2√2 V ↔ 1/√2 < V`. -/
theorem werner_bell_threshold_iff (V : ℝ) :
    2 < V * (2 * Real.sqrt 2) ↔ 1 / Real.sqrt 2 < V := by
  have hs2 : 0 < Real.sqrt 2 := by positivity
  have hsq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  rw [div_lt_iff₀ hs2]
  constructor <;> intro h <;> nlinarith

/-- **Entangled Yet Bell-Local Window (`1/3 < V ≤ 1/√2`)**:
    Every Werner state in this window is entangled (`V > 1/3`), yet strictly obeys
    `(V · S_η)² + (V · S_ω)² ≤ 4` (hence `|V · S_η| ≤ 2`, zero Bell violation in ALL quadratures). -/
theorem werner_entangled_but_bell_local_window (V : ℝ)
    (hV0 : 0 ≤ V) (hVle : V ≤ 1 / Real.sqrt 2)
    (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    (V * bornCHSHOf u0 u1 v0 v1) ^ 2 + (V * bornSympCHSH u0 u1 v0 v1) ^ 2 ≤ 4 ∧
    |V * bornCHSHOf u0 u1 v0 v1| ≤ 2 := by
  have hs2 : 0 < Real.sqrt 2 := by positivity
  have hsq2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hVsq : V ^ 2 ≤ 1 / 2 := by
    have h1 : V * Real.sqrt 2 ≤ 1 := (le_div_iff₀ hs2).mp hVle
    have h2 : (V * Real.sqrt 2) ^ 2 ≤ 1 := by nlinarith [mul_nonneg hV0 (le_of_lt hs2)]
    nlinarith [show (V * Real.sqrt 2) ^ 2 = V ^ 2 * Real.sqrt 2 ^ 2 by ring]
  have hc := werner_chsh_symplectic_circle V u0 u1 v0 v1 hu0 hu1 hv0 hv1
  have hle4 : (V * bornCHSHOf u0 u1 v0 v1) ^ 2 + (V * bornSympCHSH u0 u1 v0 v1) ^ 2 ≤ 4 := by
    linarith
  have habs : |V * bornCHSHOf u0 u1 v0 v1| ≤ 2 := by
    have hsq : |V * bornCHSHOf u0 u1 v0 v1| ^ 2 ≤ 4 := by
      rw [sq_abs]; nlinarith [sq_nonneg (V * bornSympCHSH u0 u1 v0 v1)]
    nlinarith [abs_nonneg (V * bornCHSHOf u0 u1 v0 v1)]
  exact ⟨hle4, habs⟩

/-!
## Part 2: Finite-Temperature Two-Qubit Antiferromagnetic Heisenberg Thermal State (`Rule 5`)
For `H = J (σ_x⊗σ_x + σ_y⊗σ_y + σ_z⊗σ_z)` (`J > 0`), the Boltzmann factor is
`x = exp(-4J / (k_B T)) ∈ (0, 1)`, and `ρ(T)` is an exact Werner state of visibility
`thermalVis x = (1 - x) / (1 + 3 x)`.
-/

/-- Exact thermal Werner visibility `V(T) = (1 - x) / (1 + 3 x)` for `x = exp(-4J / k_B T)`. -/
noncomputable def thermalVis (x : ℝ) : ℝ := (1 - x) / (1 + 3 * x)

theorem thermalVis_mem_Ioo (x : ℝ) (hx0 : 0 < x) (hx1 : x < 1) :
    0 < thermalVis x ∧ thermalVis x < 1 := by
  have hd : 0 < 1 + 3 * x := by linarith
  refine ⟨div_pos (by linarith) hd, ?_⟩
  rw [thermalVis, div_lt_one hd]
  linarith

/-- Exact thermal entanglement threshold (Arnesen–Bose–Vedral 2001): `V(T) > 1/3 ↔ x < 1/3`. -/
theorem thermalVis_entanglement_iff (x : ℝ) (hx0 : 0 < x) :
    1 / 3 < thermalVis x ↔ x < 1 / 3 := by
  have hd : 0 < 1 + 3 * x := by linarith
  simp only [thermalVis]
  rw [lt_div_iff₀ hd]
  constructor <;> intro h <;> linarith

/-- Exact thermal Bell–CHSH nonlocality threshold: `V(T) > 1/√2 ↔ x < (4√2 - 5) / 7`. -/
theorem thermalVis_bell_iff (x : ℝ) (hx0 : 0 < x) :
    1 / Real.sqrt 2 < thermalVis x ↔ x < (4 * Real.sqrt 2 - 5) / 7 := by
  have hd : 0 < 1 + 3 * x := by linarith
  have hs2 : 0 < Real.sqrt 2 := by positivity
  have hsq2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have h3s2 : 0 < 3 - Real.sqrt 2 := by nlinarith
  simp only [thermalVis]
  rw [lt_div_iff₀ hd, div_mul_eq_mul_div, div_lt_iff₀ hs2, one_mul]
  constructor
  · intro h
    have hmul : (3 - Real.sqrt 2) * (1 + 3 * x) < (3 - Real.sqrt 2) * ((1 - x) * Real.sqrt 2) :=
      mul_lt_mul_of_pos_left h h3s2
    nlinarith
  · intro h
    have h7 : 7 * x < 4 * Real.sqrt 2 - 5 := by linarith
    have hmul : (3 - Real.sqrt 2) * (1 + 3 * x) < (3 - Real.sqrt 2) * ((1 - x) * Real.sqrt 2) := by
      nlinarith
    exact lt_of_mul_lt_mul_left hmul (le_of_lt h3s2)

/-- **Strict Finite-Temperature Phase Hierarchy**: `0 < x_Bell < x_ent = 1/3` (so `0 < T_Bell < T_ent`). -/
theorem thermal_strict_phase_hierarchy :
    0 < (4 * Real.sqrt 2 - 5) / 7 ∧ (4 * Real.sqrt 2 - 5) / 7 < 1 / 3 := by
  have hsq2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hs2 : 0 ≤ Real.sqrt 2 := by positivity
  constructor <;> nlinarith

/-- Finite-temperature Heisenberg complementarity circle for all `x = exp(-4J / k_B T)`. -/
theorem thermal_chsh_symplectic_circle (x : ℝ) (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    (thermalVis x * bornCHSHOf u0 u1 v0 v1) ^ 2 +
      (thermalVis x * bornSympCHSH u0 u1 v0 v1) ^ 2 ≤ 8 * (thermalVis x) ^ 2 :=
  werner_chsh_symplectic_circle (thermalVis x) u0 u1 v0 v1 hu0 hu1 hv0 hv1

/-- **Certified Finite-Temperature Entangled-But-Bell-Local Phase**:
    for `(4√2 - 5)/7 ≤ x < 1/3` (i.e. `T_Bell ≤ T < T_ent`), the two-qubit Heisenberg thermal state
    is strictly entangled (`V(T) > 1/3`) yet obeys `S_η(T)² + S_ω(T)² ≤ 4` (no Bell violation). -/
theorem thermal_entangled_but_bell_local_phase (x : ℝ)
    (hx_lo : (4 * Real.sqrt 2 - 5) / 7 ≤ x) (hx_hi : x < 1 / 3)
    (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    1 / 3 < thermalVis x ∧
    (thermalVis x * bornCHSHOf u0 u1 v0 v1) ^ 2 +
      (thermalVis x * bornSympCHSH u0 u1 v0 v1) ^ 2 ≤ 4 := by
  have hx0 : 0 < x := lt_of_lt_of_le thermal_strict_phase_hierarchy.1 hx_lo
  have hx1 : x < 1 := by linarith
  have hV_pos : 0 < thermalVis x := (thermalVis_mem_Ioo x hx0 hx1).1
  have hent : 1 / 3 < thermalVis x := (thermalVis_entanglement_iff x hx0).mpr hx_hi
  have hVle : thermalVis x ≤ 1 / Real.sqrt 2 := by
    by_contra hgt
    push_neg at hgt
    have hlt := (thermalVis_bell_iff x hx0).mp hgt
    linarith
  exact ⟨hent, (werner_entangled_but_bell_local_window (thermalVis x) (le_of_lt hV_pos) hVle
    u0 u1 v0 v1 hu0 hu1 hv0 hv1).1⟩

/-!
## Part 3: Superconducting Josephson 4-Junction π-Ring Energy Shift & Experimental Floor Falsifier
-/

/-- Normalized Josephson free energy of the critical 4-junction π-ring `(1, 1, 1, 1/3)`. -/
noncomputable def josephsonEnergyOneThird (u0 u1 v0 v1 : BornVec) : ℝ :=
  -bornWeightedOneThird u0 u1 v0 v1

/-- **Josephson Bias-Current Energy Shift**:
    imposing a normalized supercurrent floor `|I_j / I_c| = |ω(u0, J v_j)| ≥ δ` on the two
    junctions incident to `u0` raises the minimum Josephson free energy strictly above `-8/3`
    by at least `+δ⁴ / 6`. -/
theorem josephson_bias_current_raises_energy (u0 u1 v0 v1 : BornVec) (δ : ℝ)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1)
    (hδ_le : δ ^ 2 ≤ 1)
    (hfloor0 : δ ^ 2 ≤ (omega u0 (J v0)) ^ 2)
    (hfloor1 : δ ^ 2 ≤ (omega u0 (J v1)) ^ 2) :
    -(8 / 3 : ℝ) + δ ^ 4 / 6 ≤ josephsonEnergyOneThird u0 u1 v0 v1 := by
  have h := born_symplectic_floor_raises_threshold u0 u1 v0 v1 δ hu0 hu1 hv0 hv1 hδ_le hfloor0 hfloor1
  simp only [josephsonEnergyOneThird]
  linarith

/-- **Experimental Falsification Bound on a Hypothetical Born Symplectic Floor**:
    any observation achieving `S_(1,1,1,1/3) = 8/3 - ε` under a universal symplectic floor `δ`
    rigorously enforces `δ⁴ ≤ 6 ε`. -/
theorem born_floor_experimental_upper_bound (u0 u1 v0 v1 : BornVec) (δ ε : ℝ)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1)
    (hδ_le : δ ^ 2 ≤ 1)
    (hfloor0 : δ ^ 2 ≤ (omega u0 (J v0)) ^ 2)
    (hfloor1 : δ ^ 2 ≤ (omega u0 (J v1)) ^ 2)
    (hobs : bornWeightedOneThird u0 u1 v0 v1 = (8 / 3 : ℝ) - ε) :
    δ ^ 4 ≤ 6 * ε := by
  have h := born_symplectic_floor_raises_threshold u0 u1 v0 v1 δ hu0 hu1 hv0 hv1 hδ_le hfloor0 hfloor1
  linarith

end BornQuantumPhysics

#print axioms BornQuantumPhysics.werner_chsh_symplectic_circle
#print axioms BornQuantumPhysics.werner_bell_threshold_iff
#print axioms BornQuantumPhysics.werner_entangled_but_bell_local_window
#print axioms BornQuantumPhysics.thermalVis_entanglement_iff
#print axioms BornQuantumPhysics.thermalVis_bell_iff
#print axioms BornQuantumPhysics.thermal_strict_phase_hierarchy
#print axioms BornQuantumPhysics.thermal_entangled_but_bell_local_phase
#print axioms BornQuantumPhysics.josephson_bias_current_raises_energy
#print axioms BornQuantumPhysics.born_floor_experimental_upper_bound
