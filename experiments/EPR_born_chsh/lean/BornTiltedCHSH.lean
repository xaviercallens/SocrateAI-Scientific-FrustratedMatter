import BornCHSH
import BornTLM
import BornRigidity
import BornUniversalLift

/-!
# BornTiltedCHSH: Tilted CHSH (Non-Zero Marginals), Symplectic Circle & Partial-Entanglement Rigidity

Preregistration: `prereg/P_BORN_TILTED_CHSH.md` (Phase 12).
Prior art (`docs/LITERATURE_2026-12-28_born_chsh_epr.md`):
- Acín–Massar–Pironio (*PRL* 108, 100402, 2012): tilted CHSH `I_α = α⟨A0⟩ + CHSH ≤ √(8 + 2α²)`
  vs classical local bound `2 + |α|`.
- Yang–Navascués (*PRA* 87, 050102(R), 2013) & Bamps–Pironio (*PRA* 91, 052111, 2015):
  self-testing of all pure partially entangled two-qubit states
  `|ψ_θ⟩ = cos θ |00⟩ + sin θ |11⟩` with `cos²(2θ) = 2α² / (4 + α²)`.
- Zhao–Yu (`arXiv:2604.03884`, Apr 2026): Lean 4 formalization of standard (zero-marginal) CHSH rigidity.

Specific Born-geometry contributions certified here (`0 sorry`, zero trigonometry):
1. Classical tilted local bound `|I_α^{cl}| ≤ 2 + |α|` and strict violation `(2 + |α|)² < 8 + 2α²`
   for all `|α| < 2`, vanishing identically at `|α| = 2`.
2. **Tilted Born–Symplectic Complementarity Circle**:
   `I_{α,η}² + I_{α,ω}² ≤ 8 + 2α²` for all `H`-unit vectors with marginal axis `e0 ⊥ Jv0, Jv1`.
3. **Unconditional Tilted Bell–Symplectic Monogamy**:
   `|I_{α,ω}| > 2 + |α| → |I_{α,η}| < 2 + |α|` for ALL `α ∈ ℝ`.
4. **Exact Attainment & Full `SO(2)` Orbit** for every `|α| ≤ 2` and `c² + s² = 1`.
5. **Zero-Sqrt Exact Partial-Entanglement Self-Testing Rigidity**:
   `I_{α,η}² = 8 + 2α²` forces simultaneously:
   - `I_{α,ω} = 0` (symplectic quadrature vanishes),
   - `H v0 v1 = -α² / 4` (Bob's measurement overlap uniquely fixed),
   - `H u0 u1 = 0` (Alice's observables orthogonal for all `α ∈ ℝ`),
   - `(4 + α²) * (H u0 e0)² = 2 * α²` (exact Schmidt parameter `cos²(2θ)` of `|ψ_θ⟩`).
-/

namespace BornTiltedCHSH

open BornCHSH BornTLM BornRigidity BornUniversalLift

/-!
## Part 1: Classical Tilted CHSH Bound & Strict Gap on `|α| < 2`
-/

/-- Classical tilted CHSH functional with Alice marginal `α * spin a0`. -/
def tiltedClassical (α : ℝ) (a0 a1 b0 b1 : Bool) : ℝ :=
  α * (spin a0 : ℝ) + (chshClassical a0 a1 b0 b1 : ℝ)

/-- Classical local bound: `|I_α^{cl}| ≤ 2 + |α|` for all local hidden-variable signs. -/
theorem tilted_classical_bound (α : ℝ) (a0 a1 b0 b1 : Bool) :
    |tiltedClassical α a0 a1 b0 b1| ≤ 2 + |α| := by
  have hcl := chsh_classical_bound a0 a1 b0 b1
  have hclR : |(chshClassical a0 a1 b0 b1 : ℝ)| ≤ 2 := by
    rw [abs_le]
    exact ⟨by exact_mod_cast hcl.1, by exact_mod_cast hcl.2⟩
  have hs : |(spin a0 : ℝ)| = 1 := by
    cases a0 <;> simp [spin]
  have htri : |α * (spin a0 : ℝ) + (chshClassical a0 a1 b0 b1 : ℝ)| ≤
      |α * (spin a0 : ℝ)| + |(chshClassical a0 a1 b0 b1 : ℝ)| := abs_add_le _ _
  rw [abs_mul, hs, mul_one] at htri
  rw [tiltedClassical]
  linarith

/-- Strict quantum/Born violation over classical `2 + |α|` for all `|α| < 2`,
    with exact algebraic gap `(8 + 2α²) - (2 + |α|)² = (2 - |α|)² > 0`. -/
theorem tilted_quantum_beats_classical (α : ℝ) (hα : |α| < 2) :
    (2 + |α|) ^ 2 < 8 + 2 * α ^ 2 := by
  have hsq : |α| ^ 2 = α ^ 2 := sq_abs α
  nlinarith [sq_pos_of_pos (sub_pos.mpr hα)]

/-- Exact collapse of quantum advantage at the critical tilt `|α| = 2`: `8 + 2α² = (2 + |α|)² = 16`. -/
theorem tilted_advantage_vanishes_at_two (α : ℝ) (hα : |α| = 2) :
    8 + 2 * α ^ 2 = (2 + |α|) ^ 2 := by
  have hsq : |α| ^ 2 = α ^ 2 := sq_abs α
  nlinarith

/-!
## Part 2: Born Tilted CHSH Functionals, Complementarity Circle & Monogamy
-/

/-- Born real tilted CHSH functional with marginal axis `e0` (`⟨A0⟩ = H(u0, e0) = η(u0, J e0)`). -/
def bornTiltedCHSH (α : ℝ) (u0 u1 v0 v1 e0 : BornVec) : ℝ :=
  α * H u0 e0 + bornCHSHOf u0 u1 v0 v1

/-- Born symplectic tilted CHSH partner `I_{α,ω} = α·ω(u0, e0) + S_ω(u0, u1, v0, v1)`. -/
def bornTiltedSympCHSH (α : ℝ) (u0 u1 v0 v1 e0 : BornVec) : ℝ :=
  α * omega u0 e0 + bornSympCHSH u0 u1 v0 v1

private theorem bornTiltedCHSH_eq_H_split (α : ℝ) (u0 u1 v0 v1 e0 : BornVec) :
    bornTiltedCHSH α u0 u1 v0 v1 e0 =
      H u0 (add (smul α e0) (add (J v0) (J v1))) + H u1 (sub (J v0) (J v1)) := by
  simp [bornTiltedCHSH, bornCHSHOf, eta, H, J, add, sub, smul, dot2]; ring

private theorem bornTiltedSympCHSH_eq_omega_split (α : ℝ) (u0 u1 v0 v1 e0 : BornVec) :
    bornTiltedSympCHSH α u0 u1 v0 v1 e0 =
      omega u0 (add (smul α e0) (add (J v0) (J v1))) + omega u1 (sub (J v0) (J v1)) := by
  simp [bornTiltedSympCHSH, bornSympCHSH, omega, J, add, sub, smul, dot2]; ring

private theorem H_tilted_wp_norm (α : ℝ) (v0 v1 e0 : BornVec)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) (he0 : H e0 e0 = 1)
    (ho0 : H e0 (J v0) = 0) (ho1 : H e0 (J v1) = 0) :
    H (add (smul α e0) (add (J v0) (J v1))) (add (smul α e0) (add (J v0) (J v1))) =
      α ^ 2 + 2 + 2 * H v0 v1 := by
  have h1 : H (add (smul α e0) (add (J v0) (J v1))) (add (smul α e0) (add (J v0) (J v1))) =
      α ^ 2 * H e0 e0 + 2 * α * (H e0 (J v0) + H e0 (J v1)) +
        H (J v0) (J v0) + H (J v1) (J v1) + 2 * H (J v0) (J v1) := by
    simp [H, add, smul, dot2]; ring
  rw [h1, he0, ho0, ho1, H_J_invariant, H_J_invariant, H_J_invariant, hv0, hv1]
  ring

private theorem H_tilted_wm_norm (v0 v1 : BornVec)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    H (sub (J v0) (J v1)) (sub (J v0) (J v1)) = 2 - 2 * H v0 v1 := by
  have h1 : H (sub (J v0) (J v1)) (sub (J v0) (J v1)) =
      H (J v0) (J v0) + H (J v1) (J v1) - 2 * H (J v0) (J v1) := by
    simp [H, sub, dot2]; ring
  rw [h1, H_J_invariant, H_J_invariant, H_J_invariant, hv0, hv1]
  ring

/-- **Tilted Born–Symplectic Complementarity Circle**:
    For every `α ∈ ℝ` and all `H`-unit vectors with `H e0 (J v0) = H e0 (J v1) = 0`,
    `I_{α,η}² + I_{α,ω}² ≤ 8 + 2α²`. -/
theorem born_tilted_chsh_symplectic_circle (α : ℝ) (u0 u1 v0 v1 e0 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) (he0 : H e0 e0 = 1)
    (ho0 : H e0 (J v0) = 0) (ho1 : H e0 (J v1) = 0) :
    (bornTiltedCHSH α u0 u1 v0 v1 e0) ^ 2 + (bornTiltedSympCHSH α u0 u1 v0 v1 e0) ^ 2 ≤
      8 + 2 * α ^ 2 := by
  set wp := add (smul α e0) (add (J v0) (J v1))
  set wm := sub (J v0) (J v1)
  have hcs0 := H_omega_cauchy_schwarz_sq u0 wp
  have hcs1 := H_omega_cauchy_schwarz_sq u1 wm
  rw [hu0, one_mul] at hcs0
  rw [hu1, one_mul] at hcs1
  have hwp := H_tilted_wp_norm α v0 v1 e0 hv0 hv1 he0 ho0 ho1
  have hwm := H_tilted_wm_norm v0 v1 hv0 hv1
  rw [bornTiltedCHSH_eq_H_split, bornTiltedSympCHSH_eq_omega_split]
  nlinarith [sq_nonneg (H u0 wp - H u1 wm), sq_nonneg (omega u0 wp - omega u1 wm)]

/-- **Tilted CHSH Tsirelson Bound** (Acín–Massar–Pironio): `I_{α,η}² ≤ 8 + 2α²`. -/
theorem born_tilted_chsh_tsirelson_sq_bound (α : ℝ) (u0 u1 v0 v1 e0 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) (he0 : H e0 e0 = 1)
    (ho0 : H e0 (J v0) = 0) (ho1 : H e0 (J v1) = 0) :
    (bornTiltedCHSH α u0 u1 v0 v1 e0) ^ 2 ≤ 8 + 2 * α ^ 2 := by
  have hc := born_tilted_chsh_symplectic_circle α u0 u1 v0 v1 e0 hu0 hu1 hv0 hv1 he0 ho0 ho1
  nlinarith [sq_nonneg (bornTiltedSympCHSH α u0 u1 v0 v1 e0)]

/-- **Unconditional Tilted Bell–Symplectic Monogamy**:
    For EVERY `α ∈ ℝ`, violating the classical tilted bound in the symplectic quadrature
    (`|I_{α,ω}| > 2 + |α|`) strictly forbids violating it in the primary quadrature (`|I_{α,η}| < 2 + |α|`). -/
theorem born_tilted_chsh_monogamy (α : ℝ) (u0 u1 v0 v1 e0 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) (he0 : H e0 e0 = 1)
    (ho0 : H e0 (J v0) = 0) (ho1 : H e0 (J v1) = 0)
    (hω : 2 + |α| < |bornTiltedSympCHSH α u0 u1 v0 v1 e0|) :
    |bornTiltedCHSH α u0 u1 v0 v1 e0| < 2 + |α| := by
  have hc := born_tilted_chsh_symplectic_circle α u0 u1 v0 v1 e0 hu0 hu1 hv0 hv1 he0 ho0 ho1
  have hL : 0 ≤ 2 + |α| := by positivity
  have hαsq : |α| ^ 2 = α ^ 2 := sq_abs α
  have hmono : 8 + 2 * α ^ 2 ≤ 2 * (2 + |α|) ^ 2 := by nlinarith [abs_nonneg α]
  have hωsq : (2 + |α|) ^ 2 < (bornTiltedSympCHSH α u0 u1 v0 v1 e0) ^ 2 := by
    have := sq_abs (bornTiltedSympCHSH α u0 u1 v0 v1 e0)
    nlinarith
  have hηsq : |bornTiltedCHSH α u0 u1 v0 v1 e0| ^ 2 < (2 + |α|) ^ 2 := by
    rw [sq_abs]; linarith
  nlinarith [abs_nonneg (bornTiltedCHSH α u0 u1 v0 v1 e0)]

/-!
## Part 3: Exact Attainment & Full `SO(2)` Circle Orbit for All `|α| ≤ 2`
-/

/-- Exact `SO(2)` rotation law for the tilted Born functionals under `rotCS c s` on Alice. -/
theorem bornTiltedCHSH_rotCS (α c s : ℝ) (u0 u1 v0 v1 e0 : BornVec) :
    bornTiltedCHSH α (rotCS c s u0) (rotCS c s u1) v0 v1 e0 =
      c * bornTiltedCHSH α u0 u1 v0 v1 e0 + s * bornTiltedSympCHSH α u0 u1 v0 v1 e0 := by
  simp [bornTiltedCHSH, bornTiltedSympCHSH, bornCHSHOf, bornSympCHSH,
        rotCS, eta, omega, H, I_born, J, add, smul, dot2]; ring

theorem bornTiltedSympCHSH_rotCS (α c s : ℝ) (u0 u1 v0 v1 e0 : BornVec) :
    bornTiltedSympCHSH α (rotCS c s u0) (rotCS c s u1) v0 v1 e0 =
      c * bornTiltedSympCHSH α u0 u1 v0 v1 e0 - s * bornTiltedCHSH α u0 u1 v0 v1 e0 := by
  simp [bornTiltedCHSH, bornTiltedSympCHSH, bornCHSHOf, bornSympCHSH,
        rotCS, eta, omega, H, I_born, J, add, smul, dot2]; ring

/-- **Exact Attainment of Tilted Tsirelson Bound `√(8 + 2α²)` and Full `SO(2)` Orbit**:
    For every `|α| ≤ 2` and `c² + s² = 1`, explicit `H`-unit vectors in `BornVec` attain
    `(I_{α,η}, I_{α,ω}) = (c·√(8 + 2α²), -s·√(8 + 2α²))`. -/
theorem born_tilted_chsh_circle_attained (α c s : ℝ) (hα : α ^ 2 ≤ 4) (hcs : c ^ 2 + s ^ 2 = 1) :
    ∃ u0 u1 v0 v1 e0 : BornVec,
      H u0 u0 = 1 ∧ H u1 u1 = 1 ∧ H v0 v0 = 1 ∧ H v1 v1 = 1 ∧ H e0 e0 = 1 ∧
      H e0 (J v0) = 0 ∧ H e0 (J v1) = 0 ∧
      bornTiltedCHSH α u0 u1 v0 v1 e0 = c * Real.sqrt (8 + 2 * α ^ 2) ∧
      bornTiltedSympCHSH α u0 u1 v0 v1 e0 = -s * Real.sqrt (8 + 2 * α ^ 2) := by
  set cm := Real.sqrt ((4 - α ^ 2) / 8)
  set sm := Real.sqrt ((4 + α ^ 2) / 8)
  set R := Real.sqrt ((4 + α ^ 2) / 2)
  have hcm_sq : cm ^ 2 = (4 - α ^ 2) / 8 := Real.sq_sqrt (by linarith)
  have hsm_sq : sm ^ 2 = (4 + α ^ 2) / 8 := Real.sq_sqrt (by positivity)
  have hR_pos : 0 < R := Real.sqrt_pos.mpr (by positivity)
  have hR_ne : R ≠ 0 := ne_of_gt hR_pos
  have hR_sq : R ^ 2 = (4 + α ^ 2) / 2 := Real.sq_sqrt (by positivity)
  have h2R_eq : 2 * R = Real.sqrt (8 + 2 * α ^ 2) := by
    have h1 : (2 * R) ^ 2 = 8 + 2 * α ^ 2 := by nlinarith
    have h2 : 0 ≤ 2 * R := by linarith
    rw [← Real.sqrt_sq h2, h1]
  have h2sm_eq : 2 * sm = R := by
    have h1 : (2 * sm) ^ 2 = (4 + α ^ 2) / 2 := by nlinarith
    have h2 : 0 ≤ 2 * sm := by positivity
    rw [← Real.sqrt_sq h2, h1]
  let e0 : BornVec := ⟨(0, 1), (0, 0)⟩
  let v0 : BornVec := ⟨(sm, 0), (cm, 0)⟩
  let v1 : BornVec := ⟨(-sm, 0), (cm, 0)⟩
  let u0_base : BornVec := ⟨(2 * cm / R, α / R), (0, 0)⟩
  let u1_base : BornVec := ⟨(0, 0), (1, 0)⟩
  have hu0b : H u0_base u0_base = 1 := by
    simp only [H, u0_base, dot2]
    field_simp
    nlinarith
  have hu1b : H u1_base u1_base = 1 := by simp [H, u1_base, dot2]
  have hv0 : H v0 v0 = 1 := by simp only [H, v0, dot2]; nlinarith
  have hv1 : H v1 v1 = 1 := by simp only [H, v1, dot2]; nlinarith
  have he0 : H e0 e0 = 1 := by simp [H, e0, dot2]
  have ho0 : H e0 (J v0) = 0 := by simp [H, J, e0, v0, dot2]
  have ho1 : H e0 (J v1) = 0 := by simp [H, J, e0, v1, dot2]
  have hηb : bornTiltedCHSH α u0_base u1_base v0 v1 e0 = Real.sqrt (8 + 2 * α ^ 2) := by
    have hcalc : bornTiltedCHSH α u0_base u1_base v0 v1 e0 =
        (α ^ 2 + 4 * cm ^ 2) / R + 2 * sm := by
      simp only [bornTiltedCHSH, bornCHSHOf, eta, H, u0_base, u1_base, v0, v1, e0, dot2]
      ring
    have hnum : (α ^ 2 + 4 * cm ^ 2) / R = R := by
      field_simp
      nlinarith
    rw [hcalc, hnum, h2sm_eq, ← h2R_eq]; ring
  have hωb : bornTiltedSympCHSH α u0_base u1_base v0 v1 e0 = 0 := by
    simp [bornTiltedSympCHSH, bornSympCHSH, omega, J, u0_base, u1_base, v0, v1, e0, dot2]
  refine ⟨rotCS c s u0_base, rotCS c s u1_base, v0, v1, e0,
    rotCS_unit c s u0_base hcs hu0b, rotCS_unit c s u1_base hcs hu1b,
    hv0, hv1, he0, ho0, ho1, ?_, ?_⟩
  · rw [bornTiltedCHSH_rotCS, hηb, hωb]; ring
  · rw [bornTiltedSympCHSH_rotCS, hηb, hωb]; ring

/-!
## Part 4: Zero-Sqrt Exact Partial-Entanglement Self-Testing Rigidity
-/

private theorem H_zero_eq_zero {z : BornVec} (hz : H z z = 0) :
    z.x.1 = 0 ∧ z.x.2 = 0 ∧ z.xt.1 = 0 ∧ z.xt.2 = 0 := by
  simp only [H, dot2] at hz
  refine ⟨?_, ?_, ?_, ?_⟩ <;>
    nlinarith [sq_nonneg z.x.1, sq_nonneg z.x.2, sq_nonneg z.xt.1, sq_nonneg z.xt.2]

private theorem H_cauchy_eq_smul (u w : BornVec) (hu : H u u = 1) (heq : (H u w) ^ 2 = H w w) :
    smul (H u w) u = w := by
  set z := sub (smul (H u w) u) w
  have hz : H z z = 0 := by
    have h1 : H z z = (H u w) ^ 2 * H u u - 2 * (H u w) * H u w + H w w := by
      simp [z, H, sub, smul, dot2]; ring
    rw [h1, hu]; linarith
  obtain ⟨h1, h2, h3, h4⟩ := H_zero_eq_zero hz
  simp only [z, sub, smul] at h1 h2 h3 h4
  cases u with | mk ux uxt =>
  cases w with | mk wx wxt =>
  cases ux with | mk ux1 ux2 =>
  cases uxt with | mk uxt1 uxt2 =>
  cases wx with | mk wx1 wx2 =>
  cases wxt with | mk wxt1 wxt2 =>
  simp only [smul]
  refine congrArg₂ BornVec.mk (Prod.ext ?_ ?_) (Prod.ext ?_ ?_) <;> linarith

/-- **Exact Tilted CHSH Partial-Entanglement Self-Testing Rigidity**:
    Saturating `I_{α,η}² = 8 + 2α²` uniquely certifies:
    1. Symplectic quadrature vanishing: `I_{α,ω} = 0`,
    2. Bob's measurement overlap: `H v0 v1 = -α² / 4`,
    3. Alice's observable orthogonality: `H u0 u1 = 0` (for ALL `α ∈ ℝ`),
    4. Exact Acín–Massar–Pironio Schmidt marginal: `(4 + α²) * (H u0 e0)² = 2 * α²`
       (i.e. `H(u0, e0)² = 2α² / (4 + α²) = cos²(2θ)` for `|ψ_θ⟩ = cos θ |00⟩ + sin θ |11⟩`). -/
theorem born_tilted_chsh_exact_rigidity (α : ℝ) (u0 u1 v0 v1 e0 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) (he0 : H e0 e0 = 1)
    (ho0 : H e0 (J v0) = 0) (ho1 : H e0 (J v1) = 0)
    (hsat : (bornTiltedCHSH α u0 u1 v0 v1 e0) ^ 2 = 8 + 2 * α ^ 2) :
    bornTiltedSympCHSH α u0 u1 v0 v1 e0 = 0 ∧
    H v0 v1 = -(α ^ 2 / 4) ∧
    H u0 u1 = 0 ∧
    (4 + α ^ 2) * (H u0 e0) ^ 2 = 2 * α ^ 2 := by
  have hcirc := born_tilted_chsh_symplectic_circle α u0 u1 v0 v1 e0 hu0 hu1 hv0 hv1 he0 ho0 ho1
  have hω0 : bornTiltedSympCHSH α u0 u1 v0 v1 e0 = 0 := by
    nlinarith [sq_nonneg (bornTiltedSympCHSH α u0 u1 v0 v1 e0)]
  set wp := add (smul α e0) (add (J v0) (J v1))
  set wm := sub (J v0) (J v1)
  have hcs0 := H_cauchy_schwarz_sq u0 wp
  have hcs1 := H_cauchy_schwarz_sq u1 wm
  rw [hu0, one_mul] at hcs0
  rw [hu1, one_mul] at hcs1
  have hwp := H_tilted_wp_norm α v0 v1 e0 hv0 hv1 he0 ho0 ho1
  have hwm := H_tilted_wm_norm v0 v1 hv0 hv1
  have hsplit := bornTiltedCHSH_eq_H_split α u0 u1 v0 v1 e0
  rw [hsplit] at hsat
  have hcs0_eq : (H u0 wp) ^ 2 = H wp wp := by
    nlinarith [sq_nonneg (H u0 wp - H u1 wm)]
  have hcs1_eq : (H u1 wm) ^ 2 = H wm wm := by
    nlinarith [sq_nonneg (H u0 wp - H u1 wm)]
  have hsame : H u0 wp = H u1 wm := by
    nlinarith [sq_nonneg (H u0 wp - H u1 wm)]
  have hnorm_eq : H wp wp = H wm wm := by
    nlinarith
  have hbob : H v0 v1 = -(α ^ 2 / 4) := by linarith
  have hwp_val : H wp wp = (4 + α ^ 2) / 2 := by linarith
  have hwm_val : H wm wm = (4 + α ^ 2) / 2 := by linarith
  have hsmul0 : smul (H u0 wp) u0 = wp := H_cauchy_eq_smul u0 wp hu0 hcs0_eq
  have hsmul1 : smul (H u1 wm) u1 = wm := H_cauchy_eq_smul u1 wm hu1 hcs1_eq
  have h_wp_e0 : H wp e0 = α := by
    have h1 : H wp e0 = α * H e0 e0 + H e0 (J v0) + H e0 (J v1) := by
      simp [wp, H, add, smul, dot2]; ring
    rw [h1, he0, ho0, ho1]; ring
  have h_u0_e0_lin : H u0 wp * H u0 e0 = α := by
    have h1 : H (smul (H u0 wp) u0) e0 = H u0 wp * H u0 e0 := by
      simp [H, smul, dot2]; ring
    rw [← h1, hsmul0, h_wp_e0]
  have hschmidt : (4 + α ^ 2) * (H u0 e0) ^ 2 = 2 * α ^ 2 := by
    have hsq : (H u0 wp) ^ 2 * (H u0 e0) ^ 2 = α ^ 2 := by
      calc (H u0 wp) ^ 2 * (H u0 e0) ^ 2 = (H u0 wp * H u0 e0) ^ 2 := by ring
        _ = α ^ 2 := by rw [h_u0_e0_lin]
    rw [hcs0_eq, hwp_val] at hsq
    linarith
  have h_wp_wm : H wp wm = 0 := by
    have h1 : H wp wm = α * (H e0 (J v0) - H e0 (J v1)) +
        (H (J v0) (J v0) - H (J v1) (J v1)) := by
      simp [wp, wm, H, add, sub, smul, dot2]; ring
    rw [h1, ho0, ho1, H_J_invariant, H_J_invariant, hv0, hv1]; ring
  have h_u0_u1_lin : H u0 wp * H u1 wm * H u0 u1 = 0 := by
    have h1 : H (smul (H u0 wp) u0) (smul (H u1 wm) u1) = H u0 wp * H u1 wm * H u0 u1 := by
      simp [H, smul, dot2]; ring
    rw [← h1, hsmul0, hsmul1, h_wp_wm]
  have hprod_ne : H u0 wp * H u1 wm ≠ 0 := by
    have hsq_pos : 0 < (H u0 wp * H u1 wm) ^ 2 := by
      have : (H u0 wp * H u1 wm) ^ 2 = ((4 + α ^ 2) / 2) ^ 2 := by
        calc (H u0 wp * H u1 wm) ^ 2 = (H u0 wp) ^ 2 * (H u1 wm) ^ 2 := by ring
          _ = H wp wp * H wm wm := by rw [hcs0_eq, hcs1_eq]
          _ = ((4 + α ^ 2) / 2) ^ 2 := by rw [hwp_val, hwm_val]; ring
      rw [this]; positivity
    intro h0; rw [h0] at hsq_pos; norm_num at hsq_pos
  have halice : H u0 u1 = 0 := (mul_eq_zero.mp h_u0_u1_lin).resolve_left hprod_ne
  exact ⟨hω0, hbob, halice, hschmidt⟩

end BornTiltedCHSH

/-!
# Axiom Audit (must list only standard Lean axioms: propext, Classical.choice, Quot.sound)
-/
#print axioms BornTiltedCHSH.tilted_classical_bound
#print axioms BornTiltedCHSH.tilted_quantum_beats_classical
#print axioms BornTiltedCHSH.tilted_advantage_vanishes_at_two
#print axioms BornTiltedCHSH.born_tilted_chsh_symplectic_circle
#print axioms BornTiltedCHSH.born_tilted_chsh_tsirelson_sq_bound
#print axioms BornTiltedCHSH.born_tilted_chsh_monogamy
#print axioms BornTiltedCHSH.born_tilted_chsh_circle_attained
#print axioms BornTiltedCHSH.born_tilted_chsh_exact_rigidity
