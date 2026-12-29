import BornCHSH
import BornTLM
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-!
# BornRigidity: Born–Symplectic CHSH Complementarity Circle & Self-Testing Rigidity

Preregistration: `prereg/P_BORN_RIGIDITY_COMPLEMENTARITY.md` (Phase 9).
Literature positioning (`docs/LITERATURE_2026-12-28_born_chsh_epr.md`):
- Self-testing rigidity of Tsirelson's bound and asymmetric CHSH: Tsirelson (1987),
  Mayers–Yao (2004), Woodhead–Acín–Pironio (*Quantum* 5, 443, 2021),
  Wooltorton–Brown–Colbeck (PRL 132, 210802, 2024), Barizien–Bancal (PRL 133, 010201, 2024).
- Specific Born-geometry contributions in this module:
  1. Exact Born–Symplectic CHSH complementarity circle `S_η² + S_ω² ≤ 8` (and asymmetric
     `S_{η,β}² + S_{ω,β}² ≤ 4(1 + β²)`), attained on the entire circle `(2√2 cos θ, 2√2 sin θ)`.
  2. Bell–Symplectic monogamy: `|S_ω| > 2 → |S_η| < 2`.
  3. Zero-sqrt quantitative self-testing bounds `S_η² + 2 H(v0,v1)² ≤ 8` and
     `S_η² + 2 H(u0,u1)² ≤ 8`, plus exact rigidity for all `β ∈ ℝ`.
-/

namespace BornRigidity

open BornCHSH BornTLM

/-- Symplectic CHSH functional `S_ω = ω(u0, Jv0) + ω(u0, Jv1) + ω(u1, Jv0) - ω(u1, Jv1)`. -/
def bornSympCHSH (u0 u1 v0 v1 : BornVec) : ℝ :=
  omega u0 (J v0) + omega u0 (J v1) + omega u1 (J v0) - omega u1 (J v1)

/-- Asymmetric symplectic CHSH functional `S_{ω,β}`. -/
def bornAsymSympCHSH (β : ℝ) (u0 u1 v0 v1 : BornVec) : ℝ :=
  β * omega u0 (J v0) + β * omega u0 (J v1) + omega u1 (J v0) - omega u1 (J v1)

private theorem bornSympCHSH_eq_omega_split (u0 u1 v0 v1 : BornVec) :
    bornSympCHSH u0 u1 v0 v1 =
      omega u0 (add (J v0) (J v1)) + omega u1 (sub (J v0) (J v1)) := by
  simp [bornSympCHSH, omega, add, sub, J, dot2]; ring

private theorem bornAsymSympCHSH_eq_omega_split (β : ℝ) (u0 u1 v0 v1 : BornVec) :
    bornAsymSympCHSH β u0 u1 v0 v1 =
      β * omega u0 (add (J v0) (J v1)) + omega u1 (sub (J v0) (J v1)) := by
  simp [bornAsymSympCHSH, omega, add, sub, J, dot2]; ring

private theorem bornAsymCHSH_eq_H_split (β : ℝ) (u0 u1 v0 v1 : BornVec) :
    bornAsymCHSH β u0 u1 v0 v1 =
      β * H u0 (add (J v0) (J v1)) + H u1 (sub (J v0) (J v1)) := by
  simp [bornAsymCHSH, eta, H, add, sub, J, dot2]; ring

/-!
## Part 1: Born–Symplectic CHSH Complementarity Circle & Monogamy
-/

/-- **Born–Symplectic CHSH Complementarity Circle**: `S_η² + S_ω² ≤ 8` for all `H`-unit vectors. -/
theorem born_chsh_symplectic_circle (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    (bornCHSHOf u0 u1 v0 v1) ^ 2 + (bornSympCHSH u0 u1 v0 v1) ^ 2 ≤ 8 := by
  set wp := add (J v0) (J v1)
  set wm := sub (J v0) (J v1)
  have hcs0 := H_omega_cauchy_schwarz_sq u0 wp
  have hcs1 := H_omega_cauchy_schwarz_sq u1 wm
  rw [hu0, one_mul] at hcs0
  rw [hu1, one_mul] at hcs1
  have hpara : H wp wp + H wm wm = 4 := by
    have hp := H_parallelogram (J v0) (J v1)
    rw [H_J_invariant, H_J_invariant, hv0, hv1] at hp; linarith
  rw [bornCHSHOf_eq_H_split, bornSympCHSH_eq_omega_split]
  nlinarith [sq_nonneg (H u0 wp - H u1 wm), sq_nonneg (omega u0 wp - omega u1 wm)]

/-- **Asymmetric Born–Symplectic Complementarity Circle**: `S_{η,β}² + S_{ω,β}² ≤ 4(1 + β²)`. -/
theorem born_asym_chsh_symplectic_circle (β : ℝ) (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    (bornAsymCHSH β u0 u1 v0 v1) ^ 2 + (bornAsymSympCHSH β u0 u1 v0 v1) ^ 2 ≤
      4 * (1 + β ^ 2) := by
  set wp := add (J v0) (J v1)
  set wm := sub (J v0) (J v1)
  have hcs0 := H_omega_cauchy_schwarz_sq u0 wp
  have hcs1 := H_omega_cauchy_schwarz_sq u1 wm
  rw [hu0, one_mul] at hcs0
  rw [hu1, one_mul] at hcs1
  have hpara : H wp wp + H wm wm = 4 := by
    have hp := H_parallelogram (J v0) (J v1)
    rw [H_J_invariant, H_J_invariant, hv0, hv1] at hp; linarith
  rw [bornAsymCHSH_eq_H_split, bornAsymSympCHSH_eq_omega_split]
  have h1 : (β * H u0 wp + H u1 wm) ^ 2 ≤ (β ^ 2 + 1) * ((H u0 wp) ^ 2 + (H u1 wm) ^ 2) := by
    nlinarith [sq_nonneg (β * H u1 wm - H u0 wp)]
  have h2 : (β * omega u0 wp + omega u1 wm) ^ 2 ≤
      (β ^ 2 + 1) * ((omega u0 wp) ^ 2 + (omega u1 wm) ^ 2) := by
    nlinarith [sq_nonneg (β * omega u1 wm - omega u0 wp)]
  nlinarith [sq_nonneg β]

/-- **Bell–Symplectic Monogamy**: symplectic CHSH violation (`|S_ω| > 2`) forbids Bell violation (`|S_η| < 2`). -/
theorem born_symplectic_nonlocality_monogamy (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1)
    (hω : 2 < |bornSympCHSH u0 u1 v0 v1|) :
    |bornCHSHOf u0 u1 v0 v1| < 2 := by
  have hcirc := born_chsh_symplectic_circle u0 u1 v0 v1 hu0 hu1 hv0 hv1
  have hω_sq : 4 < (bornSympCHSH u0 u1 v0 v1) ^ 2 := by
    have := sq_abs (bornSympCHSH u0 u1 v0 v1)
    nlinarith
  have hη_sq : (bornCHSHOf u0 u1 v0 v1) ^ 2 < 4 := by linarith
  have habs_sq : |bornCHSHOf u0 u1 v0 v1| ^ 2 < 4 := by rwa [sq_abs]
  nlinarith [abs_nonneg (bornCHSHOf u0 u1 v0 v1)]

/-- **Exact Attainment on the Full Complementarity Circle**: every angle `θ ∈ ℝ` achieves
    `S_η = 2√2 cos θ` and `S_ω = 2√2 sin θ` (`S_η² + S_ω² = 8`). -/
theorem born_chsh_symplectic_circle_attained (θ : ℝ) :
    ∃ u0 u1 v0 v1 : BornVec,
      H u0 u0 = 1 ∧ H u1 u1 = 1 ∧ H v0 v0 = 1 ∧ H v1 v1 = 1 ∧
      bornCHSHOf u0 u1 v0 v1 = 2 * Real.sqrt 2 * Real.cos θ ∧
      bornSympCHSH u0 u1 v0 v1 = 2 * Real.sqrt 2 * Real.sin θ := by
  have hcs : Real.cos θ ^ 2 + Real.sin θ ^ 2 = 1 := Real.cos_sq_add_sin_sq θ
  have hs2 : Real.sqrt 2 ≠ 0 := by positivity
  have hsq2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  refine ⟨⟨(Real.cos θ, 0), (-Real.sin θ, 0)⟩,
          ⟨(0, Real.cos θ), (0, -Real.sin θ)⟩,
          ⟨(0, 0), (1 / Real.sqrt 2, 1 / Real.sqrt 2)⟩,
          ⟨(0, 0), (1 / Real.sqrt 2, -1 / Real.sqrt 2)⟩,
          ?_, ?_, ?_, ?_, ?_, ?_⟩
  · simp [H, dot2]; linarith
  · simp [H, dot2]; linarith
  · simp [H, dot2]; field_simp; linarith
  · simp [H, dot2]; field_simp; linarith
  · simp [bornCHSHOf, eta, dot2]; field_simp; rw [hsq2]; ring
  · simp [bornSympCHSH, omega, J, dot2]; field_simp; rw [hsq2]; ring

/-!
## Part 2: Quantitative Robust Self-Testing Rigidity (Zero Square Roots)
-/

private theorem H_add_sub_unit (a b : BornVec) (ha : H a a = 1) (hb : H b b = 1) :
    H (add a b) (add a b) = 2 + 2 * H a b ∧ H (sub a b) (sub a b) = 2 - 2 * H a b := by
  have h1 : H (add a b) (add a b) = H a a + 2 * H a b + H b b := by
    simp [H, add, dot2]; ring
  have h2 : H (sub a b) (sub a b) = H a a - 2 * H a b + H b b := by
    simp [H, sub, dot2]; ring
  exact ⟨by linarith, by linarith⟩

/-- **Quantitative Bob Self-Testing Bound**: `S_η² + 2 H(v0, v1)² ≤ 8`. -/
theorem born_tsirelson_bob_orthogonality_bound (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    (bornCHSHOf u0 u1 v0 v1) ^ 2 + 2 * (H v0 v1) ^ 2 ≤ 8 := by
  set wp := add (J v0) (J v1)
  set wm := sub (J v0) (J v1)
  have hj0 : H (J v0) (J v0) = 1 := by rw [H_J_invariant]; exact hv0
  have hj1 : H (J v1) (J v1) = 1 := by rw [H_J_invariant]; exact hv1
  obtain ⟨hwp, hwm⟩ := H_add_sub_unit (J v0) (J v1) hj0 hj1
  rw [H_J_invariant] at hwp hwm
  have hx : (H u0 wp) ^ 2 ≤ 2 + 2 * H v0 v1 := by
    have h := H_cauchy_schwarz_sq u0 wp; rw [hu0, one_mul, hwp] at h; exact h
  have hy : (H u1 wm) ^ 2 ≤ 2 - 2 * H v0 v1 := by
    have h := H_cauchy_schwarz_sq u1 wm; rw [hu1, one_mul, hwm] at h; exact h
  have hc : (H v0 v1) ^ 2 ≤ 1 := by
    have h := H_cauchy_schwarz_sq v0 v1; rw [hv0, hv1, one_mul] at h; exact h
  have hprod_sq : (H u0 wp * H u1 wm) ^ 2 ≤ (2 - (H v0 v1) ^ 2) ^ 2 := by
    have hmul : (H u0 wp) ^ 2 * (H u1 wm) ^ 2 ≤ (2 + 2 * H v0 v1) * (2 - 2 * H v0 v1) :=
      mul_le_mul hx hy (sq_nonneg _) (by linarith [sq_nonneg (H u0 wp)])
    have hpol : (2 + 2 * H v0 v1) * (2 - 2 * H v0 v1) ≤ (2 - (H v0 v1) ^ 2) ^ 2 := by
      nlinarith [sq_nonneg ((H v0 v1) ^ 2)]
    linarith [show (H u0 wp * H u1 wm) ^ 2 = (H u0 wp) ^ 2 * (H u1 wm) ^ 2 by ring]
  have hprod : H u0 wp * H u1 wm ≤ 2 - (H v0 v1) ^ 2 := by
    nlinarith [sq_nonneg (H v0 v1)]
  rw [bornCHSHOf_eq_H_split]
  nlinarith

/-- Symmetry of `bornCHSHOf` under swapping Alice and Bob (`η(u, v) = η(v, u)`). -/
theorem bornCHSHOf_swap (u0 u1 v0 v1 : BornVec) :
    bornCHSHOf u0 u1 v0 v1 = bornCHSHOf v0 v1 u0 u1 := by
  simp [bornCHSHOf, eta, dot2]; ring

/-- **Quantitative Alice Self-Testing Bound**: `S_η² + 2 H(u0, u1)² ≤ 8`. -/
theorem born_tsirelson_alice_orthogonality_bound (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    (bornCHSHOf u0 u1 v0 v1) ^ 2 + 2 * (H u0 u1) ^ 2 ≤ 8 := by
  rw [bornCHSHOf_swap]
  exact born_tsirelson_bob_orthogonality_bound v0 v1 u0 u1 hv0 hv1 hu0 hu1

/-- **Exact Tsirelson Self-Testing Rigidity**: `S_η² = 8` simultaneously forces
    `H u0 u1 = 0`, `H v0 v1 = 0`, and `S_ω = 0`. -/
theorem born_tsirelson_exact_rigidity (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1)
    (hsat : (bornCHSHOf u0 u1 v0 v1) ^ 2 = 8) :
    H u0 u1 = 0 ∧ H v0 v1 = 0 ∧ bornSympCHSH u0 u1 v0 v1 = 0 := by
  have ha := born_tsirelson_alice_orthogonality_bound u0 u1 v0 v1 hu0 hu1 hv0 hv1
  have hb := born_tsirelson_bob_orthogonality_bound u0 u1 v0 v1 hu0 hu1 hv0 hv1
  have hc := born_chsh_symplectic_circle u0 u1 v0 v1 hu0 hu1 hv0 hv1
  exact ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-!
## Part 3: Full Asymmetric CHSH Self-Testing Rigidity (Woodhead–Acín–Pironio / Wooltorton–Brown–Colbeck)
-/

private theorem H_zero_left {r w : BornVec} (hr : H r r = 0) : H r w = 0 := by
  have h := H_cauchy_schwarz_sq r w
  rw [hr, zero_mul] at h
  nlinarith

private theorem H_zero_right {w r : BornVec} (hr : H r r = 0) : H w r = 0 := by
  have h := H_cauchy_schwarz_sq w r
  rw [hr, mul_zero] at h
  nlinarith

/-- **Full Asymmetric CHSH Self-Testing Rigidity**: saturating `S_{η,β}² = 4(1 + β²)` forces
    exact Bob overlap `H v0 v1 = (β² - 1) / (β² + 1)`, vanishing symplectic CHSH `S_{ω,β} = 0`,
    and exact Alice orthogonality `H u0 u1 = 0` for every nonzero tilt `β ≠ 0`. -/
theorem born_asymmetric_chsh_exact_rigidity (β : ℝ) (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1)
    (hsat : (bornAsymCHSH β u0 u1 v0 v1) ^ 2 = 4 * (1 + β ^ 2)) :
    H v0 v1 = (β ^ 2 - 1) / (β ^ 2 + 1) ∧
    bornAsymSympCHSH β u0 u1 v0 v1 = 0 ∧
    (β ≠ 0 → H u0 u1 = 0) := by
  set wp := add (J v0) (J v1)
  set wm := sub (J v0) (J v1)
  set x := H u0 wp
  set y := H u1 wm
  have hj0 : H (J v0) (J v0) = 1 := by rw [H_J_invariant]; exact hv0
  have hj1 : H (J v1) (J v1) = 1 := by rw [H_J_invariant]; exact hv1
  obtain ⟨hwp, hwm⟩ := H_add_sub_unit (J v0) (J v1) hj0 hj1
  rw [H_J_invariant] at hwp hwm
  have hcs0 : x ^ 2 ≤ H wp wp := by
    have h := H_cauchy_schwarz_sq u0 wp; rw [hu0, one_mul] at h; exact h
  have hcs1 : y ^ 2 ≤ H wm wm := by
    have h := H_cauchy_schwarz_sq u1 wm; rw [hu1, one_mul] at h; exact h
  have hsplit : bornAsymCHSH β u0 u1 v0 v1 = β * x + y :=
    bornAsymCHSH_eq_H_split β u0 u1 v0 v1
  have hsos : 4 * (1 + β ^ 2) - (β * x + y) ^ 2 =
      (β ^ 2 + 1) * ((H wp wp - x ^ 2) + (H wm wm - y ^ 2)) + (β * y - x) ^ 2 := by
    rw [hwp, hwm]; ring
  rw [hsplit] at hsat
  have hpos : 0 < β ^ 2 + 1 := by positivity
  have hx_eq : x ^ 2 = H wp wp := by nlinarith [sq_nonneg (β * y - x)]
  have hy_eq : y ^ 2 = H wm wm := by nlinarith [sq_nonneg (β * y - x)]
  have hxy_eq : x = β * y := by nlinarith [sq_nonneg (β * y - x)]
  have hbob : H v0 v1 = (β ^ 2 - 1) / (β ^ 2 + 1) := by
    rw [eq_div_iff (ne_of_gt hpos)]
    have hrel : H wp wp = β ^ 2 * H wm wm := by rw [← hx_eq, ← hy_eq, hxy_eq]; ring
    rw [hwp, hwm] at hrel
    linarith
  have hsymp : bornAsymSympCHSH β u0 u1 v0 v1 = 0 := by
    have hc := born_asym_chsh_symplectic_circle β u0 u1 v0 v1 hu0 hu1 hv0 hv1
    rw [hsplit] at hc
    nlinarith
  have halice : β ≠ 0 → H u0 u1 = 0 := by
    intro hβ
    set r0 := sub wp (smul x u0)
    set r1 := sub wm (smul y u1)
    have hr0 : H r0 r0 = 0 := by
      have h : H r0 r0 = H wp wp - 2 * x * H u0 wp + x ^ 2 * H u0 u0 := by
        simp [r0, H, sub, smul, dot2]; ring
      rw [h, hu0]; linarith
    have hr1 : H r1 r1 = 0 := by
      have h : H r1 r1 = H wm wm - 2 * y * H u1 wm + y ^ 2 * H u1 u1 := by
        simp [r1, H, sub, smul, dot2]; ring
      rw [h, hu1]; linarith
    have hdecomp : H wp wm = H r0 r1 + y * H r0 u1 + x * H u0 r1 + x * y * H u0 u1 := by
      simp [r0, r1, H, sub, smul, dot2]; ring
    have hwpwm : H wp wm = 0 := by
      have h : H wp wm = H (J v0) (J v0) - H (J v1) (J v1) := by
        simp [wp, wm, H, add, sub, dot2]; ring
      rw [h, hj0, hj1]; ring
    have hxyu : x * y * H u0 u1 = 0 := by
      rw [H_zero_left hr0, H_zero_left hr0, H_zero_right hr1] at hdecomp
      linarith
    have hy_ne : y ≠ 0 := by
      intro hy0
      have hx0 : x = 0 := by rw [hxy_eq, hy0, mul_zero]
      have h4 : x ^ 2 + y ^ 2 = 4 := by rw [hx_eq, hy_eq, hwp, hwm]; ring
      rw [hx0, hy0] at h4; norm_num at h4
    have hx_ne : x ≠ 0 := by rw [hxy_eq]; exact mul_ne_zero hβ hy_ne
    exact (mul_eq_zero.mp hxyu).resolve_left (mul_ne_zero hx_ne hy_ne)
  exact ⟨hbob, hsymp, halice⟩

end BornRigidity

#print axioms BornRigidity.born_chsh_symplectic_circle
#print axioms BornRigidity.born_asym_chsh_symplectic_circle
#print axioms BornRigidity.born_symplectic_nonlocality_monogamy
#print axioms BornRigidity.born_chsh_symplectic_circle_attained
#print axioms BornRigidity.born_tsirelson_bob_orthogonality_bound
#print axioms BornRigidity.born_tsirelson_alice_orthogonality_bound
#print axioms BornRigidity.born_tsirelson_exact_rigidity
#print axioms BornRigidity.born_asymmetric_chsh_exact_rigidity
