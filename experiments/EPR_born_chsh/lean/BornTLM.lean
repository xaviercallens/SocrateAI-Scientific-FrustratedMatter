import BornCHSH

/-!
# BornTLM: Para-Quaternionic Born Triple, Symplectic TLM Boundary & Asymmetric CHSH

Preregistration: `prereg/P_BORN_TLM_ASYMMETRIC.md` (Phase 8).
Literature positioning (`docs/LITERATURE_2026-12-28_born_chsh_epr.md`):
- Para-quaternionic Born triple `(I, J, K)`: Freidel–Leigh–Minic (PLB 730, 302, 2014).
- Real `(2,2,2)` quantum correlation boundary (TLM): Tsirelson (1987), Landau (1988),
  Masanes (quant-ph/0309137, 2003); PRA 109, 022408 (2024).
- Asymmetric CHSH bound `2√(1 + β²)`: Woodhead–Acín–Pironio (*Quantum* 5, 443, 2021);
  Wooltorton–Brown–Colbeck (PRL 132, 210802, 2024).
- New formal contribution in this module: `born_TLM_hermitian_bound`, projecting orthogonal
  to the Born complex line `span{u, I u}` to globally contract TLM via `ω` while reducing
  identically to real TLM on Lagrangian slices (`ω = 0`).
-/

namespace BornTLM

open BornCHSH

/-- Negation on `BornVec`. -/
def neg (v : BornVec) : BornVec :=
  ⟨(-v.x.1, -v.x.2), (-v.xt.1, -v.xt.2)⟩

/-!
## Part 1: Para-Quaternionic Born Triple `(I_born, J, K_born)`
-/

/-- Complex structure `I_born` on `V = ℝ² × ℝ²` satisfying `H (I_born u) w = omega u w`. -/
def I_born (v : BornVec) : BornVec :=
  ⟨(-v.xt.1, -v.xt.2), (v.x.1, v.x.2)⟩

/-- Product structure `K_born := I_born ∘ J` on `V = ℝ² × ℝ²`. -/
def K_born (v : BornVec) : BornVec := I_born (J v)

theorem I_born_sq (v : BornVec) : I_born (I_born v) = neg v := by
  cases v with | mk x xt =>
  cases x; cases xt
  simp [I_born, neg]

theorem K_born_sq (v : BornVec) : K_born (K_born v) = v := by
  cases v with | mk x xt =>
  cases x; cases xt
  simp [K_born, I_born, J]

theorem I_J_anticomm (v : BornVec) : I_born (J v) = neg (J (I_born v)) := by
  cases v with | mk x xt =>
  cases x; cases xt
  simp [I_born, J, neg]

theorem K_J_anticomm (v : BornVec) : K_born (J v) = neg (J (K_born v)) := by
  cases v with | mk x xt =>
  cases x; cases xt
  simp [K_born, I_born, J, neg]

theorem K_I_anticomm (v : BornVec) : K_born (I_born v) = neg (I_born (K_born v)) := by
  cases v with | mk x xt =>
  cases x; cases xt
  simp [K_born, I_born, J, neg]

theorem H_I_born_eq_omega (u w : BornVec) : H (I_born u) w = omega u w := by
  simp [H, omega, I_born, dot2]; ring

theorem H_self_I_born (u : BornVec) : H u (I_born u) = 0 := by
  simp [H, I_born, dot2]; ring

theorem I_born_isometry (u v : BornVec) : H (I_born u) (I_born v) = H u v := by
  simp [H, I_born, dot2]; ring

/-!
## Part 2: Real Tsirelson–Landau–Masanes (TLM) Correlation Boundary
-/

private theorem abs_le_sqrt_of_sq_le {a b : ℝ} (h : a ^ 2 ≤ b) : |a| ≤ Real.sqrt b := by
  rw [← Real.sqrt_sq_eq_abs]
  exact Real.sqrt_le_sqrt h

private theorem H_sub_smul_inner (u x y : BornVec) (cx cy : ℝ) :
    H (sub x (smul cx u)) (sub y (smul cy u)) =
      H x y - cy * H u x - cx * H u y + cx * cy * H u u := by
  simp [H, sub, smul, dot2]; ring

theorem born_real_proj_bound (u x y : BornVec)
    (hu : H u u = 1) (hx : H x x = 1) (hy : H y y = 1) :
    |H x y - H u x * H u y| ≤
      Real.sqrt ((1 - (H u x) ^ 2) * (1 - (H u y) ^ 2)) := by
  set xp := sub x (smul (H u x) u)
  set yp := sub y (smul (H u y) u)
  have hxp : H xp xp = 1 - (H u x) ^ 2 := by
    rw [H_sub_smul_inner, hu, hx]; ring
  have hyp : H yp yp = 1 - (H u y) ^ 2 := by
    rw [H_sub_smul_inner, hu, hy]; ring
  have hxy : H xp yp = H x y - H u x * H u y := by
    rw [H_sub_smul_inner, hu]; ring
  have hcs := H_cauchy_schwarz_sq xp yp
  rw [hxp, hyp, hxy] at hcs
  exact abs_le_sqrt_of_sq_le hcs

/-- Real Tsirelson–Landau–Masanes (TLM) boundary for all `H`-unit `BornVec`s. -/
theorem born_TLM_real_bound (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    |eta u0 v0 * eta u0 v1 - eta u1 v0 * eta u1 v1| ≤
      Real.sqrt ((1 - (eta u0 v0) ^ 2) * (1 - (eta u0 v1) ^ 2)) +
      Real.sqrt ((1 - (eta u1 v0) ^ 2) * (1 - (eta u1 v1) ^ 2)) := by
  have hx : H (J v0) (J v0) = 1 := by rw [H_J_invariant]; exact hv0
  have hy : H (J v1) (J v1) = 1 := by rw [H_J_invariant]; exact hv1
  have h0 := born_real_proj_bound u0 (J v0) (J v1) hu0 hx hy
  have h1 := born_real_proj_bound u1 (J v0) (J v1) hu1 hx hy
  have htri :
      |H u0 (J v0) * H u0 (J v1) - H u1 (J v0) * H u1 (J v1)| ≤
        |H (J v0) (J v1) - H u0 (J v0) * H u0 (J v1)| +
        |H (J v0) (J v1) - H u1 (J v0) * H u1 (J v1)| := by
    have heq :
        H u0 (J v0) * H u0 (J v1) - H u1 (J v0) * H u1 (J v1) =
          (H (J v0) (J v1) - H u1 (J v0) * H u1 (J v1)) -
          (H (J v0) (J v1) - H u0 (J v0) * H u0 (J v1)) := by ring
    rw [heq]
    linarith [abs_sub (H (J v0) (J v1) - H u1 (J v0) * H u1 (J v1))
                      (H (J v0) (J v1) - H u0 (J v0) * H u0 (J v1))]
  simp only [eta_eq_H_J]
  linarith

/-!
## Part 3: Born–Hermitian / Symplectic TLM Boundary (Complex-Line Projection)
-/

/-- Orthogonal projection of `x` off the Born complex line `span{u, I_born u}`. -/
def projC (u : BornVec) (c w : ℝ) (x : BornVec) : BornVec :=
  sub (sub x (smul c u)) (smul w (I_born u))

private theorem H_projC_inner (u x y : BornVec) (cx wx cy wy : ℝ) :
    H (projC u cx wx x) (projC u cy wy y) =
      H x y - cy * H u x - wy * omega u x - cx * H u y - wx * omega u y +
      (cx * cy + wx * wy) * H u u := by
  simp [projC, H, omega, sub, smul, I_born, dot2]; ring

theorem born_hermitian_proj_bound (u x y : BornVec)
    (hu : H u u = 1) (hx : H x x = 1) (hy : H y y = 1) :
    |H x y - (H u x * H u y + omega u x * omega u y)| ≤
      Real.sqrt
        ((1 - (H u x) ^ 2 - (omega u x) ^ 2) *
         (1 - (H u y) ^ 2 - (omega u y) ^ 2)) := by
  set xp := projC u (H u x) (omega u x) x
  set yp := projC u (H u y) (omega u y) y
  have hxp : H xp xp = 1 - (H u x) ^ 2 - (omega u x) ^ 2 := by
    rw [H_projC_inner, hu, hx]; ring
  have hyp : H yp yp = 1 - (H u y) ^ 2 - (omega u y) ^ 2 := by
    rw [H_projC_inner, hu, hy]; ring
  have hxy : H xp yp = H x y - (H u x * H u y + omega u x * omega u y) := by
    rw [H_projC_inner, hu]; ring
  have hcs := H_cauchy_schwarz_sq xp yp
  rw [hxp, hyp, hxy] at hcs
  exact abs_le_sqrt_of_sq_le hcs

/-- **Born–Hermitian / Symplectic TLM Boundary**: globally contracts TLM via `ω`. -/
theorem born_TLM_hermitian_bound (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    |(eta u0 v0 * eta u0 v1 + omega u0 (J v0) * omega u0 (J v1)) -
     (eta u1 v0 * eta u1 v1 + omega u1 (J v0) * omega u1 (J v1))| ≤
      Real.sqrt
        ((1 - (eta u0 v0) ^ 2 - (omega u0 (J v0)) ^ 2) *
         (1 - (eta u0 v1) ^ 2 - (omega u0 (J v1)) ^ 2)) +
      Real.sqrt
        ((1 - (eta u1 v0) ^ 2 - (omega u1 (J v0)) ^ 2) *
         (1 - (eta u1 v1) ^ 2 - (omega u1 (J v1)) ^ 2)) := by
  have hx : H (J v0) (J v0) = 1 := by rw [H_J_invariant]; exact hv0
  have hy : H (J v1) (J v1) = 1 := by rw [H_J_invariant]; exact hv1
  have h0 := born_hermitian_proj_bound u0 (J v0) (J v1) hu0 hx hy
  have h1 := born_hermitian_proj_bound u1 (J v0) (J v1) hu1 hx hy
  set A0 := H u0 (J v0) * H u0 (J v1) + omega u0 (J v0) * omega u0 (J v1)
  set A1 := H u1 (J v0) * H u1 (J v1) + omega u1 (J v0) * omega u1 (J v1)
  have htri : |A0 - A1| ≤ |H (J v0) (J v1) - A0| + |H (J v0) (J v1) - A1| := by
    have heq : A0 - A1 = (H (J v0) (J v1) - A1) - (H (J v0) (J v1) - A0) := by ring
    rw [heq]
    linarith [abs_sub (H (J v0) (J v1) - A1) (H (J v0) (J v1) - A0)]
  simp only [eta_eq_H_J]
  linarith

/-- On any Lagrangian slice (`ω = 0`), Born–Hermitian TLM reduces identically to real TLM. -/
theorem born_TLM_hermitian_lagrangian_slice (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1)
    (hw00 : omega u0 (J v0) = 0) (hw01 : omega u0 (J v1) = 0)
    (hw10 : omega u1 (J v0) = 0) (hw11 : omega u1 (J v1) = 0) :
    |eta u0 v0 * eta u0 v1 - eta u1 v0 * eta u1 v1| ≤
      Real.sqrt ((1 - (eta u0 v0) ^ 2) * (1 - (eta u0 v1) ^ 2)) +
      Real.sqrt ((1 - (eta u1 v0) ^ 2) * (1 - (eta u1 v1) ^ 2)) := by
  have h := born_TLM_hermitian_bound u0 u1 v0 v1 hu0 hu1 hv0 hv1
  simp [hw00, hw01, hw10, hw11] at h
  exact h

/-- Rational non-vacuity witness showing strict symplectic contraction (`0 < 9/25`). -/
theorem born_TLM_hermitian_non_vacuous :
    ∃ (u0 u1 v0 v1 : BornVec),
      H u0 u0 = 1 ∧ H u1 u1 = 1 ∧ H v0 v0 = 1 ∧ H v1 v1 = 1 ∧
      omega u0 (J v0) ≠ 0 ∧
      Real.sqrt
        ((1 - (eta u0 v0) ^ 2 - (omega u0 (J v0)) ^ 2) *
         (1 - (eta u0 v1) ^ 2 - (omega u0 (J v1)) ^ 2)) <
      Real.sqrt ((1 - (eta u0 v0) ^ 2) * (1 - (eta u0 v1) ^ 2)) := by
  refine ⟨⟨(1, 0), (0, 0)⟩, ⟨(0, 1), (0, 0)⟩,
          ⟨(3 / 5, 0), (4 / 5, 0)⟩, ⟨(-3 / 5, 0), (4 / 5, 0)⟩, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · simp [H, dot2]
  · simp [H, dot2]
  · simp [H, dot2]; norm_num
  · simp [H, dot2]; norm_num
  · simp [omega, J, dot2]
  · simp only [eta, omega, J, dot2]
    have hL : (1 - (1 * (4 / 5) + 0 * 0 + (0 * (3 / 5) + 0 * 0)) ^ 2 -
        (1 * (3 / 5) + 0 * 0 - (0 * (4 / 5) + 0 * 0)) ^ 2) *
        (1 - (1 * (4 / 5) + 0 * 0 + (0 * (-3 / 5) + 0 * 0)) ^ 2 -
        (1 * (-3 / 5) + 0 * 0 - (0 * (4 / 5) + 0 * 0)) ^ 2) = (0 : ℝ) := by norm_num
    have hR : (1 - (1 * (4 / 5) + 0 * 0 + (0 * (3 / 5) + 0 * 0)) ^ 2) *
        (1 - (1 * (4 / 5) + 0 * 0 + (0 * (-3 / 5) + 0 * 0)) ^ 2) = (81 / 625 : ℝ) := by norm_num
    rw [hL, hR, Real.sqrt_zero]
    positivity

/-!
## Part 4: Asymmetric CHSH Tsirelson Bound (`Woodhead–Acín–Pironio, Quantum 5, 443, 2021`)
-/

/-- Asymmetric CHSH functional `S_β = β(η(u0,v0) + η(u0,v1)) + η(u1,v0) - η(u1,v1)`. -/
def bornAsymCHSH (β : ℝ) (u0 u1 v0 v1 : BornVec) : ℝ :=
  β * eta u0 v0 + β * eta u0 v1 + eta u1 v0 - eta u1 v1

theorem born_asymmetric_chsh_sq_bound (β : ℝ) (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    (bornAsymCHSH β u0 u1 v0 v1) ^ 2 ≤ 4 * (1 + β ^ 2) := by
  set wp := add (J v0) (J v1)
  set wm := sub (J v0) (J v1)
  have hsplit : bornAsymCHSH β u0 u1 v0 v1 = β * H u0 wp + H u1 wm := by
    simp [bornAsymCHSH, eta, H, J, add, sub, dot2, wp, wm]; ring
  have hcs0 : (H u0 wp) ^ 2 ≤ H wp wp := by
    have h := H_cauchy_schwarz_sq u0 wp; rw [hu0, one_mul] at h; exact h
  have hcs1 : (H u1 wm) ^ 2 ≤ H wm wm := by
    have h := H_cauchy_schwarz_sq u1 wm; rw [hu1, one_mul] at h; exact h
  have hpara : H wp wp + H wm wm = 4 := by
    have hp := H_parallelogram (J v0) (J v1)
    rw [H_J_invariant, H_J_invariant, hv0, hv1] at hp; linarith
  have h2d : (β * H u0 wp + H u1 wm) ^ 2 ≤
      (β ^ 2 + 1) * ((H u0 wp) ^ 2 + (H u1 wm) ^ 2) := by
    nlinarith [sq_nonneg (β * H u1 wm - H u0 wp)]
  rw [hsplit]
  nlinarith [sq_nonneg β]

/-- Woodhead–Acín–Pironio (2021) Tsirelson bound: `|S_β| ≤ 2√(1 + β²)` for all `β ∈ ℝ`. -/
theorem born_asymmetric_chsh_tsirelson_bound (β : ℝ) (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    |bornAsymCHSH β u0 u1 v0 v1| ≤ 2 * Real.sqrt (1 + β ^ 2) := by
  have hsq := born_asymmetric_chsh_sq_bound β u0 u1 v0 v1 hu0 hu1 hv0 hv1
  have h4 : 4 * (1 + β ^ 2) = (2 * Real.sqrt (1 + β ^ 2)) ^ 2 := by
    have hpos : 0 ≤ 1 + β ^ 2 := by positivity
    rw [mul_pow, Real.sq_sqrt hpos]; ring
  have hnonneg : 0 ≤ 2 * Real.sqrt (1 + β ^ 2) := by positivity
  have habs : |bornAsymCHSH β u0 u1 v0 v1| ≤ Real.sqrt ((2 * Real.sqrt (1 + β ^ 2)) ^ 2) := by
    rw [← h4]; exact abs_le_sqrt_of_sq_le hsq
  rwa [Real.sqrt_sq hnonneg] at habs

/-- Exact attainment of `2√(1 + β²)` in `BornVec` for every `β ∈ ℝ`. -/
theorem born_asymmetric_chsh_attained (β : ℝ) :
    ∃ u0 u1 v0 v1 : BornVec,
      H u0 u0 = 1 ∧ H u1 u1 = 1 ∧ H v0 v0 = 1 ∧ H v1 v1 = 1 ∧
      bornAsymCHSH β u0 u1 v0 v1 = 2 * Real.sqrt (1 + β ^ 2) := by
  set r := Real.sqrt (1 + β ^ 2)
  have hr_pos : 0 < r := Real.sqrt_pos.mpr (by positivity)
  have hr_ne : r ≠ 0 := ne_of_gt hr_pos
  have hr_sq : r ^ 2 = 1 + β ^ 2 := Real.sq_sqrt (by positivity)
  refine ⟨⟨(1, 0), (0, 0)⟩, ⟨(0, 1), (0, 0)⟩,
          ⟨(0, 0), (β / r, 1 / r)⟩, ⟨(0, 0), (β / r, -1 / r)⟩,
          ?_, ?_, ?_, ?_, ?_⟩
  · simp [H, dot2]
  · simp [H, dot2]
  · simp [H, dot2]; field_simp; linarith
  · simp [H, dot2]; field_simp; linarith
  · simp [bornAsymCHSH, eta, dot2]; field_simp; linarith

/-- Classical local hidden-variable bound for asymmetric CHSH (`β ≥ 0`): `|S_β^C| ≤ 2 max(β, 1)`. -/
theorem born_asymmetric_chsh_classical_bound (β : ℝ) (hβ : 0 ≤ β) (a0 a1 b0 b1 : Bool) :
    |β * ((spin a0 * spin b0 : ℤ) : ℝ) + β * ((spin a0 * spin b1 : ℤ) : ℝ) +
     ((spin a1 * spin b0 : ℤ) : ℝ) - ((spin a1 * spin b1 : ℤ) : ℝ)| ≤ 2 * max β 1 := by
  cases a0 <;> cases a1 <;> cases b0 <;> cases b1 <;>
    simp [spin, abs_le] <;>
    constructor <;>
    linarith [le_max_left β 1, le_max_right β 1]

/-- Strict Bell violation for EVERY `β > 0`: `2 max(β, 1) < 2√(1 + β²)`. -/
theorem born_asymmetric_chsh_violates_classical (β : ℝ) (hβ : 0 < β) :
    2 * max β 1 < 2 * Real.sqrt (1 + β ^ 2) := by
  have h1 : max β 1 < Real.sqrt (1 + β ^ 2) := by
    rw [Real.lt_sqrt (le_max_of_le_right zero_le_one)]
    rcases le_total β 1 with hle | hge
    · rw [max_eq_right hle]; nlinarith
    · rw [max_eq_left hge]; nlinarith
  linarith

end BornTLM

#print axioms BornTLM.I_J_anticomm
#print axioms BornTLM.H_I_born_eq_omega
#print axioms BornTLM.born_TLM_real_bound
#print axioms BornTLM.born_TLM_hermitian_bound
#print axioms BornTLM.born_TLM_hermitian_lagrangian_slice
#print axioms BornTLM.born_TLM_hermitian_non_vacuous
#print axioms BornTLM.born_asymmetric_chsh_tsirelson_bound
#print axioms BornTLM.born_asymmetric_chsh_attained
#print axioms BornTLM.born_asymmetric_chsh_classical_bound
#print axioms BornTLM.born_asymmetric_chsh_violates_classical
