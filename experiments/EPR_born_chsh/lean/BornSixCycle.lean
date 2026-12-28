import BornCHSH
import BornCHSH_Series

namespace BornCyclesP4
open BornCHSH

private theorem H_sub_unit (u v : BornVec) (hu : H u u = 1) (hv : H v v = 1) :
    H (sub u v) (sub u v) = 2 - 2 * H u v := by
  have h : H (sub u v) (sub u v) = H u u - 2 * H u v + H v v := by
    simp [H, sub, dot2]; ring
  linarith

/-!
## Partie 2 : 6-cycle Braunstein–Caves (n = 3) — Borne exacte 3√3 et atteinte
-/

/-- Fonctionnelle du 6-cycle frustré non pondéré (Braunstein–Caves `I_3`) dans `BornVec`. -/
def bornSixCycle (u0 u1 u2 v0 v1 v2 : BornVec) : ℝ :=
  eta u0 v0 + eta u0 v1 + eta u1 v1 + eta u1 v2 + eta u2 v2 - eta u2 v0

/-- Identité SOS exacte à 4 carrés certifiant la borne de Tsirelson `3√3` du 6-cycle. -/
theorem six_cycle_scalar_sos (s x0 x1 x2 x3 x4 x5 : ℝ) (hs : s ^ 2 = 3) :
    3 * (x0 ^ 2 + x1 ^ 2 + x2 ^ 2 + x3 ^ 2 + x4 ^ 2 + x5 ^ 2) -
      2 * s * (x0 * x1 + x1 * x2 + x2 * x3 + x3 * x4 + x4 * x5 - x5 * x0) =
    (s * x0 - x1 + x5) ^ 2 + (s * x2 - x1 - x3) ^ 2 +
      (s * x4 - x3 - x5) ^ 2 + (x1 - x3 + x5) ^ 2 := by
  have h : (s * x0 - x1 + x5) ^ 2 + (s * x2 - x1 - x3) ^ 2 +
      (s * x4 - x3 - x5) ^ 2 + (x1 - x3 + x5) ^ 2 =
      s ^ 2 * (x0 ^ 2 + x2 ^ 2 + x4 ^ 2) + 3 * (x1 ^ 2 + x3 ^ 2 + x5 ^ 2) -
        2 * s * (x0 * x1 + x1 * x2 + x2 * x3 + x3 * x4 + x4 * x5 - x5 * x0) := by ring
  rw [h, hs]; ring

private theorem six_cycle_H_expand (s : ℝ) (a0 a1 a2 a3 a4 a5 : BornVec) :
    3 * (H a0 a0 + H a1 a1 + H a2 a2 + H a3 a3 + H a4 a4 + H a5 a5) -
      2 * s * (H a0 a1 + H a1 a2 + H a2 a3 + H a3 a4 + H a4 a5 - H a5 a0) =
    (3 * (a0.x.1 ^ 2 + a1.x.1 ^ 2 + a2.x.1 ^ 2 + a3.x.1 ^ 2 + a4.x.1 ^ 2 + a5.x.1 ^ 2) -
      2 * s * (a0.x.1 * a1.x.1 + a1.x.1 * a2.x.1 + a2.x.1 * a3.x.1 +
               a3.x.1 * a4.x.1 + a4.x.1 * a5.x.1 - a5.x.1 * a0.x.1)) +
    (3 * (a0.x.2 ^ 2 + a1.x.2 ^ 2 + a2.x.2 ^ 2 + a3.x.2 ^ 2 + a4.x.2 ^ 2 + a5.x.2 ^ 2) -
      2 * s * (a0.x.2 * a1.x.2 + a1.x.2 * a2.x.2 + a2.x.2 * a3.x.2 +
               a3.x.2 * a4.x.2 + a4.x.2 * a5.x.2 - a5.x.2 * a0.x.2)) +
    (3 * (a0.xt.1 ^ 2 + a1.xt.1 ^ 2 + a2.xt.1 ^ 2 + a3.xt.1 ^ 2 + a4.xt.1 ^ 2 + a5.xt.1 ^ 2) -
      2 * s * (a0.xt.1 * a1.xt.1 + a1.xt.1 * a2.xt.1 + a2.xt.1 * a3.xt.1 +
               a3.xt.1 * a4.xt.1 + a4.xt.1 * a5.xt.1 - a5.xt.1 * a0.xt.1)) +
    (3 * (a0.xt.2 ^ 2 + a1.xt.2 ^ 2 + a2.xt.2 ^ 2 + a3.xt.2 ^ 2 + a4.xt.2 ^ 2 + a5.xt.2 ^ 2) -
      2 * s * (a0.xt.2 * a1.xt.2 + a1.xt.2 * a2.xt.2 + a2.xt.2 * a3.xt.2 +
               a3.xt.2 * a4.xt.2 + a4.xt.2 * a5.xt.2 - a5.xt.2 * a0.xt.2)) := by
  simp only [H, dot2]; ring

/-- **Borne supérieure de Tsirelson du 6-cycle dans `BornVec`** : `S_6 ≤ 3√3` pour tous
    vecteurs `H`-unitaires `(u0, u1, u2, v0, v1, v2)`. -/
theorem born_six_cycle_le_three_sqrt_three (u0 u1 u2 v0 v1 v2 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1) (hu2 : H u2 u2 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) (hv2 : H v2 v2 = 1) :
    bornSixCycle u0 u1 u2 v0 v1 v2 ≤ 3 * Real.sqrt 3 := by
  set s := Real.sqrt 3
  have hs : s ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hs_pos : 0 < s := Real.sqrt_pos.mpr (by norm_num)
  set a0 := J v0
  set a1 := u0
  set a2 := J v1
  set a3 := u1
  set a4 := J v2
  set a5 := u2
  have ha0 : H a0 a0 = 1 := by rw [H_J_invariant]; exact hv0
  have ha2 : H a2 a2 = 1 := by rw [H_J_invariant]; exact hv1
  have ha4 : H a4 a4 = 1 := by rw [H_J_invariant]; exact hv2
  have hcoord : ∀ (f : BornVec → ℝ),
      0 ≤ 3 * (f a0 ^ 2 + f a1 ^ 2 + f a2 ^ 2 + f a3 ^ 2 + f a4 ^ 2 + f a5 ^ 2) -
          2 * s * (f a0 * f a1 + f a1 * f a2 + f a2 * f a3 +
                   f a3 * f a4 + f a4 * f a5 - f a5 * f a0) := by
    intro f
    rw [six_cycle_scalar_sos s (f a0) (f a1) (f a2) (f a3) (f a4) (f a5) hs]
    positivity
  have h1 := hcoord (fun u => u.x.1)
  have h2 := hcoord (fun u => u.x.2)
  have h3 := hcoord (fun u => u.xt.1)
  have h4 := hcoord (fun u => u.xt.2)
  have hsum := six_cycle_H_expand s a0 a1 a2 a3 a4 a5
  have hS : H a0 a1 + H a1 a2 + H a2 a3 + H a3 a4 + H a4 a5 - H a5 a0 =
      bornSixCycle u0 u1 u2 v0 v1 v2 := by
    have hsym : ∀ x y : BornVec, H x y = H y x := by intro x y; simp only [H, dot2]; ring
    simp only [bornSixCycle, eta_eq_H_J, a0, a1, a2, a3, a4, a5]
    rw [hsym (J v0) u0, hsym (J v1) u1, hsym (J v2) u2]
  have hge : 0 ≤ 18 - 2 * s * bornSixCycle u0 u1 u2 v0 v1 v2 := by
    rw [← hS]
    have h6 : H a0 a0 + H a1 a1 + H a2 a2 + H a3 a3 + H a4 a4 + H a5 a5 = 6 := by
      rw [ha0, hu0, ha2, hu1, ha4, hu2]; ring
    linarith [h1, h2, h3, h4, hsum, h6]
  have h18 : 2 * s * (3 * s) = 18 := by
    calc 2 * s * (3 * s) = 6 * s ^ 2 := by ring
      _ = 18 := by rw [hs]; ring
  have hle_mul : 2 * s * bornSixCycle u0 u1 u2 v0 v1 v2 ≤ 2 * s * (3 * s) := by
    linarith [hge, h18]
  exact le_of_mul_le_mul_left hle_mul (by positivity)

noncomputable def bc_v0 : BornVec := ⟨(0, 0), (1, 0)⟩
noncomputable def bc_u0 : BornVec := ⟨(Real.sqrt 3 / 2, 1 / 2), (0, 0)⟩
noncomputable def bc_v1 : BornVec := ⟨(0, 0), (1 / 2, Real.sqrt 3 / 2)⟩
noncomputable def bc_u1 : BornVec := ⟨(0, 1), (0, 0)⟩
noncomputable def bc_v2 : BornVec := ⟨(0, 0), (-1 / 2, Real.sqrt 3 / 2)⟩
noncomputable def bc_u2 : BornVec := ⟨(-Real.sqrt 3 / 2, 1 / 2), (0, 0)⟩

/-- Atteinte exacte de la borne de Tsirelson `3√3` sur le 6-cycle dans `BornVec`. -/
theorem born_six_cycle_attained :
    H bc_u0 bc_u0 = 1 ∧ H bc_u1 bc_u1 = 1 ∧ H bc_u2 bc_u2 = 1 ∧
    H bc_v0 bc_v0 = 1 ∧ H bc_v1 bc_v1 = 1 ∧ H bc_v2 bc_v2 = 1 ∧
    bornSixCycle bc_u0 bc_u1 bc_u2 bc_v0 bc_v1 bc_v2 = 3 * Real.sqrt 3 := by
  have hs : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · simp only [bc_u0, H, dot2]; nlinarith [hs]
  · simp [bc_u1, H, dot2]
  · simp only [bc_u2, H, dot2]; nlinarith [hs]
  · simp [bc_v0, H, dot2]
  · simp only [bc_v1, H, dot2]; nlinarith [hs]
  · simp only [bc_v2, H, dot2]; nlinarith [hs]
  · simp only [bornSixCycle, eta, bc_u0, bc_u1, bc_u2, bc_v0, bc_v1, bc_v2, dot2]; ring

/-- Violation stricte de la borne classique `4` du 6-cycle : `4 < 3√3`. -/
theorem born_six_cycle_violates_classical :
    (4 : ℝ) < bornSixCycle bc_u0 bc_u1 bc_u2 bc_v0 bc_v1 bc_v2 := by
  rw [born_six_cycle_attained.2.2.2.2.2.2]
  have hs : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hs_nn : 0 ≤ Real.sqrt 3 := Real.sqrt_nonneg 3
  nlinarith

/-!
## Partie 3 : Seuil exact w = 1/5 sur le 6-cycle et relèvement symplectique P3
-/

/-- Fonctionnelle du 6-cycle pondéré `(1, 1, 1, 1, 1, 1/5)` dans `BornVec`. -/
noncomputable def bornSixCycleOneFifth (u0 u1 u2 v0 v1 v2 : BornVec) : ℝ :=
  eta u0 v0 + eta u0 v1 + eta u1 v1 + eta u1 v2 + eta u2 v2 - (1 / 5 : ℝ) * eta u2 v0

/-- Identité algébrique des 5 pas sur `BornVec` (somme de 10 normes carrées). -/
theorem born_five_step_identity (d0 d1 d2 d3 d4 : BornVec) :
    5 * (H d0 d0 + H d1 d1 + H d2 d2 + H d3 d3 + H d4 d4) -
      H (add (add (add d0 d1) (add d2 d3)) d4) (add (add (add d0 d1) (add d2 d3)) d4) =
    H (sub d0 d1) (sub d0 d1) + H (sub d0 d2) (sub d0 d2) + H (sub d0 d3) (sub d0 d3) +
    H (sub d0 d4) (sub d0 d4) + H (sub d1 d2) (sub d1 d2) + H (sub d1 d3) (sub d1 d3) +
    H (sub d1 d4) (sub d1 d4) + H (sub d2 d3) (sub d2 d3) + H (sub d2 d4) (sub d2 d4) +
    H (sub d3 d4) (sub d3 d4) := by
  simp only [H, add, sub, dot2]; ring

private theorem born_sub_telescope5 (a0 a1 a2 a3 a4 a5 : BornVec) :
    add (add (add (sub a0 a1) (sub a1 a2)) (add (sub a2 a3) (sub a3 a4))) (sub a4 a5) =
      sub a0 a5 := by
  simp only [add, sub]
  congr 1 <;> ext <;> ring

/-- Écart quadratique exact sous `24/5` sur le 6-cycle pondéré `(1,1,1,1,1,1/5)`. -/
theorem born_six_cycle_one_fifth_gap (u0 u1 u2 v0 v1 v2 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1) (hu2 : H u2 u2 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) (hv2 : H v2 v2 = 1) :
    (2 - eta u0 v0 - eta u0 v1) ^ 2 ≤
      10 * ((24 / 5 : ℝ) - bornSixCycleOneFifth u0 u1 u2 v0 v1 v2) := by
  set a0 := J v0
  set a1 := u0
  set a2 := J v1
  set a3 := u1
  set a4 := J v2
  set a5 := u2
  have ha0 : H a0 a0 = 1 := by rw [H_J_invariant]; exact hv0
  have ha2 : H a2 a2 = 1 := by rw [H_J_invariant]; exact hv1
  have ha4 : H a4 a4 = 1 := by rw [H_J_invariant]; exact hv2
  set d0 := sub a0 a1
  set d1 := sub a1 a2
  set d2 := sub a2 a3
  set d3 := sub a3 a4
  set d4 := sub a4 a5
  have hsum_d : add (add (add d0 d1) (add d2 d3)) d4 = sub a0 a5 :=
    born_sub_telescope5 a0 a1 a2 a3 a4 a5
  have hgap :
      10 * ((24 / 5 : ℝ) - bornSixCycleOneFifth u0 u1 u2 v0 v1 v2) =
        5 * (H d0 d0 + H d1 d1 + H d2 d2 + H d3 d3 + H d4 d4) -
          H (add (add (add d0 d1) (add d2 d3)) d4) (add (add (add d0 d1) (add d2 d3)) d4) := by
    rw [hsum_d]
    have hsym : ∀ x y : BornVec, H x y = H y x := by intro x y; simp only [H, dot2]; ring
    rw [H_sub_unit a0 a1 ha0 hu0, H_sub_unit a1 a2 hu0 ha2, H_sub_unit a2 a3 ha2 hu1,
        H_sub_unit a3 a4 hu1 ha4, H_sub_unit a4 a5 ha4 hu2, H_sub_unit a0 a5 ha0 hu2]
    simp only [bornSixCycleOneFifth, eta_eq_H_J, a0, a1, a2, a3, a4, a5]
    rw [hsym (J v0) u0, hsym (J v1) u1, hsym (J v2) u2, hsym (J v0) u2]
    ring
  rw [hgap, born_five_step_identity d0 d1 d2 d3 d4]
  have hcs := H_cauchy_schwarz_sq a1 (sub d0 d1)
  rw [hu0, one_mul] at hcs
  have ha1w : H a1 (sub d0 d1) = eta u0 v0 + eta u0 v1 - 2 := by
    have h1 : H a1 (sub d0 d1) = H a1 a0 + H a1 a2 - 2 * H a1 a1 := by
      simp only [d0, d1, H, sub, dot2]; ring
    rw [h1, hu0]
    simp only [eta_eq_H_J, a0, a1, a2]
    ring
  rw [ha1w] at hcs
  have hn1 := H_self_nonneg (sub d0 d2)
  have hn2 := H_self_nonneg (sub d0 d3)
  have hn3 := H_self_nonneg (sub d0 d4)
  have hn4 := H_self_nonneg (sub d1 d2)
  have hn5 := H_self_nonneg (sub d1 d3)
  have hn6 := H_self_nonneg (sub d1 d4)
  have hn7 := H_self_nonneg (sub d2 d3)
  have hn8 := H_self_nonneg (sub d2 d4)
  have hn9 := H_self_nonneg (sub d3 d4)
  nlinarith

/-- **Théorème P3 sur le 6-cycle** : sous plancher symplectique `δ ∈ (0, 1]` sur les deux arêtes
    incidentes à `u0`, le seuil critique `1/5` remonte strictement :
    `S_(1,1,1,1,1,1/5) ≤ 24/5 - δ⁴ / 10 < 24/5`. -/
theorem born_six_cycle_symplectic_floor_raises_threshold (u0 u1 u2 v0 v1 v2 : BornVec) (δ : ℝ)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1) (hu2 : H u2 u2 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) (hv2 : H v2 v2 = 1)
    (hδ_le : δ ^ 2 ≤ 1)
    (hfloor0 : δ ^ 2 ≤ (omega u0 (J v0)) ^ 2)
    (hfloor1 : δ ^ 2 ≤ (omega u0 (J v1)) ^ 2) :
    bornSixCycleOneFifth u0 u1 u2 v0 v1 v2 ≤ (24 / 5 : ℝ) - δ ^ 4 / 10 := by
  have he0 := eta_le_one_sub_half_delta_sq u0 v0 δ hu0 hv0 hδ_le hfloor0
  have he1 := eta_le_one_sub_half_delta_sq u0 v1 δ hu0 hv1 hδ_le hfloor1
  have hsum : δ ^ 2 ≤ 2 - eta u0 v0 - eta u0 v1 := by linarith
  have hsq : δ ^ 4 ≤ (2 - eta u0 v0 - eta u0 v1) ^ 2 := by
    have h0 : 0 ≤ δ ^ 2 := sq_nonneg δ
    nlinarith
  have hgap := born_six_cycle_one_fifth_gap u0 u1 u2 v0 v1 v2 hu0 hu1 hu2 hv0 hv1 hv2
  linarith

/-- Témoin rationnel explicite de non-vacuité pour P3 sur le 6-cycle (`δ = 3/5`). -/
theorem born_six_cycle_symplectic_floor_non_vacuous :
    ∃ (u0 u1 u2 v0 v1 v2 : BornVec) (δ : ℝ),
      0 < δ ∧
      H u0 u0 = 1 ∧ H u1 u1 = 1 ∧ H u2 u2 = 1 ∧
      H v0 v0 = 1 ∧ H v1 v1 = 1 ∧ H v2 v2 = 1 ∧
      δ ^ 2 ≤ 1 ∧
      δ ^ 2 ≤ (omega u0 (J v0)) ^ 2 ∧
      δ ^ 2 ≤ (omega u0 (J v1)) ^ 2 ∧
      bornSixCycleOneFifth u0 u1 u2 v0 v1 v2 ≤ (24 / 5 : ℝ) - δ ^ 4 / 10 := by
  let v2_w : BornVec := ⟨(0, 0), (0, 1)⟩
  refine ⟨u0_w, u1_w, u1_w, v0_w, v1_w, v2_w, (3 / 5 : ℝ),
    by norm_num,
    by simp [H, u0_w, dot2],
    by simp [H, u1_w, dot2],
    by simp [H, u1_w, dot2],
    by simp [H, v0_w, dot2]; norm_num,
    by simp [H, v1_w, dot2]; norm_num,
    by simp [H, v2_w, dot2],
    by norm_num,
    by simp [omega, J, u0_w, v0_w, dot2],
    by simp [omega, J, u0_w, v1_w, dot2]; norm_num,
    ?_⟩
  exact born_six_cycle_symplectic_floor_raises_threshold u0_w u1_w u1_w v0_w v1_w v2_w (3 / 5 : ℝ)
    (by simp [H, u0_w, dot2]) (by simp [H, u1_w, dot2]) (by simp [H, u1_w, dot2])
    (by simp [H, v0_w, dot2]; norm_num) (by simp [H, v1_w, dot2]; norm_num) (by simp [H, v2_w, dot2])
    (by norm_num)
    (by simp [omega, J, u0_w, v0_w, dot2])
    (by simp [omega, J, u0_w, v1_w, dot2]; norm_num)

end BornCyclesP4

#print axioms BornCyclesP4.born_six_cycle_le_three_sqrt_three
#print axioms BornCyclesP4.born_six_cycle_attained
#print axioms BornCyclesP4.born_six_cycle_violates_classical
#print axioms BornCyclesP4.born_six_cycle_symplectic_floor_raises_threshold
#print axioms BornCyclesP4.born_six_cycle_symplectic_floor_non_vacuous
