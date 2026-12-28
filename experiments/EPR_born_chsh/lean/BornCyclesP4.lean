import BornCHSH
import BornCHSH_Phi

/-!
# Phase 6 : Cycles généraux à 2n arêtes (P4), 6-cycle Braunstein–Caves 3√3 et plancher symplectique

Préréglage : `prereg/P_BORN_2N_CYCLES_P4.md` (28 déc. 2026), complétant P4 de `prereg/EPR_BORN_OMEGA.md`
et P2 (6-cycle) de `prereg/EPR_CYCLE.md`.

Certifie sans `sorry` et sous les seuls axiomes standards :
1. **Critère général des résistances en série en Φ = π pour toute longueur `N ≥ 1`**
   (`born_general_cycle_series_resistance_le`) : si `w_last * (∑ i : Fin N, (w i)⁻¹) ≤ 1`,
   aucun quadruple/tuple `H`-unitaire de `BornVec` ne dépasse la borne classique `(∑ w i) - w_last`.
2. **6-cycle Braunstein–Caves (`n = 3`)** :
   - Borne supérieure exacte `born_six_cycle_le_three_sqrt_three` (`S_6 ≤ 3√3`) par identité SOS à 4 carrés.
   - Atteinte exacte `born_six_cycle_attained` (`S_6 = 3√3`) et violation classique (`4 < 3√3`).
3. **Seuil exact `w = 1/5` sur le 6-cycle et relèvement symplectique P3** :
   - `born_six_cycle_symplectic_floor_raises_threshold` : `S_(1,1,1,1,1,1/5) ≤ 24/5 - δ⁴/10 < 24/5`.
   - Témoin rationnel explicite de non-vacuité `born_six_cycle_symplectic_floor_non_vacuous` (`δ = 3/5`).
4. **Révision P4 sur tout cycle de longueur `N ≥ 1` pour `Φ ∈ (0, π)`**
   (`born_general_cycle_phi_beats_all_signs`) : le secteur `U(1)` bat strictement toutes les
   `2^(N+1)` assignations classiques `±1` dès que `w_last > 0` et `0 < Φ < π`.
-/

namespace BornCyclesP4

open BornCHSH
open BornCHSHPhi

/-!
## Partie 1 : Critère général des résistances en série pour toute longueur N (P4 en Φ = π)
-/

/-- Somme télescopique sur `Fin N` : `∑ i, (f i.castSucc - f i.succ) = f 0 - f (Fin.last N)`. -/
theorem fin_sum_sub_telescope : ∀ (N : ℕ) (f : Fin (N + 1) → ℝ),
    ∑ i : Fin N, (f i.castSucc - f i.succ) = f 0 - f (Fin.last N)
  | 0, f => by simp
  | n + 1, f => by
    rw [Fin.sum_univ_castSucc]
    have ih := fin_sum_sub_telescope n (fun j : Fin (n + 1) => f j.castSucc)
    have hcast : ∀ i : Fin n,
        f i.castSucc.castSucc - f i.castSucc.succ =
          (fun j : Fin (n + 1) => f j.castSucc) i.castSucc -
          (fun j : Fin (n + 1) => f j.castSucc) i.succ := by
      intro i; rfl
    simp_rw [hcast]
    rw [ih]
    have h0 : (0 : Fin (n + 1)).castSucc = (0 : Fin (n + 2)) := rfl
    have hlast : (Fin.last n).castSucc = (Fin.last n).castSucc := rfl
    have hsucc : (Fin.last n).succ = Fin.last (n + 1) := by ext; simp
    rw [h0, hsucc]
    ring

/-- Inégalité de Cauchy-Schwarz pondérée sur `Fin N` :
    `(∑ d_i)² ≤ (∑ w_i⁻¹) · (∑ w_i · d_i²)`. -/
theorem weighted_cauchy_schwarz_fin {N : ℕ} (w d : Fin N → ℝ) (hw : ∀ i, 0 < w i) :
    (∑ i : Fin N, d i) ^ 2 ≤
      (∑ i : Fin N, (w i)⁻¹) * (∑ i : Fin N, w i * (d i) ^ 2) := by
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ
    (fun i : Fin N => (Real.sqrt (w i))⁻¹)
    (fun i : Fin N => Real.sqrt (w i) * d i)
  have hlhs : ∑ i : Fin N, (Real.sqrt (w i))⁻¹ * (Real.sqrt (w i) * d i) = ∑ i : Fin N, d i := by
    apply Finset.sum_congr rfl
    intro i _
    have hs : Real.sqrt (w i) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (hw i))
    field_simp [hs]
  have hr1 : ∑ i : Fin N, ((Real.sqrt (w i))⁻¹) ^ 2 = ∑ i : Fin N, (w i)⁻¹ := by
    apply Finset.sum_congr rfl
    intro i _
    rw [inv_pow, Real.sq_sqrt (le_of_lt (hw i))]
  have hr2 : ∑ i : Fin N, (Real.sqrt (w i) * d i) ^ 2 = ∑ i : Fin N, w i * (d i) ^ 2 := by
    apply Finset.sum_congr rfl
    intro i _
    rw [mul_pow, Real.sq_sqrt (le_of_lt (hw i))]
  rw [hlhs, hr1, hr2] at hcs
  exact hcs

/-- Identité de distance pour vecteurs `H`-unitaires : `H(u - v, u - v) = 2 - 2 · H(u, v)`. -/
theorem H_sub_unit (u v : BornVec) (hu : H u u = 1) (hv : H v v = 1) :
    H (sub u v) (sub u v) = 2 - 2 * H u v := by
  have h : H (sub u v) (sub u v) = H u u - 2 * H u v + H v v := by
    simp only [H, sub, dot2]; ring
  linarith

/-- **Théorème P4 général (toute longueur de cycle `N`)** :
    Pour tout `N : ℕ`, tous vecteurs `H`-unitaires `a : Fin (N + 1) → BornVec`, tous poids
    `w : Fin N → ℝ` (`> 0`) et `w_last ≥ 0`, si le critère des résistances en série
    `w_last * (∑ i, (w i)⁻¹) ≤ 1` est satisfait, alors aucun avantage vectoriel n'est possible :
    `∑ i, w i * H(a_i, a_{i+1}) - w_last * H(a_0, a_N) ≤ (∑ i, w i) - w_last`. -/
theorem born_general_cycle_series_resistance_le (N : ℕ)
    (a : Fin (N + 1) → BornVec) (w : Fin N → ℝ) (w_last : ℝ)
    (ha : ∀ k : Fin (N + 1), H (a k) (a k) = 1)
    (hw : ∀ i : Fin N, 0 < w i) (hwl : 0 ≤ w_last)
    (hres : w_last * (∑ i : Fin N, (w i)⁻¹) ≤ 1) :
    (∑ i : Fin N, w i * H (a i.castSucc) (a i.succ)) - w_last * H (a 0) (a (Fin.last N)) ≤
      (∑ i : Fin N, w i) - w_last := by
  have hcoord : ∀ (c : BornVec → ℝ),
      w_last * (c (a 0) - c (a (Fin.last N))) ^ 2 ≤
        ∑ i : Fin N, w i * (c (a i.castSucc) - c (a i.succ)) ^ 2 := by
    intro c
    have htel : c (a 0) - c (a (Fin.last N)) =
        ∑ i : Fin N, (c (a i.castSucc) - c (a i.succ)) :=
      (fin_sum_sub_telescope N (fun k => c (a k))).symm
    rw [htel]
    have hcs := weighted_cauchy_schwarz_fin w (fun i => c (a i.castSucc) - c (a i.succ)) hw
    have hsum_nn : 0 ≤ ∑ i : Fin N, w i * (c (a i.castSucc) - c (a i.succ)) ^ 2 :=
      Finset.sum_nonneg (fun i _ => mul_nonneg (le_of_lt (hw i)) (sq_nonneg _))
    have hmul := mul_le_mul_of_nonneg_left hcs hwl
    have hstep : w_last * ((∑ i : Fin N, (w i)⁻¹) *
        (∑ i : Fin N, w i * (c (a i.castSucc) - c (a i.succ)) ^ 2)) ≤
        1 * (∑ i : Fin N, w i * (c (a i.castSucc) - c (a i.succ)) ^ 2) := by
      rw [← mul_assoc]
      exact mul_le_mul_of_nonneg_right hres hsum_nn
    linarith
  have h1 := hcoord (fun u => u.x.1)
  have h2 := hcoord (fun u => u.x.2)
  have h3 := hcoord (fun u => u.xt.1)
  have h4 := hcoord (fun u => u.xt.2)
  have hdist : w_last * H (sub (a 0) (a (Fin.last N))) (sub (a 0) (a (Fin.last N))) ≤
      ∑ i : Fin N, w i * H (sub (a i.castSucc) (a i.succ)) (sub (a i.castSucc) (a i.succ)) := by
    have hlhs_eq : w_last * H (sub (a 0) (a (Fin.last N))) (sub (a 0) (a (Fin.last N))) =
        w_last * ((a 0).x.1 - (a (Fin.last N)).x.1) ^ 2 +
        w_last * ((a 0).x.2 - (a (Fin.last N)).x.2) ^ 2 +
        w_last * ((a 0).xt.1 - (a (Fin.last N)).xt.1) ^ 2 +
        w_last * ((a 0).xt.2 - (a (Fin.last N)).xt.2) ^ 2 := by
      simp only [H, sub, dot2]; ring
    have hrhs_eq :
        ∑ i : Fin N, w i * H (sub (a i.castSucc) (a i.succ)) (sub (a i.castSucc) (a i.succ)) =
        (∑ i : Fin N, w i * ((a i.castSucc).x.1 - (a i.succ).x.1) ^ 2) +
        (∑ i : Fin N, w i * ((a i.castSucc).x.2 - (a i.succ).x.2) ^ 2) +
        (∑ i : Fin N, w i * ((a i.castSucc).xt.1 - (a i.succ).xt.1) ^ 2) +
        (∑ i : Fin N, w i * ((a i.castSucc).xt.2 - (a i.succ).xt.2) ^ 2) := by
      simp only [← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl
      intro i _
      simp only [H, sub, dot2]; ring
    rw [hlhs_eq, hrhs_eq]
    linarith
  have hstep_sum :
      ∑ i : Fin N, w i * H (sub (a i.castSucc) (a i.succ)) (sub (a i.castSucc) (a i.succ)) =
        2 * (∑ i : Fin N, w i) - 2 * (∑ i : Fin N, w i * H (a i.castSucc) (a i.succ)) := by
    have hcongr : ∀ i : Fin N,
        w i * H (sub (a i.castSucc) (a i.succ)) (sub (a i.castSucc) (a i.succ)) =
          2 * w i - 2 * (w i * H (a i.castSucc) (a i.succ)) := by
      intro i
      rw [H_sub_unit (a i.castSucc) (a i.succ) (ha i.castSucc) (ha i.succ)]
      ring
    simp_rw [hcongr]
    rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
  rw [H_sub_unit (a 0) (a (Fin.last N)) (ha 0) (ha (Fin.last N)), hstep_sum] at hdist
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

/-!
## Partie 4 : Révision P4 pour toute longueur de cycle N ≥ 1 en Φ ∈ (0, π)
-/

/-- Fonctionnelle Born à holonomie `Φ` sur un cycle de longueur `N + 1`. -/
noncomputable def cyclePhi (N : ℕ) (w : Fin N → ℝ) (w_last Φ : ℝ)
    (a : Fin (N + 1) → BornVec) : ℝ :=
  (∑ i : Fin N, w i * H (a i.castSucc) (a i.succ)) +
    w_last * H (a (Fin.last N)) (rotPhi Φ (a 0))

/-- Fonctionnelle classique par signes réels `±1` sur un cycle de longueur `N + 1`. -/
noncomputable def cycleClassicalPhi (N : ℕ) (w : Fin N → ℝ) (w_last Φ : ℝ)
    (s : Fin (N + 1) → Bool) : ℝ :=
  (∑ i : Fin N, w i * (spinR (s i.castSucc) * spinR (s i.succ))) +
    w_last * Real.cos Φ * (spinR (s (Fin.last N)) * spinR (s 0))

/-- **Théorème P4 révisé (toute longueur `N ≥ 1`, `Φ ∈ (0, π)`)** :
    Dès que `w_last > 0` et `0 < Φ < π`, une rotation `U(1)` du seul sommet terminal `a_N`
    bat strictement TOUTES les `2^(N+1)` assignations classiques `±1`.
    La frontière par résistance équivalente `R_eq = ∑ 1/w_i` est donc strictement propre à `Φ = π`. -/
theorem born_general_cycle_phi_beats_all_signs (N : ℕ) (hN : 1 ≤ N)
    (w : Fin N → ℝ) (w_last Φ : ℝ)
    (hwl : 0 < w_last) (hΦ0 : 0 < Φ) (hΦpi : Φ < Real.pi) :
    ∃ a : Fin (N + 1) → BornVec,
      (∀ k, isU1 (a k)) ∧
      (∀ k, H (a k) (a k) = 1) ∧
      ∀ s : Fin (N + 1) → Bool,
        cycleClassicalPhi N w w_last Φ s < cyclePhi N w w_last Φ a := by
  have hsin : Real.sin Φ ≠ 0 := ne_of_gt (Real.sin_pos_of_pos_of_lt_pi hΦ0 hΦpi)
  obtain ⟨s, hs_max⟩ := Finite.exists_max (cycleClassicalPhi N w w_last Φ)
  let prev : Fin N := ⟨N - 1, by omega⟩
  have hprev_succ : prev.succ = Fin.last N := by ext; simp [prev]; omega
  let p : ℝ := w prev * spinR (s prev.castSucc) + w_last * spinR (s 0) * Real.cos Φ
  let q : ℝ := w_last * spinR (s 0) * Real.sin Φ
  have hq_pos : 0 < q ^ 2 := by
    have hs0_ne : spinR (s 0) ≠ 0 := by cases s 0 <;> norm_num [spinR]
    exact sq_pos_of_ne_zero (mul_ne_zero (mul_ne_zero (ne_of_gt hwl) hs0_ne) hsin)
  have hrad_pos : 0 < p ^ 2 + q ^ 2 := by nlinarith [sq_nonneg p]
  let R : ℝ := Real.sqrt (p ^ 2 + q ^ 2)
  have hR_pos : 0 < R := Real.sqrt_pos.mpr hrad_pos
  have hR_ne : R ≠ 0 := ne_of_gt hR_pos
  have hR_sq : R ^ 2 = p ^ 2 + q ^ 2 := Real.sq_sqrt (le_of_lt hrad_pos)
  let a : Fin (N + 1) → BornVec := fun k =>
    if k = Fin.last N then ⟨(p / R, 0), (q / R, 0)⟩ else ⟨(spinR (s k), 0), (0, 0)⟩
  have ha0 : a 0 = ⟨(spinR (s 0), 0), (0, 0)⟩ := by
    have h0ne : (0 : Fin (N + 1)) ≠ Fin.last N := by
      intro h; have := congrArg Fin.val h; simp at this; omega
    simp [a, h0ne]
  have haLast : a (Fin.last N) = ⟨(p / R, 0), (q / R, 0)⟩ := by simp [a]
  have haU1 : ∀ k, isU1 (a k) := by
    intro k; dsimp only [a]; split_ifs <;> exact ⟨rfl, rfl⟩
  have haUnit : ∀ k, H (a k) (a k) = 1 := by
    intro k; dsimp only [a]; split_ifs
    · simp only [H, dot2]; field_simp [hR_ne]; nlinarith [hR_sq]
    · simp only [H, dot2]; have := spinR_sq (s k); linarith
  have hstrict_s : cycleClassicalPhi N w w_last Φ s < cyclePhi N w w_last Φ a := by
    have hsplit_a :
        ∑ i : Fin N, w i * H (a i.castSucc) (a i.succ) =
          (∑ i ∈ Finset.univ.erase prev, w i * H (a i.castSucc) (a i.succ)) +
            w prev * H (a prev.castSucc) (a prev.succ) := by
      rw [add_comm]
      exact (Finset.add_sum_erase Finset.univ
        (fun i : Fin N => w i * H (a i.castSucc) (a i.succ)) (Finset.mem_univ prev)).symm
    have hsplit_c :
        ∑ i : Fin N, w i * (spinR (s i.castSucc) * spinR (s i.succ)) =
          (∑ i ∈ Finset.univ.erase prev, w i * (spinR (s i.castSucc) * spinR (s i.succ))) +
            w prev * (spinR (s prev.castSucc) * spinR (s prev.succ)) := by
      rw [add_comm]
      exact (Finset.add_sum_erase Finset.univ
        (fun i : Fin N => w i * (spinR (s i.castSucc) * spinR (s i.succ))) (Finset.mem_univ prev)).symm
    have hrest_eq :
        ∑ i ∈ Finset.univ.erase prev, w i * H (a i.castSucc) (a i.succ) =
          ∑ i ∈ Finset.univ.erase prev, w i * (spinR (s i.castSucc) * spinR (s i.succ)) := by
      apply Finset.sum_congr rfl
      intro i hi
      have hne_prev : i ≠ prev := (Finset.mem_erase.mp hi).1
      have hcs_ne : i.castSucc ≠ Fin.last N := Fin.castSucc_lt_last i |>.ne
      have hsuc_ne : i.succ ≠ Fin.last N := by
        intro h
        apply hne_prev
        ext
        have hv := congrArg Fin.val h
        simp [prev] at hv ⊢
        omega
      simp only [a, hcs_ne, hsuc_ne, ↓reduceIte, H, dot2]; ring
    have hprev_cs_ne : prev.castSucc ≠ Fin.last N := Fin.castSucc_lt_last prev |>.ne
    have hlast_a :
        w prev * H (a prev.castSucc) (a prev.succ) + w_last * H (a (Fin.last N)) (rotPhi Φ (a 0)) = R := by
      rw [hprev_succ, haLast, ha0]
      simp only [a, hprev_cs_ne, ↓reduceIte, H, rotPhi, dot2]
      have h1 : w prev * (spinR (s prev.castSucc) * (p / R) + 0 * 0 + (0 * (q / R) + 0 * 0)) +
          w_last * (p / R * (Real.cos Φ * spinR (s 0) - Real.sin Φ * 0) + 0 * (Real.cos Φ * 0 - Real.sin Φ * 0) +
            (q / R * (Real.sin Φ * spinR (s 0) + Real.cos Φ * 0) + 0 * (Real.sin Φ * 0 + Real.cos Φ * 0))) =
          (p ^ 2 + q ^ 2) / R := by
        dsimp only [p, q]
        field_simp [hR_ne]
        ring
      rw [h1, ← hR_sq]
      field_simp [hR_ne]
    have hlast_c :
        w prev * (spinR (s prev.castSucc) * spinR (s prev.succ)) +
          w_last * Real.cos Φ * (spinR (s (Fin.last N)) * spinR (s 0)) =
        spinR (s (Fin.last N)) * p := by
      rw [hprev_succ]; simp only [p]; ring
    have hlt_R : spinR (s (Fin.last N)) * p < R := by
      have hsq1 : (spinR (s (Fin.last N))) ^ 2 = 1 := spinR_sq (s (Fin.last N))
      have hsq_lt : (spinR (s (Fin.last N)) * p) ^ 2 < R ^ 2 := by
        calc (spinR (s (Fin.last N)) * p) ^ 2 = (spinR (s (Fin.last N))) ^ 2 * p ^ 2 := by ring
          _ = p ^ 2 := by rw [hsq1, one_mul]
          _ < p ^ 2 + q ^ 2 := by linarith
          _ = R ^ 2 := hR_sq.symm
      nlinarith
    simp only [cycleClassicalPhi, cyclePhi]
    rw [hsplit_a, hsplit_c, hrest_eq]
    linarith
  exact ⟨a, haU1, haUnit, fun s' => lt_of_le_of_lt (hs_max s') hstrict_s⟩

/-!
## Partie 5 : Nécessité et équivalence exacte `↔` du critère des résistances en série pour TOUT N ≥ 1
(Phase 7, préréglage `prereg/P_BORN_GENERAL_IFF_REPRO.md` — projection stéréographique rationnelle,
sans racine carrée ni trigonométrie).
-/

/-- Paramétrisation stéréographique rationnelle du cercle unité `S¹ ⊂ BornVec`. -/
noncomputable def stereoVec (t : ℝ) : BornVec :=
  ⟨((1 - t ^ 2) / (1 + t ^ 2), (2 * t) / (1 + t ^ 2)), (0, 0)⟩

theorem stereoVec_unit (t : ℝ) : H (stereoVec t) (stereoVec t) = 1 := by
  have hden : 1 + t ^ 2 ≠ 0 := by positivity
  simp only [stereoVec, H, dot2]
  field_simp [hden]
  ring

theorem stereoVec_dist_sq (u v : ℝ) :
    H (sub (stereoVec u) (stereoVec v)) (sub (stereoVec u) (stereoVec v)) =
      4 * (u - v) ^ 2 / ((1 + u ^ 2) * (1 + v ^ 2)) := by
  have hu : 1 + u ^ 2 ≠ 0 := by positivity
  have hv : 1 + v ^ 2 ≠ 0 := by positivity
  simp only [stereoVec, H, sub, dot2]
  field_simp [hu, hv]
  ring

theorem stereoVec_dist_sq_le (u v : ℝ) :
    H (sub (stereoVec u) (stereoVec v)) (sub (stereoVec u) (stereoVec v)) ≤ 4 * (u - v) ^ 2 := by
  rw [stereoVec_dist_sq]
  have hge1 : (1 : ℝ) ≤ (1 + u ^ 2) * (1 + v ^ 2) := by
    nlinarith [sq_nonneg u, sq_nonneg v]
  have hpos : (0 : ℝ) < (1 + u ^ 2) * (1 + v ^ 2) := by linarith
  rw [div_le_iff₀ hpos]
  nlinarith [sq_nonneg (u - v)]

/-- Somme partielle des résistances inverses `∑_{j < k} (w j)⁻¹`. -/
noncomputable def prefixR {N : ℕ} (w : Fin N → ℝ) (k : Fin (N + 1)) : ℝ :=
  ∑ j : Fin N, if j.val < k.val then (w j)⁻¹ else 0

theorem prefixR_zero {N : ℕ} (w : Fin N → ℝ) : prefixR w 0 = 0 := by
  simp [prefixR]

theorem prefixR_last {N : ℕ} (w : Fin N → ℝ) :
    prefixR w (Fin.last N) = ∑ j : Fin N, (w j)⁻¹ := by
  simp [prefixR, Fin.is_lt]

theorem prefixR_succ_sub {N : ℕ} (w : Fin N → ℝ) (i : Fin N) :
    prefixR w i.succ - prefixR w i.castSucc = (w i)⁻¹ := by
  rw [prefixR, prefixR, ← Finset.sum_sub_distrib]
  have hpt : ∀ j : Fin N,
      (if j.val < i.succ.val then (w j)⁻¹ else 0) -
      (if j.val < i.castSucc.val then (w j)⁻¹ else 0) =
      if j = i then (w j)⁻¹ else 0 := by
    intro j
    by_cases hji : j = i
    · subst hji; simp
    · have hne : j.val ≠ i.val := fun h => hji (Fin.ext h)
      have hlt_iff : j.val < i.val + 1 ↔ j.val < i.val := by omega
      simp [Fin.val_succ, hlt_iff, hji]
  simp_rw [hpt]
  simp

/-- **Nécessité générale pour TOUT `N ≥ 1`** :
    dès que `1 < w_last * (∑ i : Fin N, (w i)⁻¹)`, il existe un tuple `H`-unitaire dans `BornVec`
    (construit rationnellement par projection stéréographique) qui bat strictement la borne classique
    `(∑ i, w i) - w_last`. -/
theorem born_general_cycle_series_resistance_necessary (N : ℕ) (hN : 1 ≤ N)
    (w : Fin N → ℝ) (w_last : ℝ)
    (hw : ∀ i : Fin N, 0 < w i) (_hwl : 0 < w_last)
    (hgt : 1 < w_last * (∑ i : Fin N, (w i)⁻¹)) :
    ∃ a : Fin (N + 1) → BornVec,
      (∀ k : Fin (N + 1), H (a k) (a k) = 1) ∧
      (∑ i : Fin N, w i) - w_last <
        (∑ i : Fin N, w i * H (a i.castSucc) (a i.succ)) - w_last * H (a 0) (a (Fin.last N)) := by
  set R : ℝ := ∑ i : Fin N, (w i)⁻¹
  have hR_pos : 0 < R := by
    let i0 : Fin N := ⟨0, by omega⟩
    have hi0 : 0 < (w i0)⁻¹ := inv_pos.mpr (hw i0)
    have hle : (w i0)⁻¹ ≤ R :=
      Finset.single_le_sum (fun i _ => le_of_lt (inv_pos.mpr (hw i))) (Finset.mem_univ i0)
    linarith
  set Δ : ℝ := w_last * R - 1
  have hΔ_pos : 0 < Δ := by linarith
  set ε : ℝ := Δ / (2 * R * (1 + Δ))
  have hε_pos : 0 < ε := by positivity
  have hεR_eq : ε * R = Δ / (2 * (1 + Δ)) := by
    dsimp only [ε]
    have hR_ne : R ≠ 0 := ne_of_gt hR_pos
    field_simp [hR_ne]
  have h1_lt : 1 + (ε * R) ^ 2 < w_last * R := by
    set x := ε * R
    have hx_pos : 0 < x := by positivity
    have hx_lt_one : x < 1 := by
      rw [show x = Δ / (2 * (1 + Δ)) from hεR_eq, div_lt_one (by positivity)]
      linarith
    have hx_lt_Δ : x < Δ := by
      rw [show x = Δ / (2 * (1 + Δ)) from hεR_eq, div_lt_iff₀ (by positivity)]
      nlinarith
    have hx_sq_lt : x ^ 2 < x := by nlinarith
    linarith
  let a : Fin (N + 1) → BornVec := fun k => stereoVec (ε * prefixR w k)
  have ha : ∀ k : Fin (N + 1), H (a k) (a k) = 1 := fun k => stereoVec_unit (ε * prefixR w k)
  have hsum_dist_le :
      ∑ i : Fin N, w i * H (sub (a i.castSucc) (a i.succ)) (sub (a i.castSucc) (a i.succ)) ≤
        4 * ε ^ 2 * R := by
    have hterm : ∀ i : Fin N,
        w i * H (sub (a i.castSucc) (a i.succ)) (sub (a i.castSucc) (a i.succ)) ≤
          4 * ε ^ 2 * (w i)⁻¹ := by
      intro i
      have hd := stereoVec_dist_sq_le (ε * prefixR w i.castSucc) (ε * prefixR w i.succ)
      have hdiff : ε * prefixR w i.castSucc - ε * prefixR w i.succ = -(ε * (w i)⁻¹) := by
        rw [← mul_sub, ← neg_sub (prefixR w i.succ), prefixR_succ_sub]
        ring
      rw [hdiff] at hd
      have hmul := mul_le_mul_of_nonneg_left hd (le_of_lt (hw i))
      have hwi_ne : w i ≠ 0 := ne_of_gt (hw i)
      have hrhs : w i * (4 * (-(ε * (w i)⁻¹)) ^ 2) = 4 * ε ^ 2 * (w i)⁻¹ := by
        field_simp [hwi_ne]
      linarith
    calc ∑ i : Fin N, w i * H (sub (a i.castSucc) (a i.succ)) (sub (a i.castSucc) (a i.succ))
        ≤ ∑ i : Fin N, (4 * ε ^ 2 * (w i)⁻¹) :=
          Finset.sum_le_sum (fun i _ => hterm i)
      _ = 4 * ε ^ 2 * R := by rw [← Finset.mul_sum]
  have hlast_dist :
      w_last * H (sub (a 0) (a (Fin.last N))) (sub (a 0) (a (Fin.last N))) =
        4 * ε ^ 2 * w_last * R ^ 2 / (1 + (ε * R) ^ 2) := by
    dsimp only [a]
    have hlastR : prefixR w (Fin.last N) = R := prefixR_last w
    rw [stereoVec_dist_sq, prefixR_zero, hlastR]
    have hden : 1 + (ε * R) ^ 2 ≠ 0 := by positivity
    field_simp [hden]
    ring
  have hdist_lt :
      ∑ i : Fin N, w i * H (sub (a i.castSucc) (a i.succ)) (sub (a i.castSucc) (a i.succ)) <
        w_last * H (sub (a 0) (a (Fin.last N))) (sub (a 0) (a (Fin.last N))) := by
    rw [hlast_dist]
    have hstrict : 4 * ε ^ 2 * R < 4 * ε ^ 2 * w_last * R ^ 2 / (1 + (ε * R) ^ 2) := by
      have hden_pos : 0 < 1 + (ε * R) ^ 2 := by positivity
      rw [lt_div_iff₀ hden_pos]
      have hfac : 0 < 4 * ε ^ 2 * R := by positivity
      nlinarith
    linarith
  have hstep_sum :
      ∑ i : Fin N, w i * H (sub (a i.castSucc) (a i.succ)) (sub (a i.castSucc) (a i.succ)) =
        2 * (∑ i : Fin N, w i) - 2 * (∑ i : Fin N, w i * H (a i.castSucc) (a i.succ)) := by
    have hcongr : ∀ i : Fin N,
        w i * H (sub (a i.castSucc) (a i.succ)) (sub (a i.castSucc) (a i.succ)) =
          2 * w i - 2 * (w i * H (a i.castSucc) (a i.succ)) := by
      intro i
      rw [H_sub_unit (a i.castSucc) (a i.succ) (ha i.castSucc) (ha i.succ)]
      ring
    simp_rw [hcongr]
    rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
  rw [H_sub_unit (a 0) (a (Fin.last N)) (ha 0) (ha (Fin.last N)), hstep_sum] at hdist_lt
  exact ⟨a, ha, by linarith⟩

/-- **Équivalence exacte `↔` du critère des résistances en série pour TOUTE longueur de cycle `N ≥ 1`** :
    un avantage vectoriel dans l'espace de Born existe ssi `1 < w_last * (∑ i : Fin N, (w i)⁻¹)`.
    Unifie CHSH (`N = 3`), Braunstein–Caves (`N = 5`) et tous les `(N + 1)`-cycles frustrés. -/
theorem born_general_cycle_series_resistance_iff (N : ℕ) (hN : 1 ≤ N)
    (w : Fin N → ℝ) (w_last : ℝ)
    (hw : ∀ i : Fin N, 0 < w i) (hwl : 0 < w_last) :
    (∃ a : Fin (N + 1) → BornVec,
      (∀ k : Fin (N + 1), H (a k) (a k) = 1) ∧
      (∑ i : Fin N, w i) - w_last <
        (∑ i : Fin N, w i * H (a i.castSucc) (a i.succ)) - w_last * H (a 0) (a (Fin.last N))) ↔
    1 < w_last * (∑ i : Fin N, (w i)⁻¹) := by
  constructor
  · rintro ⟨a, ha, hgt⟩
    by_contra hle
    push_neg at hle
    have hbd := born_general_cycle_series_resistance_le N a w w_last ha hw (le_of_lt hwl) hle
    linarith
  · exact born_general_cycle_series_resistance_necessary N hN w w_last hw hwl

end BornCyclesP4

#print axioms BornCyclesP4.born_general_cycle_series_resistance_le
#print axioms BornCyclesP4.born_six_cycle_le_three_sqrt_three
#print axioms BornCyclesP4.born_six_cycle_attained
#print axioms BornCyclesP4.born_six_cycle_violates_classical
#print axioms BornCyclesP4.born_six_cycle_one_fifth_gap
#print axioms BornCyclesP4.born_six_cycle_symplectic_floor_raises_threshold
#print axioms BornCyclesP4.born_six_cycle_symplectic_floor_non_vacuous
#print axioms BornCyclesP4.born_general_cycle_phi_beats_all_signs
#print axioms BornCyclesP4.born_general_cycle_series_resistance_necessary
#print axioms BornCyclesP4.born_general_cycle_series_resistance_iff
