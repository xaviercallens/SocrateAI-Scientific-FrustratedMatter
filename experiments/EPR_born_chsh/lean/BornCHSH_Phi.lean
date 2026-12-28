import BornCHSH
import BornCHSH_Series
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-!
# Phase 4 (Partie 9) : Mécanisation Lean 4 de P1 et P2 pour l'holonomie symplectique Φ ∈ (0, π)

Préréglage : `prereg/P_BORN_PHI_P1_P2.md` (28 déc. 2026), étendant `prereg/EPR_BORN_OMEGA.md`.
Certifie sans `sorry` et sous les seuls axiomes standards :
1. **P1 (`born_phi_strict_advantage_open_interval`)** : pour tout `Φ ∈ (0, π)` (`0 < sin Φ`) et
   tous poids `w1, w2, w3, w4 > 0`, il existe des vecteurs `H`-unitaires dans le secteur `U(1)`
   battant strictement TOUTES les 16 assignations de signes classiques `±1`. Le seuil `1/3` est
   donc strictement singulier en `Φ = π` (où `sin π = 0`).
2. **P2 (`born_phi_dimensional_collapse`)** : pour tout `Φ` avec `0 ≤ sin Φ` (en particulier
   `Φ ∈ [0, π]`), tous poids `w1, w2, w3, w4 > 0`, et tout quadruple `H`-unitaire 4D
   `(u0, u1, v0, v1 : BornVec)`, il existe un quadruple `H`-unitaire dans le secteur `U(1)` (`d = 1`)
   de valeur supérieure ou égale (`S_w^B(Φ) = S_w^{U1}(Φ)`).
3. **Témoins négatifs N1–N3** : `Φ = 0` (aucun avantage), `Φ = π` (réduction exacte à
   `BornCHSH.bornWeighted`), `w4 = 0` (arbre ouvert, aucun avantage).
-/

namespace BornCHSHPhi

open BornCHSH
/-- Rotation symplectique `e^{iΦ}` agissant sur `V = ℝ² × ℝ² ≅ ℂ²` :
    `(x, xt) ↦ (cos Φ · x - sin Φ · xt, sin Φ · x + cos Φ · xt)`. -/
noncomputable def rotPhi (Φ : ℝ) (w : BornVec) : BornVec :=
  ⟨(Real.cos Φ * w.x.1 - Real.sin Φ * w.xt.1,
    Real.cos Φ * w.x.2 - Real.sin Φ * w.xt.2),
   (Real.sin Φ * w.x.1 + Real.cos Φ * w.xt.1,
    Real.sin Φ * w.x.2 + Real.cos Φ * w.xt.2)⟩
/-- Compatibilité hermitienne : `H(u, e^{iΦ} w) = cos Φ · H(u, w) - sin Φ · ω(u, w) = Re(e^{iΦ} h(u, w))`. -/
theorem H_rotPhi_eq (Φ : ℝ) (u w : BornVec) :
    H u (rotPhi Φ w) = Real.cos Φ * H u w - Real.sin Φ * omega u w := by
  simp only [H, omega, rotPhi, dot2]
  ring
/-- `rotPhi Φ` est une isométrie de la métrique généralisée `H`. -/
theorem rotPhi_isometry (Φ : ℝ) (w : BornVec) :
    H (rotPhi Φ w) (rotPhi Φ w) = H w w := by
  have hcs : Real.cos Φ ^ 2 + Real.sin Φ ^ 2 = 1 := Real.cos_sq_add_sin_sq Φ
  simp only [H, rotPhi, dot2]
  linear_combination (w.x.1 ^ 2 + w.x.2 ^ 2 + w.xt.1 ^ 2 + w.xt.2 ^ 2) * hcs
/-- Fonctionnelle Born avec holonomie symplectique `Φ` :
    `S_w(Φ) = Re(w1·h(u0, Jv0) + w2·h(u0, Jv1) + w3·h(u1, Jv0) + w4·e^{iΦ}·h(u1, Jv1))`. -/
noncomputable def bornPhi (w1 w2 w3 w4 Φ : ℝ) (u0 u1 v0 v1 : BornVec) : ℝ :=
  w1 * eta u0 v0 + w2 * eta u0 v1 + w3 * eta u1 v0 + w4 * H u1 (rotPhi Φ (J v1))
/-- Valeur réelle d'un spin booléen `∈ {-1, +1}`. -/
def spinR (b : Bool) : ℝ := if b then 1 else -1
theorem spinR_sq (b : Bool) : (spinR b) ^ 2 = 1 := by
  cases b <;> norm_num [spinR]
/-- Fonctionnelle classique par signes réels `±1` à holonomie `Φ`. -/
noncomputable def classicalPhi (w1 w2 w3 w4 Φ : ℝ) (a0 a1 b0 b1 : Bool) : ℝ :=
  w1 * (spinR a0 * spinR b0) + w2 * (spinR a0 * spinR b1) +
  w3 * (spinR a1 * spinR b0) + w4 * Real.cos Φ * (spinR a1 * spinR b1)
/-- Secteur `U(1)` (`d = 1`) dans `BornVec` : deuxième coordonnée complexe nulle. -/
def isU1 (u : BornVec) : Prop := u.x.2 = 0 ∧ u.xt.2 = 0
/-- Lemmes linéaires sur `H`. -/
theorem H_lincomb_right (a b : ℝ) (u v w : BornVec) :
    H u (add (smul a v) (smul b w)) = a * H u v + b * H u w := by
  simp only [H, add, smul, dot2]; ring

theorem H_lincomb_norm (a b : ℝ) (u v : BornVec) :
    H (add (smul a u) (smul b v)) (add (smul a u) (smul b v)) =
      a ^ 2 * H u u + b ^ 2 * H v v + 2 * a * b * H u v := by
  simp only [H, add, smul, dot2]; ring

theorem H_le_sqrt_of_unit (u w : BornVec) (hu : H u u = 1) :
    H u w ≤ Real.sqrt (H w w) := by
  have hcs := H_cauchy_schwarz_sq u w
  rw [hu, one_mul] at hcs
  have hw_nn : 0 ≤ H w w := H_self_nonneg w
  have hsq : (Real.sqrt (H w w)) ^ 2 = H w w := Real.sq_sqrt hw_nn
  have hrt_nn : 0 ≤ Real.sqrt (H w w) := Real.sqrt_nonneg _
  nlinarith

/-!
## Partie A : Preuve de P1 — Aucun seuil pour Φ ∈ (0, π)
-/

private theorem exists_max_bool (f : Bool → ℝ) : ∃ b : Bool, ∀ b' : Bool, f b' ≤ f b := by
  by_cases h : f false ≤ f true
  · refine ⟨true, fun b' => by cases b' <;> linarith⟩
  · refine ⟨false, fun b' => by cases b' <;> linarith⟩
/-- L'optimum classique sur les 16 assignations de signes `Bool⁴` est atteint. -/
theorem exists_opt_classical_sign (w1 w2 w3 w4 Φ : ℝ) :
    ∃ a0 a1 b0 b1 : Bool, ∀ a0' a1' b0' b1' : Bool,
      classicalPhi w1 w2 w3 w4 Φ a0' a1' b0' b1' ≤ classicalPhi w1 w2 w3 w4 Φ a0 a1 b0 b1 := by
  let g3 (a0 a1 b0 : Bool) : ℝ := max (classicalPhi w1 w2 w3 w4 Φ a0 a1 b0 false)
                                      (classicalPhi w1 w2 w3 w4 Φ a0 a1 b0 true)
  let g2 (a0 a1 : Bool) : ℝ := max (g3 a0 a1 false) (g3 a0 a1 true)
  let g1 (a0 : Bool) : ℝ := max (g2 a0 false) (g2 a0 true)
  obtain ⟨a0, ha0⟩ := exists_max_bool g1
  obtain ⟨a1, ha1⟩ := exists_max_bool (g2 a0)
  obtain ⟨b0, hb0⟩ := exists_max_bool (g3 a0 a1)
  obtain ⟨b1, hb1⟩ := exists_max_bool (classicalPhi w1 w2 w3 w4 Φ a0 a1 b0)
  refine ⟨a0, a1, b0, b1, fun a0' a1' b0' b1' => ?_⟩
  have h4 : classicalPhi w1 w2 w3 w4 Φ a0' a1' b0' b1' ≤ g3 a0' a1' b0' := by
    cases b1' <;> simp [g3]
  have h3 : g3 a0' a1' b0' ≤ g2 a0' a1' := by
    cases b0' <;> simp [g2]
  have h2 : g2 a0' a1' ≤ g1 a0' := by
    cases a1' <;> simp [g1]
  have h1 : g1 a0' ≤ g1 a0 := ha0 a0'
  have heq1 : g1 a0 = g2 a0 a1 := by
    apply le_antisymm
    · exact max_le (ha1 false) (ha1 true)
    · cases a1 <;> simp [g1]
  have heq2 : g2 a0 a1 = g3 a0 a1 b0 := by
    apply le_antisymm
    · exact max_le (hb0 false) (hb0 true)
    · cases b0 <;> simp [g2]
  have heq3 : g3 a0 a1 b0 = classicalPhi w1 w2 w3 w4 Φ a0 a1 b0 b1 := by
    apply le_antisymm
    · exact max_le (hb1 false) (hb1 true)
    · cases b1 <;> simp [g3]
  linarith
/-- Pour toute assignation de signes `(a0, a1, b0, b1)`, si `w4 > 0` et `sin Φ ≠ 0`,
    une rotation `U(1)` du seul vecteur `u1` bat strictement cette assignation classique. -/
theorem born_phi_beats_given_sign (w1 w2 w3 w4 Φ : ℝ) (a0 a1 b0 b1 : Bool)
    (hw4 : 0 < w4) (hsin : Real.sin Φ ≠ 0) :
    ∃ u0 u1 v0 v1 : BornVec,
      isU1 u0 ∧ isU1 u1 ∧ isU1 v0 ∧ isU1 v1 ∧
      H u0 u0 = 1 ∧ H u1 u1 = 1 ∧ H v0 v0 = 1 ∧ H v1 v1 = 1 ∧
      classicalPhi w1 w2 w3 w4 Φ a0 a1 b0 b1 < bornPhi w1 w2 w3 w4 Φ u0 u1 v0 v1 := by
  let p : ℝ := w3 * spinR b0 + w4 * spinR b1 * Real.cos Φ
  let q : ℝ := w4 * spinR b1 * Real.sin Φ
  have hsb1 : (spinR b1) ^ 2 = 1 := spinR_sq b1
  have hq_sq_pos : 0 < q ^ 2 := by
    have hq_ne : q ≠ 0 := by
      have hb1_ne : spinR b1 ≠ 0 := by cases b1 <;> norm_num [spinR]
      exact mul_ne_zero (mul_ne_zero (ne_of_gt hw4) hb1_ne) hsin
    exact sq_pos_of_ne_zero hq_ne
  have hrad_pos : 0 < p ^ 2 + q ^ 2 := by nlinarith [sq_nonneg p]
  let R : ℝ := Real.sqrt (p ^ 2 + q ^ 2)
  have hR_pos : 0 < R := Real.sqrt_pos.mpr hrad_pos
  have hR_ne : R ≠ 0 := ne_of_gt hR_pos
  have hR_sq : R ^ 2 = p ^ 2 + q ^ 2 := Real.sq_sqrt (le_of_lt hrad_pos)
  let u0 : BornVec := ⟨(spinR a0, 0), (0, 0)⟩
  let u1 : BornVec := ⟨(p / R, 0), (q / R, 0)⟩
  let v0 : BornVec := ⟨(0, 0), (spinR b0, 0)⟩
  let v1 : BornVec := ⟨(0, 0), (spinR b1, 0)⟩
  refine ⟨u0, u1, v0, v1, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · exact ⟨rfl, rfl⟩
  · exact ⟨rfl, rfl⟩
  · exact ⟨rfl, rfl⟩
  · exact ⟨rfl, rfl⟩
  · simp [u0, H, dot2]; have := spinR_sq a0; linarith
  · simp only [u1, H, dot2]
    field_simp [hR_ne]
    nlinarith [hR_sq]
  · simp [v0, H, dot2]; have := spinR_sq b0; linarith
  · simp [v1, H, dot2]; linarith
  · have hval : bornPhi w1 w2 w3 w4 Φ u0 u1 v0 v1 =
        w1 * (spinR a0 * spinR b0) + w2 * (spinR a0 * spinR b1) + R := by
      have hterm : w3 * eta u1 v0 + w4 * H u1 (rotPhi Φ (J v1)) = R := by
        have h1 : w3 * eta u1 v0 + w4 * H u1 (rotPhi Φ (J v1)) = (p ^ 2 + q ^ 2) / R := by
          simp only [u1, v0, v1, eta, H, rotPhi, J, dot2, p, q]
          field_simp [hR_ne]
          ring
        rw [h1, ← hR_sq]
        field_simp [hR_ne]
      have h0 : w1 * eta u0 v0 + w2 * eta u0 v1 =
          w1 * (spinR a0 * spinR b0) + w2 * (spinR a0 * spinR b1) := by
        simp only [u0, v0, v1, eta, dot2]; ring
      simp only [bornPhi]
      linarith
    have hcl : classicalPhi w1 w2 w3 w4 Φ a0 a1 b0 b1 =
        w1 * (spinR a0 * spinR b0) + w2 * (spinR a0 * spinR b1) + spinR a1 * p := by
      simp only [classicalPhi, p]; ring
    have hlt : spinR a1 * p < R := by
      have hsa1 : (spinR a1) ^ 2 = 1 := spinR_sq a1
      have hsq_lt : (spinR a1 * p) ^ 2 < R ^ 2 := by
        calc (spinR a1 * p) ^ 2 = (spinR a1) ^ 2 * p ^ 2 := by ring
          _ = p ^ 2 := by rw [hsa1, one_mul]
          _ < p ^ 2 + q ^ 2 := by linarith
          _ = R ^ 2 := hR_sq.symm
      nlinarith
    linarith
/-- **Théorème P1** : Pour tout `Φ ∈ (0, π)` et tous poids positifs `(w1, w2, w3, w4)`,
    le secteur `U(1)` de la géométrie de Born bat strictement TOUTES les assignations classiques `±1`.
    Il n'existe donc aucun seuil critique de disparition de l'avantage sur `(0, π)`. -/
theorem born_phi_strict_advantage_open_interval (w1 w2 w3 w4 Φ : ℝ)
    (_hw1 : 0 < w1) (_hw2 : 0 < w2) (_hw3 : 0 < w3) (hw4 : 0 < w4)
    (hΦ0 : 0 < Φ) (hΦpi : Φ < Real.pi) :
    ∃ u0 u1 v0 v1 : BornVec,
      isU1 u0 ∧ isU1 u1 ∧ isU1 v0 ∧ isU1 v1 ∧
      H u0 u0 = 1 ∧ H u1 u1 = 1 ∧ H v0 v0 = 1 ∧ H v1 v1 = 1 ∧
      ∀ a0 a1 b0 b1 : Bool,
        classicalPhi w1 w2 w3 w4 Φ a0 a1 b0 b1 < bornPhi w1 w2 w3 w4 Φ u0 u1 v0 v1 := by
  have hsin : Real.sin Φ ≠ 0 := ne_of_gt (Real.sin_pos_of_pos_of_lt_pi hΦ0 hΦpi)
  obtain ⟨a0, a1, b0, b1, hmax⟩ := exists_opt_classical_sign w1 w2 w3 w4 Φ
  obtain ⟨u0, u1, v0, v1, hu0_1, hu1_1, hv0_1, hv1_1, hu0, hu1, hv0, hv1, hlt⟩ :=
    born_phi_beats_given_sign w1 w2 w3 w4 Φ a0 a1 b0 b1 hw4 hsin
  refine ⟨u0, u1, v0, v1, hu0_1, hu1_1, hv0_1, hv1_1, hu0, hu1, hv0, hv1, fun a0' a1' b0' b1' => ?_⟩
  exact lt_of_le_of_lt (hmax a0' a1' b0' b1') hlt

/-!
## Partie B : Preuve de P2 — Effondrement dimensionnel exact `S_w^B(Φ) = S_w^{U1}(Φ)`
-/
/-- Alignement unitaire d'un vecteur `W` (préservant `isU1` même au cas dégénéré `H W W = 0`). -/
noncomputable def unitAlign (W : BornVec) : BornVec :=
  if H W W = 0 then ⟨(1, 0), (0, 0)⟩ else smul (1 / Real.sqrt (H W W)) W

theorem unitAlign_isU1 {W : BornVec} (hW : isU1 W) : isU1 (unitAlign W) := by
  unfold unitAlign
  split_ifs
  · exact ⟨rfl, rfl⟩
  · exact ⟨by simp [smul, hW.1], by simp [smul, hW.2]⟩

theorem unitAlign_unit (W : BornVec) : H (unitAlign W) (unitAlign W) = 1 := by
  unfold unitAlign
  split_ifs with h0
  · simp [H, dot2]
  · have hpos : 0 < H W W := lt_of_le_of_ne (H_self_nonneg W) (Ne.symm h0)
    have hr_ne : Real.sqrt (H W W) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hpos)
    have hsq : (Real.sqrt (H W W)) ^ 2 = H W W := Real.sq_sqrt (le_of_lt hpos)
    have hsm : H (smul (1 / Real.sqrt (H W W)) W) (smul (1 / Real.sqrt (H W W)) W) =
        (1 / Real.sqrt (H W W)) ^ 2 * H W W := by
      simp only [H, smul, dot2]; ring
    rw [hsm]
    field_simp [hr_ne]
    exact hsq.symm

theorem H_unitAlign_self (W : BornVec) : H (unitAlign W) W = Real.sqrt (H W W) := by
  unfold unitAlign
  split_ifs with h0
  · have hzero : W.x.1 = 0 ∧ W.x.2 = 0 ∧ W.xt.1 = 0 ∧ W.xt.2 = 0 := by
      simp only [H, dot2] at h0
      refine ⟨?_, ?_, ?_, ?_⟩ <;>
        nlinarith [mul_self_nonneg W.x.1, mul_self_nonneg W.x.2,
                   mul_self_nonneg W.xt.1, mul_self_nonneg W.xt.2]
    rw [h0, Real.sqrt_zero]
    simp [H, dot2, hzero.1, hzero.2.1, hzero.2.2.1, hzero.2.2.2]
  · have hpos : 0 < H W W := lt_of_le_of_ne (H_self_nonneg W) (Ne.symm h0)
    have hr_ne : Real.sqrt (H W W) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hpos)
    have hsq : (Real.sqrt (H W W)) ^ 2 = H W W := Real.sq_sqrt (le_of_lt hpos)
    have hsm : H (smul (1 / Real.sqrt (H W W)) W) W = (1 / Real.sqrt (H W W)) * H W W := by
      simp only [H, smul, dot2]; ring
    rw [hsm]
    field_simp [hr_ne]
    exact hsq.symm
/-- **Théorème P2 (Effondrement dimensionnel)** : Pour tout `Φ` avec `0 ≤ sin Φ` (en particulier
    `Φ ∈ [0, π]`), tous poids positifs `(w1, w2, w3, w4)`, et TOUT quadruple `H`-unitaire 4D
    `(u0, u1, v0, v1 : BornVec)`, il existe un quadruple `H`-unitaire dans le secteur `U(1)` (`d = 1`)
    atteignant une valeur au moins aussi grande (`S_w^B(Φ) = S_w^{U1}(Φ)`). -/
theorem born_phi_dimensional_collapse (w1 w2 w3 w4 Φ : ℝ)
    (_hw1 : 0 < w1) (_hw2 : 0 < w2) (hw3 : 0 < w3) (hw4 : 0 < w4)
    (hsin_nn : 0 ≤ Real.sin Φ)
    (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    ∃ u0' u1' v0' v1' : BornVec,
      isU1 u0' ∧ isU1 u1' ∧ isU1 v0' ∧ isU1 v1' ∧
      H u0' u0' = 1 ∧ H u1' u1' = 1 ∧ H v0' v0' = 1 ∧ H v1' v1' = 1 ∧
      bornPhi w1 w2 w3 w4 Φ u0 u1 v0 v1 ≤ bornPhi w1 w2 w3 w4 Φ u0' u1' v0' v1' := by
  set x : ℝ := H (J v0) (J v1)
  set y : ℝ := omega (J v0) (J v1)
  have hxy : x ^ 2 + y ^ 2 ≤ 1 := by
    have h := H_omega_cauchy_schwarz_sq (J v0) (J v1)
    rw [H_J_invariant v0 v0, H_J_invariant v1 v1, hv0, hv1, one_mul] at h
    exact h
  have h1mx : 0 ≤ 1 - x ^ 2 := by nlinarith [sq_nonneg y]
  set s : ℝ := Real.sqrt (1 - x ^ 2)
  have hs_sq : s ^ 2 = 1 - x ^ 2 := Real.sq_sqrt h1mx
  have hs_nn : 0 ≤ s := Real.sqrt_nonneg _
  have hneg_y_le_s : -y ≤ s := by
    have hy_sq : y ^ 2 ≤ s ^ 2 := by linarith
    nlinarith
  -- Majoration des termes en u0 et u1 sur BornVec 4D
  have hterm0 : w1 * eta u0 v0 + w2 * eta u0 v1 ≤
      Real.sqrt (w1 ^ 2 + w2 ^ 2 + 2 * w1 * w2 * x) := by
    let W0 := add (smul w1 (J v0)) (smul w2 (J v1))
    have hrew : w1 * eta u0 v0 + w2 * eta u0 v1 = H u0 W0 := by
      simp only [W0, eta_eq_H_J, H_lincomb_right]
    have hnorm : H W0 W0 = w1 ^ 2 + w2 ^ 2 + 2 * w1 * w2 * x := by
      simp only [W0, H_lincomb_norm, H_J_invariant, hv0, hv1, x]; ring
    rw [hrew, ← hnorm]
    exact H_le_sqrt_of_unit u0 W0 hu0
  have hterm1 : w3 * eta u1 v0 + w4 * H u1 (rotPhi Φ (J v1)) ≤
      Real.sqrt (w3 ^ 2 + w4 ^ 2 + 2 * w3 * w4 * (x * Real.cos Φ + s * Real.sin Φ)) := by
    let W1 := add (smul w3 (J v0)) (smul w4 (rotPhi Φ (J v1)))
    have hrew : w3 * eta u1 v0 + w4 * H u1 (rotPhi Φ (J v1)) = H u1 W1 := by
      simp only [W1, eta_eq_H_J, H_lincomb_right]
    have hnorm : H W1 W1 = w3 ^ 2 + w4 ^ 2 + 2 * w3 * w4 * (x * Real.cos Φ - y * Real.sin Φ) := by
      have hdot : H (J v0) (rotPhi Φ (J v1)) = x * Real.cos Φ - y * Real.sin Φ := by
        rw [H_rotPhi_eq]; simp only [x, y]; ring
      simp only [W1, H_lincomb_norm, rotPhi_isometry, H_J_invariant, hv0, hv1, hdot]; ring
    have hle1 : H u1 W1 ≤ Real.sqrt (H W1 W1) := H_le_sqrt_of_unit u1 W1 hu1
    have hle2 : H W1 W1 ≤ w3 ^ 2 + w4 ^ 2 + 2 * w3 * w4 * (x * Real.cos Φ + s * Real.sin Φ) := by
      rw [hnorm]
      have hprod : 0 ≤ 2 * w3 * w4 * Real.sin Φ := by positivity
      nlinarith
    rw [hrew]
    exact le_trans hle1 (Real.sqrt_le_sqrt hle2)
  -- Construction explicite dans le secteur U(1) (d = 1) atteignant exactement la borne
  let v0' : BornVec := ⟨(0, 0), (1, 0)⟩
  let v1' : BornVec := ⟨(-s, 0), (x, 0)⟩
  let W0' : BornVec := add (smul w1 (J v0')) (smul w2 (J v1'))
  let W1' : BornVec := add (smul w3 (J v0')) (smul w4 (rotPhi Φ (J v1')))
  let u0' : BornVec := unitAlign W0'
  let u1' : BornVec := unitAlign W1'
  have hW0'_u1 : isU1 W0' := by simp [W0', isU1, add, smul, J, v0', v1']
  have hW1'_u1 : isU1 W1' := by simp [W1', isU1, add, smul, rotPhi, J, v0', v1']
  have hv0'_unit : H v0' v0' = 1 := by simp [v0', H, dot2]
  have hv1'_unit : H v1' v1' = 1 := by simp [v1', H, dot2]; nlinarith [hs_sq]
  have hW0'_norm : H W0' W0' = w1 ^ 2 + w2 ^ 2 + 2 * w1 * w2 * x := by
    have hdot' : H (J v0') (J v1') = x := by simp [v0', v1', J, H, dot2]
    simp only [W0', H_lincomb_norm, H_J_invariant, hv0'_unit, hv1'_unit, hdot']; ring
  have hW1'_norm : H W1' W1' = w3 ^ 2 + w4 ^ 2 + 2 * w3 * w4 * (x * Real.cos Φ + s * Real.sin Φ) := by
    have hdot' : H (J v0') (rotPhi Φ (J v1')) = x * Real.cos Φ + s * Real.sin Φ := by
      simp [v0', v1', J, rotPhi, H, dot2]; ring
    simp only [W1', H_lincomb_norm, rotPhi_isometry, H_J_invariant, hv0'_unit, hv1'_unit, hdot']; ring
  refine ⟨u0', u1', v0', v1',
    unitAlign_isU1 hW0'_u1, unitAlign_isU1 hW1'_u1, ⟨rfl, rfl⟩, ⟨rfl, rfl⟩,
    unitAlign_unit W0', unitAlign_unit W1', hv0'_unit, hv1'_unit, ?_⟩
  have hval' : bornPhi w1 w2 w3 w4 Φ u0' u1' v0' v1' =
      Real.sqrt (H W0' W0') + Real.sqrt (H W1' W1') := by
    have h0' : w1 * eta u0' v0' + w2 * eta u0' v1' = H u0' W0' := by
      simp only [W0', eta_eq_H_J, H_lincomb_right]
    have h1' : w3 * eta u1' v0' + w4 * H u1' (rotPhi Φ (J v1')) = H u1' W1' := by
      simp only [W1', eta_eq_H_J, H_lincomb_right]
    simp only [bornPhi]
    rw [← H_unitAlign_self W0', ← H_unitAlign_self W1']
    linarith
  rw [hval', hW0'_norm, hW1'_norm]
  simp only [bornPhi]
  linarith

/-!
## Partie C : Témoins négatifs N1–N3
-/
/-- Témoin négatif N1 : en `Φ = 0` (sans frustration), `bornPhi ≤ w1 + w2 + w3 + w4`,
    atteint classiquement par les signes tous égaux à `+1` (avantage nul). -/
theorem born_phi_zero_le_sum (w1 w2 w3 w4 : ℝ)
    (hw1 : 0 ≤ w1) (hw2 : 0 ≤ w2) (hw3 : 0 ≤ w3) (hw4 : 0 ≤ w4)
    (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    bornPhi w1 w2 w3 w4 0 u0 u1 v0 v1 ≤ w1 + w2 + w3 + w4 := by
  have hrot0 : rotPhi 0 (J v1) = J v1 := by
    cases v1 with | mk x xt =>
    cases x; cases xt
    simp [rotPhi, J]
  have hle1 : ∀ u v : BornVec, H u u = 1 → H v v = 1 → eta u v ≤ 1 := by
    intro u v hu hv
    rw [eta_eq_H_J]
    have hcs := H_cauchy_schwarz_sq u (J v)
    rw [hu, H_J_invariant, hv, one_mul] at hcs
    nlinarith
  have e1 := hle1 u0 v0 hu0 hv0
  have e2 := hle1 u0 v1 hu0 hv1
  have e3 := hle1 u1 v0 hu1 hv0
  have e4 := hle1 u1 v1 hu1 hv1
  simp only [bornPhi, hrot0, ← eta_eq_H_J]
  nlinarith
/-- Témoin négatif N2 : en `Φ = π`, `bornPhi` coïncide identiquement avec `BornCHSH.bornWeighted`
    (à permutation des poids `(w3, w1, w2, w4)` près selon la convention de `BornCHSH.bornWeighted`). -/
theorem born_phi_pi_eq_bornWeighted (w1 w2 w3 w4 : ℝ) (u0 u1 v0 v1 : BornVec) :
    bornPhi w1 w2 w3 w4 Real.pi u0 u1 v0 v1 = bornWeighted w3 w1 w2 w4 u0 u1 v0 v1 := by
  have hrot : H u1 (rotPhi Real.pi (J v1)) = - eta u1 v1 := by
    rw [H_rotPhi_eq, Real.cos_pi, Real.sin_pi, ← eta_eq_H_J]; ring
  simp only [bornPhi, bornWeighted, hrot]
  ring
/-- Témoin négatif N3 : sur l'arbre ouvert (`w4 = 0`), `bornPhi ≤ w1 + w2 + w3` pour tout `Φ`. -/
theorem born_phi_tree_w4_zero (w1 w2 w3 Φ : ℝ)
    (hw1 : 0 ≤ w1) (hw2 : 0 ≤ w2) (hw3 : 0 ≤ w3)
    (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    bornPhi w1 w2 w3 0 Φ u0 u1 v0 v1 ≤ w1 + w2 + w3 := by
  have hle1 : ∀ u v : BornVec, H u u = 1 → H v v = 1 → eta u v ≤ 1 := by
    intro u v hu hv
    rw [eta_eq_H_J]
    have hcs := H_cauchy_schwarz_sq u (J v)
    rw [hu, H_J_invariant, hv, one_mul] at hcs
    nlinarith
  have e1 := hle1 u0 v0 hu0 hv0
  have e2 := hle1 u0 v1 hu0 hv1
  have e3 := hle1 u1 v0 hu1 hv0
  simp only [bornPhi, zero_mul, add_zero]
  nlinarith
end BornCHSHPhi
#print axioms BornCHSHPhi.H_rotPhi_eq
#print axioms BornCHSHPhi.rotPhi_isometry
#print axioms BornCHSHPhi.born_phi_beats_given_sign
#print axioms BornCHSHPhi.born_phi_strict_advantage_open_interval
#print axioms BornCHSHPhi.born_phi_dimensional_collapse
#print axioms BornCHSHPhi.born_phi_zero_le_sum
#print axioms BornCHSHPhi.born_phi_pi_eq_bornWeighted
#print axioms BornCHSHPhi.born_phi_tree_w4_zero
