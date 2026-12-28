import BornCHSH
import BornCHSH_Series

namespace BornCyclesP4
open BornCHSH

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
#print axioms BornCyclesP4.born_general_cycle_series_resistance_necessary
#print axioms BornCyclesP4.born_general_cycle_series_resistance_iff
