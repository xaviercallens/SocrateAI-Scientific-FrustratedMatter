import BornCHSH

namespace BornCHSH

/-!
# Partie 7 : Caractérisation exacte (nécessité et suffisance) du critère des résistances en série en Φ = π
On prouve que pour tous poids positifs (u, v, t, w) > 0, il existe des vecteurs H-unitaires
dans l'espace de Born battant strictement la borne des signes (u + v + t − w) SI ET SEULEMENT SI
u·v·t < w·(v·t + u·t + u·v) (soit 1/w < 1/u + 1/v + 1/t).
La nécessité utilise la projection stéréographique rationnelle (sans trigonométrie ni √).
-/

/-- Fonctionnelle du 4-cycle pondéré général (u, v, t, w) évaluée via la métrique de Born η -/
def bornWeighted (u v t w : ℝ) (u0 u1 v0 v1 : BornVec) : ℝ :=
  u * eta u1 v0 + v * eta u0 v0 + t * eta u0 v1 - w * eta u1 v1

/-- Identité algébrique générale des trois pas pondérés sur BornVec -/
theorem born_weighted_three_step_identity (u v t w : ℝ) (a b c d : BornVec) :
    u * v * t * (u * H (sub a b) (sub a b) + v * H (sub b c) (sub b c)
      + t * H (sub c d) (sub c d) - w * H (sub a d) (sub a d)) =
    (u * v * t - w * (v * t + u * t + u * v)) *
      (u * H (sub a b) (sub a b) + v * H (sub b c) (sub b c) + t * H (sub c d) (sub c d)) +
    w * (t * H (sub (⟨(u * (a.x.1 - b.x.1), u * (a.x.2 - b.x.2)), (u * (a.xt.1 - b.xt.1), u * (a.xt.2 - b.xt.2))⟩)
                    (⟨(v * (b.x.1 - c.x.1), v * (b.x.2 - c.x.2)), (v * (b.xt.1 - c.xt.1), v * (b.xt.2 - c.xt.2))⟩))
               (sub (⟨(u * (a.x.1 - b.x.1), u * (a.x.2 - b.x.2)), (u * (a.xt.1 - b.xt.1), u * (a.xt.2 - b.xt.2))⟩)
                    (⟨(v * (b.x.1 - c.x.1), v * (b.x.2 - c.x.2)), (v * (b.xt.1 - c.xt.1), v * (b.xt.2 - c.xt.2))⟩)) +
         v * H (sub (⟨(u * (a.x.1 - b.x.1), u * (a.x.2 - b.x.2)), (u * (a.xt.1 - b.xt.1), u * (a.xt.2 - b.xt.2))⟩)
                    (⟨(t * (c.x.1 - d.x.1), t * (c.x.2 - d.x.2)), (t * (c.xt.1 - d.xt.1), t * (c.xt.2 - d.xt.2))⟩))
               (sub (⟨(u * (a.x.1 - b.x.1), u * (a.x.2 - b.x.2)), (u * (a.xt.1 - b.xt.1), u * (a.xt.2 - b.xt.2))⟩)
                    (⟨(t * (c.x.1 - d.x.1), t * (c.x.2 - d.x.2)), (t * (c.xt.1 - d.xt.1), t * (c.xt.2 - d.xt.2))⟩)) +
         u * H (sub (⟨(v * (b.x.1 - c.x.1), v * (b.x.2 - c.x.2)), (v * (b.xt.1 - c.xt.1), v * (b.xt.2 - c.xt.2))⟩)
                    (⟨(t * (c.x.1 - d.x.1), t * (c.x.2 - d.x.2)), (t * (c.xt.1 - d.xt.1), t * (c.xt.2 - d.xt.2))⟩))
               (sub (⟨(v * (b.x.1 - c.x.1), v * (b.x.2 - c.x.2)), (v * (b.xt.1 - c.xt.1), v * (b.xt.2 - c.xt.2))⟩)
                    (⟨(t * (c.x.1 - d.x.1), t * (c.x.2 - d.x.2)), (t * (c.xt.1 - d.xt.1), t * (c.xt.2 - d.xt.2))⟩))) := by
  simp only [H, sub, dot2]; ring

/-- Positivité de H(x, x) pour tout vecteur de Born -/
theorem H_self_nonneg (x : BornVec) : 0 ≤ H x x := by
  simp only [H, dot2]
  nlinarith [mul_self_nonneg x.x.1, mul_self_nonneg x.x.2,
             mul_self_nonneg x.xt.1, mul_self_nonneg x.xt.2]

/-- Suffisance du critère des résistances en série sur BornVec :
    si w·(vt + ut + uv) ≤ uvt, alors bornWeighted u v t w ≤ u + v + t − w -/
theorem born_weighted_le_signs (u v t w : ℝ) (hu : 0 < u) (hv : 0 < v) (ht : 0 < t) (hw : 0 ≤ w)
    (hres : w * (v * t + u * t + u * v) ≤ u * v * t)
    (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    bornWeighted u v t w u0 u1 v0 v1 ≤ u + v + t - w := by
  set a := u1
  set b := J v0
  set c := u0
  set d := J v1
  have hb : H b b = 1 := by rw [H_J_invariant]; exact hv0
  have hd : H d d = 1 := by rw [H_J_invariant]; exact hv1
  have hnorm : ∀ x y : BornVec, H (sub x y) (sub x y) = H x x - 2 * H x y + H y y := by
    intro x y; simp only [H, sub, dot2]; ring
  have hsym : ∀ x y : BornVec, H x y = H y x := by
    intro x y; simp only [H, dot2]; ring
  have hgap :
      2 * ((u + v + t - w) - bornWeighted u v t w u0 u1 v0 v1) =
        u * H (sub a b) (sub a b) + v * H (sub b c) (sub b c) +
        t * H (sub c d) (sub c d) - w * H (sub a d) (sub a d) := by
    rw [hnorm a b, hnorm b c, hnorm c d, hnorm a d, hu1, hb, hu0, hd]
    simp only [bornWeighted, eta_eq_H_J, a, b, c, d]
    rw [hsym (J v0) u0]
    ring
  have hid := born_weighted_three_step_identity u v t w a b c d
  have h0 : 0 ≤ u * v * t - w * (v * t + u * t + u * v) := sub_nonneg.mpr hres
  have h1 : 0 ≤ H (sub a b) (sub a b) := H_self_nonneg _
  have h2 : 0 ≤ H (sub b c) (sub b c) := H_self_nonneg _
  have h3 : 0 ≤ H (sub c d) (sub c d) := H_self_nonneg _
  have hs1 : 0 ≤ H (sub (⟨(u * (a.x.1 - b.x.1), u * (a.x.2 - b.x.2)), (u * (a.xt.1 - b.xt.1), u * (a.xt.2 - b.xt.2))⟩)
                        (⟨(v * (b.x.1 - c.x.1), v * (b.x.2 - c.x.2)), (v * (b.xt.1 - c.xt.1), v * (b.xt.2 - c.xt.2))⟩))
                   (sub (⟨(u * (a.x.1 - b.x.1), u * (a.x.2 - b.x.2)), (u * (a.xt.1 - b.xt.1), u * (a.xt.2 - b.xt.2))⟩)
                        (⟨(v * (b.x.1 - c.x.1), v * (b.x.2 - c.x.2)), (v * (b.xt.1 - c.xt.1), v * (b.xt.2 - c.xt.2))⟩)) :=
    H_self_nonneg _
  have hs2 : 0 ≤ H (sub (⟨(u * (a.x.1 - b.x.1), u * (a.x.2 - b.x.2)), (u * (a.xt.1 - b.xt.1), u * (a.xt.2 - b.xt.2))⟩)
                        (⟨(t * (c.x.1 - d.x.1), t * (c.x.2 - d.x.2)), (t * (c.xt.1 - d.xt.1), t * (c.xt.2 - d.xt.2))⟩))
                   (sub (⟨(u * (a.x.1 - b.x.1), u * (a.x.2 - b.x.2)), (u * (a.xt.1 - b.xt.1), u * (a.xt.2 - b.xt.2))⟩)
                        (⟨(t * (c.x.1 - d.x.1), t * (c.x.2 - d.x.2)), (t * (c.xt.1 - d.xt.1), t * (c.xt.2 - d.xt.2))⟩)) :=
    H_self_nonneg _
  have hs3 : 0 ≤ H (sub (⟨(v * (b.x.1 - c.x.1), v * (b.x.2 - c.x.2)), (v * (b.xt.1 - c.xt.1), v * (b.xt.2 - c.xt.2))⟩)
                        (⟨(t * (c.x.1 - d.x.1), t * (c.x.2 - d.x.2)), (t * (c.xt.1 - d.xt.1), t * (c.xt.2 - d.xt.2))⟩))
                   (sub (⟨(v * (b.x.1 - c.x.1), v * (b.x.2 - c.x.2)), (v * (b.xt.1 - c.xt.1), v * (b.xt.2 - c.xt.2))⟩)
                        (⟨(t * (c.x.1 - d.x.1), t * (c.x.2 - d.x.2)), (t * (c.xt.1 - d.xt.1), t * (c.xt.2 - d.xt.2))⟩)) :=
    H_self_nonneg _
  have hge : 0 ≤ u * v * t * (u * H (sub a b) (sub a b) + v * H (sub b c) (sub b c)
      + t * H (sub c d) (sub c d) - w * H (sub a d) (sub a d)) := by
    rw [hid]; positivity
  have huvt : 0 < u * v * t := by positivity
  have hnonneg : 0 ≤ u * H (sub a b) (sub a b) + v * H (sub b c) (sub b c)
      + t * H (sub c d) (sub c d) - w * H (sub a d) (sub a d) :=
    nonneg_of_mul_nonneg_right hge huvt
  linarith

/-- Paramétrisation stéréographique rationnelle du cercle unité dans le secteur primal -/
noncomputable def stereoP (s : ℝ) : BornVec :=
  ⟨((1 - s ^ 2) / (1 + s ^ 2), (2 * s) / (1 + s ^ 2)), (0, 0)⟩

/-- Paramétrisation stéréographique rationnelle du cercle unité dans le secteur dual -/
noncomputable def stereoD (s : ℝ) : BornVec := J (stereoP s)

theorem stereoP_unit (s : ℝ) : H (stereoP s) (stereoP s) = 1 := by
  simp only [H, stereoP, dot2]
  have hpos : (1 : ℝ) + s ^ 2 ≠ 0 := by positivity
  field_simp
  ring

theorem stereoD_unit (s : ℝ) : H (stereoD s) (stereoD s) = 1 := by
  rw [stereoD, H_J_invariant]
  exact stereoP_unit s

theorem eta_stereoP_stereoD (s1 s2 : ℝ) :
    eta (stereoP s1) (stereoD s2) =
      1 - 2 * (s1 - s2) ^ 2 / ((1 + s1 ^ 2) * (1 + s2 ^ 2)) := by
  simp only [eta, stereoD, stereoP, J, dot2]
  have h1 : (1 : ℝ) + s1 ^ 2 ≠ 0 := by positivity
  have h2 : (1 : ℝ) + s2 ^ 2 ≠ 0 := by positivity
  field_simp
  ring

/-- Nécessité du critère des résistances en série :
    dès que u·v·t < w·(v·t + u·t + u·v) (soit 1/w < 1/u + 1/v + 1/t),
    il existe des vecteurs H-unitaires battant strictement la borne classique u + v + t − w. -/
theorem born_series_resistance_necessary (u v t w : ℝ)
    (hu : 0 < u) (hv : 0 < v) (ht : 0 < t) (_hw : 0 < w)
    (h : u * v * t < w * (v * t + u * t + u * v)) :
    ∃ u0 u1 v0 v1 : BornVec,
      H u0 u0 = 1 ∧ H u1 u1 = 1 ∧ H v0 v0 = 1 ∧ H v1 v1 = 1 ∧
      u + v + t - w < bornWeighted u v t w u0 u1 v0 v1 := by
  set R : ℝ := 1 / u + 1 / v + 1 / t
  have hR_pos : 0 < R := by positivity
  have hwR_gt : 1 < w * R := by
    have hR_eq : R = (v * t + u * t + u * v) / (u * v * t) := by
      simp only [R]; field_simp
    rw [hR_eq, mul_div_assoc']
    have huvt : 0 < u * v * t := by positivity
    rw [lt_div_iff₀ huvt]
    linarith
  set ε : ℝ := min 1 ((w * R - 1) / (2 * R ^ 2))
  have hε_pos : 0 < ε := by
    apply lt_min
    · norm_num
    · have : 0 < w * R - 1 := by linarith
      positivity
  have hε_le1 : ε ≤ 1 := min_le_left _ _
  have hε_le2 : ε ≤ (w * R - 1) / (2 * R ^ 2) := min_le_right _ _
  have hε_sq_le : ε ^ 2 ≤ ε := by nlinarith
  have hR2ε2 : R ^ 2 * ε ^ 2 < w * R - 1 := by
    have h1 : 2 * R ^ 2 * ε ≤ w * R - 1 := by
      have hpos : 0 < 2 * R ^ 2 := by positivity
      exact (le_div_iff₀' hpos).mp hε_le2
    have h2 : R ^ 2 * ε ^ 2 ≤ R ^ 2 * ε := by nlinarith [sq_nonneg R]
    have h3 : 0 < R ^ 2 * ε := by positivity
    linarith
  set s0 : ℝ := 0
  set s1 : ℝ := ε / u
  set s2 : ℝ := ε / u + ε / v
  set s3 : ℝ := ε * R
  refine ⟨stereoP s2, stereoP s0, stereoD s1, stereoD s3,
    stereoP_unit s2, stereoP_unit s0, stereoD_unit s1, stereoD_unit s3, ?_⟩
  simp only [bornWeighted]
  rw [eta_stereoP_stereoD s0 s1, eta_stereoP_stereoD s2 s1,
      eta_stereoP_stereoD s2 s3, eta_stereoP_stereoD s0 s3]
  have hd_ge1 : ∀ a b : ℝ, (1 : ℝ) ≤ (1 + a ^ 2) * (1 + b ^ 2) := by
    intro a b; nlinarith [sq_nonneg a, sq_nonneg b]
  have hdiv_le : ∀ (c a b : ℝ), 0 ≤ c → c / ((1 + a ^ 2) * (1 + b ^ 2)) ≤ c := by
    intro c a b hc
    exact div_le_self hc (hd_ge1 a b)
  have he1 : 2 * (s0 - s1) ^ 2 / ((1 + s0 ^ 2) * (1 + s1 ^ 2)) ≤ 2 * (ε / u) ^ 2 := by
    have heq : (s0 - s1) ^ 2 = (ε / u) ^ 2 := by simp only [s0, s1]; ring
    rw [heq]; exact hdiv_le _ _ _ (by positivity)
  have he2 : 2 * (s2 - s1) ^ 2 / ((1 + s2 ^ 2) * (1 + s1 ^ 2)) ≤ 2 * (ε / v) ^ 2 := by
    have heq : (s2 - s1) ^ 2 = (ε / v) ^ 2 := by simp only [s1, s2]; ring
    rw [heq]; exact hdiv_le _ _ _ (by positivity)
  have he3 : 2 * (s2 - s3) ^ 2 / ((1 + s2 ^ 2) * (1 + s3 ^ 2)) ≤ 2 * (ε / t) ^ 2 := by
    have heq : (s2 - s3) ^ 2 = (ε / t) ^ 2 := by simp only [s2, s3, R]; ring
    rw [heq]; exact hdiv_le _ _ _ (by positivity)
  have hstrong :
      u * (2 * (s0 - s1) ^ 2 / ((1 + s0 ^ 2) * (1 + s1 ^ 2))) +
      v * (2 * (s2 - s1) ^ 2 / ((1 + s2 ^ 2) * (1 + s1 ^ 2))) +
      t * (2 * (s2 - s3) ^ 2 / ((1 + s2 ^ 2) * (1 + s3 ^ 2))) ≤ 2 * ε ^ 2 * R := by
    have hsum : u * (2 * (ε / u) ^ 2) + v * (2 * (ε / v) ^ 2) + t * (2 * (ε / t) ^ 2) =
        2 * ε ^ 2 * R := by
      simp only [R]; field_simp
    nlinarith
  have hweak :
      2 * ε ^ 2 * R < w * (2 * (s0 - s3) ^ 2 / ((1 + s0 ^ 2) * (1 + s3 ^ 2))) := by
    have hden_pos : 0 < (1 + s0 ^ 2) * (1 + s3 ^ 2) := by positivity
    have hden_eq : (1 + s0 ^ 2) * (1 + s3 ^ 2) = 1 + R ^ 2 * ε ^ 2 := by
      simp only [s0, s3]; ring
    have hnum_eq : w * (2 * (s0 - s3) ^ 2) = 2 * ε ^ 2 * R * (w * R) := by
      simp only [s0, s3]; ring
    rw [mul_div_assoc', hnum_eq, hden_eq, lt_div_iff₀ (by positivity)]
    have h2 : 0 < 2 * ε ^ 2 * R := by positivity
    nlinarith
  linarith

/-- Théorème d'équivalence exacte (critère des résistances en série en Φ = π) :
    il existe un avantage vectoriel dans l'espace de Born ssi 1/w < 1/u + 1/v + 1/t. -/
theorem born_series_resistance_iff (u v t w : ℝ)
    (hu : 0 < u) (hv : 0 < v) (ht : 0 < t) (hw : 0 < w) :
    (∃ u0 u1 v0 v1 : BornVec,
      H u0 u0 = 1 ∧ H u1 u1 = 1 ∧ H v0 v0 = 1 ∧ H v1 v1 = 1 ∧
      u + v + t - w < bornWeighted u v t w u0 u1 v0 v1) ↔
    u * v * t < w * (v * t + u * t + u * v) := by
  constructor
  · rintro ⟨u0, u1, v0, v1, hu0, hu1, hv0, hv1, hgt⟩
    by_contra hle
    push_neg at hle
    have hbd := born_weighted_le_signs u v t w hu hv ht (le_of_lt hw) hle u0 u1 v0 v1 hu0 hu1 hv0 hv1
    linarith
  · exact born_series_resistance_necessary u v t w hu hv ht hw

end BornCHSH

#print axioms BornCHSH.born_weighted_le_signs
#print axioms BornCHSH.born_series_resistance_necessary
#print axioms BornCHSH.born_series_resistance_iff
