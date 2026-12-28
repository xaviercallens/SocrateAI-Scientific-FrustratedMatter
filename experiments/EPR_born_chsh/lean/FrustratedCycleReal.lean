/-
  Cycle frustré à quatre liens : vecteurs unité réels (CHSH pondéré, côté « vecteurs »).

  ⚠ NON COMPILÉ. Écrit le 27 déc. 2026 sans Mathlib sous la main. Un fichier Lean jamais compilé
  n'est pas une preuve : les ÉNONCÉS sont ce qu'on propose, les preuves sont des tentatives à
  réparer sur une machine qui a Mathlib. La partie compilée est `FrustratedCycle.lean`.

  Idée de preuve (papier, complète) :
    pour des vecteurs unité, ⟪a, b⟫ = 1 − ½‖a − b‖² ;
    a₁ − b₁ = (a₁ − b₀) + (b₀ − a₀) + (a₀ − b₁) : trois pas ;
    u·v·t·(u‖x‖² + v‖y‖² + t‖z‖² − w‖x+y+z‖²)
      = (uvt − w(vt+ut+uv))·(u‖x‖² + v‖y‖² + t‖z‖²)
        + w·( t‖ux − vy‖² + v‖ux − tz‖² + u‖vy − tz‖² )   (identité vérifiée sur ℤ par le noyau).
-/
import Mathlib

open scoped InnerProductSpace

namespace FrustratedCycle

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Trois pas pondérés, espace préhilbertien réel. -/
theorem three_step_real (x y z : E) {u v t w : ℝ} (hu : 0 < u) (hv : 0 < v) (ht : 0 < t)
    (hw : 0 ≤ w) (h : w * (v * t + u * t + u * v) ≤ u * v * t) :
    w * ‖x + y + z‖ ^ 2 ≤ u * ‖x‖ ^ 2 + v * ‖y‖ ^ 2 + t * ‖z‖ ^ 2 := by
  -- développements en produits scalaires
  have exy : ‖u • x - v • y‖ ^ 2 = u ^ 2 * ‖x‖ ^ 2 - 2 * u * v * ⟪x, y⟫_ℝ + v ^ 2 * ‖y‖ ^ 2 := by
    rw [norm_sub_sq_real, norm_smul, norm_smul, inner_smul_left, inner_smul_right]
    simp only [Real.norm_eq_abs, mul_pow, sq_abs, conj_trivial]
    ring
  have exz : ‖u • x - t • z‖ ^ 2 = u ^ 2 * ‖x‖ ^ 2 - 2 * u * t * ⟪x, z⟫_ℝ + t ^ 2 * ‖z‖ ^ 2 := by
    rw [norm_sub_sq_real, norm_smul, norm_smul, inner_smul_left, inner_smul_right]
    simp only [Real.norm_eq_abs, mul_pow, sq_abs, conj_trivial]
    ring
  have eyz : ‖v • y - t • z‖ ^ 2 = v ^ 2 * ‖y‖ ^ 2 - 2 * v * t * ⟪y, z⟫_ℝ + t ^ 2 * ‖z‖ ^ 2 := by
    rw [norm_sub_sq_real, norm_smul, norm_smul, inner_smul_left, inner_smul_right]
    simp only [Real.norm_eq_abs, mul_pow, sq_abs, conj_trivial]
    ring
  have es : ‖x + y + z‖ ^ 2
      = ‖x‖ ^ 2 + ‖y‖ ^ 2 + ‖z‖ ^ 2 + 2 * ⟪x, y⟫_ℝ + 2 * ⟪x, z⟫_ℝ + 2 * ⟪y, z⟫_ℝ := by
    rw [norm_add_sq_real, norm_add_sq_real, inner_add_left]
    ring
  have hxy := sq_nonneg ‖u • x - v • y‖
  have hxz := sq_nonneg ‖u • x - t • z‖
  have hyz := sq_nonneg ‖v • y - t • z‖
  have hc : 0 ≤ u * v * t - w * (v * t + u * t + u * v) := sub_nonneg.mpr h
  have hn : 0 ≤ u * ‖x‖ ^ 2 + v * ‖y‖ ^ 2 + t * ‖z‖ ^ 2 := by positivity
  have hpos : 0 < u * v * t := by positivity
  -- u·v·t·(membre droit − membre gauche) = somme de termes positifs
  have key : u * v * t * (u * ‖x‖ ^ 2 + v * ‖y‖ ^ 2 + t * ‖z‖ ^ 2 - w * ‖x + y + z‖ ^ 2)
      = (u * v * t - w * (v * t + u * t + u * v)) * (u * ‖x‖ ^ 2 + v * ‖y‖ ^ 2 + t * ‖z‖ ^ 2)
        + w * (t * ‖u • x - v • y‖ ^ 2 + v * ‖u • x - t • z‖ ^ 2 + u * ‖v • y - t • z‖ ^ 2) := by
    rw [exy, exz, eyz, es]; ring
  have hge : 0 ≤ u * v * t * (u * ‖x‖ ^ 2 + v * ‖y‖ ^ 2 + t * ‖z‖ ^ 2 - w * ‖x + y + z‖ ^ 2) := by
    rw [key]; positivity
  have := nonneg_of_mul_nonneg_right hge hpos
  linarith

/-- Pour des vecteurs unité, ⟪a, b⟫ = 1 − ½‖a − b‖². -/
theorem inner_eq_one_sub_half_dist_sq {a b : E} (ha : ‖a‖ = 1) (hb : ‖b‖ = 1) :
    ⟪a, b⟫_ℝ = 1 - ‖a - b‖ ^ 2 / 2 := by
  rw [norm_sub_sq_real, ha, hb]; ring

/-- **Les vecteurs ne font pas mieux que les signes** quand la résistance du lien faible
dépasse la somme des autres : 1/w ≥ 1/u + 1/v + 1/t, écrit sans division.
(Cas du jeu : u, v, t, w sont les poids P(x,y) ; critère de Lawson, Linden et Popescu, 2010.) -/
theorem vectors_le_signs {a0 a1 b0 b1 : E} (h0 : ‖a0‖ = 1) (h1 : ‖a1‖ = 1) (k0 : ‖b0‖ = 1)
    (k1 : ‖b1‖ = 1) {u v t w : ℝ} (hu : 0 < u) (hv : 0 < v) (ht : 0 < t) (hw : 0 ≤ w)
    (h : w * (v * t + u * t + u * v) ≤ u * v * t) :
    u * ⟪a1, b0⟫_ℝ + v * ⟪a0, b0⟫_ℝ + t * ⟪a0, b1⟫_ℝ - w * ⟪a1, b1⟫_ℝ ≤ u + v + t - w := by
  have step := three_step_real (a1 - b0) (b0 - a0) (a0 - b1) hu hv ht hw h
  have tele : a1 - b0 + (b0 - a0) + (a0 - b1) = a1 - b1 := by abel
  rw [tele] at step
  rw [inner_eq_one_sub_half_dist_sq h1 k0, inner_eq_one_sub_half_dist_sq h0 k0,
    inner_eq_one_sub_half_dist_sq h0 k1, inner_eq_one_sub_half_dist_sq h1 k1]
  have : ‖b0 - a0‖ = ‖a0 - b0‖ := norm_sub_rev b0 a0
  rw [this] at step
  linarith

/-- Cas (1, 1, 1, w) : pour w ≤ 1/3, la valeur « vecteurs » ne dépasse pas 3 − w. -/
theorem one_third_real {a0 a1 b0 b1 : E} (h0 : ‖a0‖ = 1) (h1 : ‖a1‖ = 1) (k0 : ‖b0‖ = 1)
    (k1 : ‖b1‖ = 1) {w : ℝ} (hw : 0 ≤ w) (h : w ≤ 1 / 3) :
    ⟪a1, b0⟫_ℝ + ⟪a0, b0⟫_ℝ + ⟪a0, b1⟫_ℝ - w * ⟪a1, b1⟫_ℝ ≤ 3 - w := by
  have := vectors_le_signs h0 h1 k0 k1 one_pos one_pos one_pos hw (by linarith)
  linarith

end FrustratedCycle
