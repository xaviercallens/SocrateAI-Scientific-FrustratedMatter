import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic

namespace BornCHSH

/-!
# Partie 1 : Géométrie de Born discrète (Double Échelle / T-Dualité)
Espace doublé V = ℝ² × ℝ² :
- `x`  : coordonnées à l'échelle primale (IR),
- `xt` : coordonnées à l'échelle duale (UV / winding).
-/

structure BornVec where
  x  : ℝ × ℝ
  xt : ℝ × ℝ
/-- Produit scalaire euclidien standard sur ℝ² -/
def dot2 (a b : ℝ × ℝ) : ℝ := a.1 * b.1 + a.2 * b.2
/-- Addition et soustraction vectorielles sur l'espace doublé -/
def add (u v : BornVec) : BornVec :=
  ⟨(u.x.1 + v.x.1, u.x.2 + v.x.2), (u.xt.1 + v.xt.1, u.xt.2 + v.xt.2)⟩

def sub (u v : BornVec) : BornVec :=
  ⟨(u.x.1 - v.x.1, u.x.2 - v.x.2), (u.xt.1 - v.xt.1, u.xt.2 - v.xt.2)⟩
/-- Multiplication scalaire sur `BornVec` -/
def smul (r : ℝ) (u : BornVec) : BornVec :=
  ⟨(r * u.x.1, r * u.x.2), (r * u.xt.1, r * u.xt.2)⟩
/-- Involution de T-dualité J : échange l'échelle primale et l'échelle duale -/
def J (v : BornVec) : BornVec := ⟨v.xt, v.x⟩
/-- Métrique de Born η (signature neutre O(2,2)) : couple primal et dual -/
def eta (u v : BornVec) : ℝ := dot2 u.x v.xt + dot2 u.xt v.x
/-- Forme symplectique ω (structure Sp(4)) -/
def omega (u v : BornVec) : ℝ := dot2 u.x v.xt - dot2 u.xt v.x
/-- Métrique généralisée H (définie positive, régularisateur double échelle) -/
def H (u v : BornVec) : ℝ := dot2 u.x v.x + dot2 u.xt v.xt
/-- Identités fondamentales de compatibilité de Born -/
theorem J_involutive (v : BornVec) : J (J v) = v := rfl

theorem eta_eq_H_J (u v : BornVec) : eta u v = H u (J v) := rfl

theorem eta_J_invariant (u v : BornVec) : eta (J u) (J v) = eta u v := by
  simp [eta, J, dot2]; ring

theorem H_J_invariant (u v : BornVec) : H (J u) (J v) = H u v := by
  simp [H, J, dot2]; ring

theorem omega_J_anti_invariant (u v : BornVec) : omega (J u) (J v) = - omega u v := by
  simp only [omega, J, dot2]; ring

/-!
# Partie 2 : Frustration combinatoire (Graphe d'exclusivité Ci_8[1,4] et CHSH)
Dans le cadre CSW (Cabello-Severini-Winter), le scénario CHSH est encodé par
le graphe circulant Ci_8[1,4]. La frustration se traduit par α(Ci_8[1,4]) ≤ 3.
-/
/-- Adjacence du graphe d'exclusivité CHSH Ci_8[1,4] -/
def chshAdj (i j : Fin 8) : Bool :=
  let d := (i.val + 8 - j.val) % 8
  d == 1 || d == 4 || d == 7
/-- Appartenance d'un sommet `i` à un sous-ensemble encodé sur 8 bits (`m : Fin 256`) -/
def inSet (m : Fin 256) (i : Fin 8) : Bool :=
  (m.val >>> i.val) % 2 == 1
/-- Un sous-ensemble est indépendant s'il ne contient aucune paire exclusive -/
def isIndependent (m : Fin 256) : Bool :=
  (List.finRange 8).all fun i =>
    (List.finRange 8).all fun j =>
      !(inSet m i && inSet m j && chshAdj i j)
/-- Cardinalité du sous-ensemble -/
def setCard (m : Fin 256) : Nat :=
  (List.finRange 8).countP (inSet m)
/-- Théorème de frustration combinatoire : α(Ci_8[1,4]) ≤ 3 -/
theorem chsh_graph_frustration :
    ∀ m : Fin 256, isIndependent m = true → setCard m ≤ 3 := by
  intro m hm
  have hcheck : ∀ q : Fin 16, ∀ r : Fin 16,
      isIndependent ⟨16 * q.val + r.val, by omega⟩ = true →
      setCard ⟨16 * q.val + r.val, by omega⟩ ≤ 3 := by
    decide
  have hqr : m = ⟨16 * (m.val / 16) + m.val % 16, by omega⟩ := by
    apply Fin.ext
    dsimp
    omega
  rw [hqr] at hm ⊢
  exact hcheck ⟨m.val / 16, by omega⟩ ⟨m.val % 16, by omega⟩ hm
/-- Valeur d'une observable classique locale ∈ {-1, +1} -/
def spin (b : Bool) : ℤ := if b then 1 else -1
/-- Fonctionnelle CHSH classique -/
def chshClassical (a0 a1 b0 b1 : Bool) : ℤ :=
  spin a0 * spin b0 + spin a0 * spin b1 + spin a1 * spin b0 - spin a1 * spin b1
/-- Borne de Bell-CHSH classique : |S| ≤ 2 pour toute variable cachée locale -/
theorem chsh_classical_bound (a0 a1 b0 b1 : Bool) :
    -2 ≤ chshClassical a0 a1 b0 b1 ∧ chshClassical a0 a1 b0 b1 ≤ 2 := by
  cases a0 <;> cases a1 <;> cases b0 <;> cases b1 <;> decide

/-!
# Partie 3 : Violation de CHSH par le couplage T-dual de Born
Alice mesure dans le secteur primal (x, 0), Bob dans le secteur dual (0, xt).
-/
/-- Fonctionnelle CHSH générale évaluée via la métrique de Born η -/
def bornCHSHOf (u0 u1 v0 v1 : BornVec) : ℝ :=
  eta u0 v0 + eta u0 v1 + eta u1 v0 - eta u1 v1

noncomputable def u0 : BornVec := ⟨(1, 0), (0, 0)⟩
noncomputable def u1 : BornVec := ⟨(0, 1), (0, 0)⟩
noncomputable def v0 : BornVec := ⟨(0, 0), (1 / Real.sqrt 2, 1 / Real.sqrt 2)⟩
noncomputable def v1 : BornVec := ⟨(0, 0), (1 / Real.sqrt 2, -1 / Real.sqrt 2)⟩

theorem u0_unit : H u0 u0 = 1 := by simp [H, u0, dot2]
theorem u1_unit : H u1 u1 = 1 := by simp [H, u1, dot2]

theorem v0_unit : H v0 v0 = 1 := by
  simp [H, v0, dot2]
  have hne : Real.sqrt 2 ≠ 0 := by positivity
  field_simp
  rw [Real.sq_sqrt (by norm_num)]
  ring

theorem v1_unit : H v1 v1 = 1 := by
  simp [H, v1, dot2]
  have hne : Real.sqrt 2 ≠ 0 := by positivity
  field_simp
  rw [Real.sq_sqrt (by norm_num)]
  ring
/-- Valeur exacte : le couplage Born atteint la borne de Tsirelson 2√2 -/
theorem bornCHSH_eq_tsirelson : bornCHSHOf u0 u1 v0 v1 = 2 * Real.sqrt 2 := by
  simp [bornCHSHOf, eta, u0, u1, v0, v1, dot2]
  have hne : Real.sqrt 2 ≠ 0 := by positivity
  field_simp
  rw [Real.sq_sqrt (by norm_num)]
  ring
/-- Violation certifiée de la borne classique de Bell-CHSH -/
theorem born_violates_bell : bornCHSHOf u0 u1 v0 v1 > 2 := by
  rw [bornCHSH_eq_tsirelson]
  have h1 : (1 : ℝ) < Real.sqrt 2 := by
    rw [Real.lt_sqrt (by norm_num)]
    norm_num
  linarith

/-!
# Partie 4 : Borne supérieure de Tsirelson depuis la géométrie de Born
On prouve que pour TOUS vecteurs H-unitaires (u0, u1, v0, v1),
|bornCHSHOf u0 u1 v0 v1| ≤ 2√2, via η(u,v) = H(u, Jv), Cauchy-Schwarz
et la loi du parallélogramme pour H.
-/
/-- Inégalité de Cauchy-Schwarz pour la métrique généralisée H (via identité de Lagrange 4D) -/
theorem H_cauchy_schwarz_sq (u v : BornVec) : (H u v) ^ 2 ≤ H u u * H v v := by
  have hlagrange :
      H u u * H v v - (H u v) ^ 2 =
        (u.x.1 * v.x.2 - u.x.2 * v.x.1) ^ 2 +
        (u.x.1 * v.xt.1 - u.xt.1 * v.x.1) ^ 2 +
        (u.x.1 * v.xt.2 - u.xt.2 * v.x.1) ^ 2 +
        (u.x.2 * v.xt.1 - u.xt.1 * v.x.2) ^ 2 +
        (u.x.2 * v.xt.2 - u.xt.2 * v.x.2) ^ 2 +
        (u.xt.1 * v.xt.2 - u.xt.2 * v.xt.1) ^ 2 := by
    simp [H, dot2]; ring
  nlinarith [sq_nonneg (u.x.1 * v.x.2 - u.x.2 * v.x.1),
             sq_nonneg (u.x.1 * v.xt.1 - u.xt.1 * v.x.1),
             sq_nonneg (u.x.1 * v.xt.2 - u.xt.2 * v.x.1),
             sq_nonneg (u.x.2 * v.xt.1 - u.xt.1 * v.x.2),
             sq_nonneg (u.x.2 * v.xt.2 - u.xt.2 * v.x.2),
             sq_nonneg (u.xt.1 * v.xt.2 - u.xt.2 * v.xt.1)]
/-- Loi du parallélogramme pour la métrique généralisée H -/
theorem H_parallelogram (a b : BornVec) :
    H (add a b) (add a b) + H (sub a b) (sub a b) = 2 * H a a + 2 * H b b := by
  simp [H, add, sub, dot2]; ring
/-- Factorisation bilinéaire de la fonctionnelle CHSH via η(u,v) = H(u, Jv) -/
theorem bornCHSHOf_eq_H_split (u0 u1 v0 v1 : BornVec) :
    bornCHSHOf u0 u1 v0 v1 =
      H u0 (add (J v0) (J v1)) + H u1 (sub (J v0) (J v1)) := by
  simp [bornCHSHOf, eta, H, J, add, sub, dot2]; ring
/-- Borne quadratique de Tsirelson : S² ≤ 8 pour tous vecteurs H-unitaires -/
theorem born_tsirelson_sq_bound (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    (bornCHSHOf u0 u1 v0 v1) ^ 2 ≤ 8 := by
  set wp := add (J v0) (J v1)
  set wm := sub (J v0) (J v1)
  have hsplit : bornCHSHOf u0 u1 v0 v1 = H u0 wp + H u1 wm :=
    bornCHSHOf_eq_H_split u0 u1 v0 v1
  have hcs0 : (H u0 wp) ^ 2 ≤ H wp wp := by
    have h := H_cauchy_schwarz_sq u0 wp
    rw [hu0, one_mul] at h
    exact h
  have hcs1 : (H u1 wm) ^ 2 ≤ H wm wm := by
    have h := H_cauchy_schwarz_sq u1 wm
    rw [hu1, one_mul] at h
    exact h
  have hpara : H wp wp + H wm wm = 4 := by
    have hp := H_parallelogram (J v0) (J v1)
    rw [H_J_invariant, H_J_invariant, hv0, hv1] at hp
    linarith
  have ham : (H u0 wp + H u1 wm) ^ 2 ≤ 2 * ((H u0 wp) ^ 2 + (H u1 wm) ^ 2) := by
    nlinarith [sq_nonneg (H u0 wp - H u1 wm)]
  rw [hsplit]
  linarith
/-- Théorème principal : Borne de Tsirelson exacte |S| ≤ 2√2 dans la géométrie de Born -/
theorem born_tsirelson_bound (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    -(2 * Real.sqrt 2) ≤ bornCHSHOf u0 u1 v0 v1 ∧
    bornCHSHOf u0 u1 v0 v1 ≤ 2 * Real.sqrt 2 := by
  have hsq8 : (bornCHSHOf u0 u1 v0 v1) ^ 2 ≤ 8 :=
    born_tsirelson_sq_bound u0 u1 v0 v1 hu0 hu1 hv0 hv1
  have htsir : (2 * Real.sqrt 2) ^ 2 = 8 := by
    ring_nf
    rw [Real.sq_sqrt (by norm_num)]
    norm_num
  have hpos : 0 ≤ 2 * Real.sqrt 2 := by positivity
  constructor
  · by_contra hlt
    push_neg at hlt
    nlinarith
  · by_contra hgt
    push_neg at hgt
    nlinarith

/-!
# Partie 5 : Extension Symplectique (Borne hermitienne et relèvement du seuil P3)
-/
/-- Inégalité de Cauchy-Schwarz hermitienne sur V = ℝ² × ℝ² ≅ ℂ² :
    H(u, w)² + ω(u, w)² ≤ H(u, u) · H(w, w) (identité de Lagrange complexe) -/
theorem H_omega_cauchy_schwarz_sq (u w : BornVec) :
    (H u w) ^ 2 + (omega u w) ^ 2 ≤ H u u * H w w := by
  set R := (u.x.1 * w.x.2 - u.xt.1 * w.xt.2) - (u.x.2 * w.x.1 - u.xt.2 * w.xt.1)
  set M := (u.x.1 * w.xt.2 + u.xt.1 * w.x.2) - (u.x.2 * w.xt.1 + u.xt.2 * w.x.1)
  have hlag : H u u * H w w - ((H u w) ^ 2 + (omega u w) ^ 2) = R ^ 2 + M ^ 2 := by
    simp only [R, M, H, omega, dot2]; ring
  nlinarith [sq_nonneg R, sq_nonneg M]
/-- Borne couplée de Born : η(u, v)² + ω(u, Jv)² ≤ H(u, u) · H(v, v) -/
theorem eta_omega_bound (u v : BornVec) :
    (eta u v) ^ 2 + (omega u (J v)) ^ 2 ≤ H u u * H v v := by
  have h := H_omega_cauchy_schwarz_sq u (J v)
  rw [← eta_eq_H_J, H_J_invariant] at h
  exact h
/-- Contraction d'une arête sous plancher symplectique |ω(u, Jv)| ≥ δ :
    η(u, v) ≤ 1 − δ²/2 (sans racine carrée) -/
theorem eta_le_one_sub_half_delta_sq (u v : BornVec) (δ : ℝ)
    (hu : H u u = 1) (hv : H v v = 1)
    (hδ_le : δ ^ 2 ≤ 1) (hfloor : δ ^ 2 ≤ (omega u (J v)) ^ 2) :
    eta u v ≤ 1 - δ ^ 2 / 2 := by
  have hb := eta_omega_bound u v
  rw [hu, hv, one_mul] at hb
  have hsq : (eta u v) ^ 2 ≤ (1 - δ ^ 2 / 2) ^ 2 := by
    nlinarith [sq_nonneg (δ ^ 2)]
  have hpos : 0 ≤ 1 - δ ^ 2 / 2 := by linarith
  nlinarith
/-- Fonctionnelle du 4-cycle pondéré (1, 1, 1, 1/3) évaluée via η -/
noncomputable def bornWeightedOneThird (u0 u1 v0 v1 : BornVec) : ℝ :=
  eta u0 v0 + eta u0 v1 + eta u1 v0 - (1 / 3 : ℝ) * eta u1 v1
/-- Identité algébrique des trois pas sur BornVec -/
theorem born_three_step_identity (a b c d : BornVec) :
    3 * (H (sub a b) (sub a b) + H (sub b c) (sub b c) + H (sub c d) (sub c d))
      - H (sub a d) (sub a d) =
    H (sub (sub a b) (sub b c)) (sub (sub a b) (sub b c)) +
    H (sub (sub b c) (sub c d)) (sub (sub b c) (sub c d)) +
    H (sub (sub a b) (sub c d)) (sub (sub a b) (sub c d)) := by
  simp [H, sub, dot2]; ring
/-- Écart exact sous la borne 8/3 contrôlé par la courbure géométrique (2 − η(u0,v0) − η(u0,v1))² -/
theorem born_weighted_one_third_gap (u0 u1 v0 v1 : BornVec)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1) :
    (2 - eta u0 v1 - eta u0 v0) ^ 2 ≤
      6 * ((8 / 3 : ℝ) - bornWeightedOneThird u0 u1 v0 v1) := by
  set a := J v1
  set b := u0
  set c := J v0
  set d := u1
  have ha : H a a = 1 := by rw [H_J_invariant]; exact hv1
  have hc : H c c = 1 := by rw [H_J_invariant]; exact hv0
  have hgap :
      6 * ((8 / 3 : ℝ) - bornWeightedOneThird u0 u1 v0 v1) =
        3 * (H (sub a b) (sub a b) + H (sub b c) (sub b c) + H (sub c d) (sub c d))
          - H (sub a d) (sub a d) := by
    have hnorm : ∀ x y : BornVec, H (sub x y) (sub x y) = H x x - 2 * H x y + H y y := by
      intro x y; simp [H, sub, dot2]; ring
    have hsym : ∀ x y : BornVec, H x y = H y x := by
      intro x y; simp [H, dot2]; ring
    rw [hnorm a b, hnorm b c, hnorm c d, hnorm a d, ha, hu0, hc, hu1]
    simp only [bornWeightedOneThird, eta_eq_H_J, a, b, c, d]
    rw [hsym (J v1) u0, hsym (J v0) u1, hsym (J v1) u1]
    ring
  rw [hgap, born_three_step_identity a b c d]
  set w := sub (sub a b) (sub b c)
  have hcs := H_cauchy_schwarz_sq b w
  rw [hu0, one_mul] at hcs
  have hbw : H b w = eta u0 v1 + eta u0 v0 - 2 := by
    have h1 : H b w = H b a + H b c - 2 * H b b := by
      simp [w, H, sub, dot2]; ring
    rw [h1, hu0]
    simp only [eta_eq_H_J, a, b, c]
    ring
  have hnonneg1 : 0 ≤ H (sub (sub b c) (sub c d)) (sub (sub b c) (sub c d)) := by
    simp [H, dot2]; nlinarith [sq_nonneg ((sub (sub b c) (sub c d)).x.1),
                               sq_nonneg ((sub (sub b c) (sub c d)).x.2),
                               sq_nonneg ((sub (sub b c) (sub c d)).xt.1),
                               sq_nonneg ((sub (sub b c) (sub c d)).xt.2)]
  have hnonneg2 : 0 ≤ H (sub (sub a b) (sub c d)) (sub (sub a b) (sub c d)) := by
    simp [H, dot2]; nlinarith [sq_nonneg ((sub (sub a b) (sub c d)).x.1),
                               sq_nonneg ((sub (sub a b) (sub c d)).x.2),
                               sq_nonneg ((sub (sub a b) (sub c d)).xt.1),
                               sq_nonneg ((sub (sub a b) (sub c d)).xt.2)]
  rw [hbw] at hcs
  nlinarith
/-- Théorème P3 : Relèvement strict du seuil au-dessus de w = 1/3 sous plancher symplectique δ > 0.
    Pour tout δ ∈ (0, 1], S_(1,1,1,1/3) ≤ 8/3 − δ⁴/6 < 8/3. -/
theorem born_symplectic_floor_raises_threshold (u0 u1 v0 v1 : BornVec) (δ : ℝ)
    (hu0 : H u0 u0 = 1) (hu1 : H u1 u1 = 1)
    (hv0 : H v0 v0 = 1) (hv1 : H v1 v1 = 1)
    (hδ_le : δ ^ 2 ≤ 1)
    (hfloor0 : δ ^ 2 ≤ (omega u0 (J v0)) ^ 2)
    (hfloor1 : δ ^ 2 ≤ (omega u0 (J v1)) ^ 2) :
    bornWeightedOneThird u0 u1 v0 v1 ≤ (8 / 3 : ℝ) - δ ^ 4 / 6 := by
  have he0 := eta_le_one_sub_half_delta_sq u0 v0 δ hu0 hv0 hδ_le hfloor0
  have he1 := eta_le_one_sub_half_delta_sq u0 v1 δ hu0 hv1 hδ_le hfloor1
  have hsum : δ ^ 2 ≤ 2 - eta u0 v1 - eta u0 v0 := by linarith
  have hsq : δ ^ 4 ≤ (2 - eta u0 v1 - eta u0 v0) ^ 2 := by
    have h0 : 0 ≤ δ ^ 2 := sq_nonneg δ
    nlinarith
  have hgap := born_weighted_one_third_gap u0 u1 v0 v1 hu0 hu1 hv0 hv1
  linarith

/-!
# Partie 6 : Témoin explicite de non-vacuité pour P3 (δ = 3/5)
Vérifie que les hypothèses de `born_symplectic_floor_raises_threshold` sont
simultanément satisfaites par un quadruple rationnel explicite (sans racine carrée),
garantissant que le théorème n'est pas vide.
-/

def u0_w : BornVec := ⟨(1, 0), (0, 0)⟩
def u1_w : BornVec := ⟨(0, 1), (0, 0)⟩
noncomputable def v0_w : BornVec := ⟨(3 / 5, 0), (4 / 5, 0)⟩
noncomputable def v1_w : BornVec := ⟨(-3 / 5, 0), (4 / 5, 0)⟩

theorem born_symplectic_floor_non_vacuous :
    ∃ (u0 u1 v0 v1 : BornVec) (δ : ℝ),
      0 < δ ∧
      H u0 u0 = 1 ∧ H u1 u1 = 1 ∧ H v0 v0 = 1 ∧ H v1 v1 = 1 ∧
      δ ^ 2 ≤ 1 ∧
      δ ^ 2 ≤ (omega u0 (J v0)) ^ 2 ∧
      δ ^ 2 ≤ (omega u0 (J v1)) ^ 2 ∧
      bornWeightedOneThird u0 u1 v0 v1 ≤ (8 / 3 : ℝ) - δ ^ 4 / 6 := by
  refine ⟨u0_w, u1_w, v0_w, v1_w, (3 / 5 : ℝ), ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · norm_num
  · simp [H, u0_w, dot2]
  · simp [H, u1_w, dot2]
  · simp [H, v0_w, dot2]; norm_num
  · simp [H, v1_w, dot2]; norm_num
  · norm_num
  · simp [omega, J, u0_w, v0_w, dot2]
  · simp [omega, J, u0_w, v1_w, dot2]; norm_num
  · exact born_symplectic_floor_raises_threshold u0_w u1_w v0_w v1_w (3 / 5 : ℝ)
      (by simp [H, u0_w, dot2])
      (by simp [H, u1_w, dot2])
      (by simp [H, v0_w, dot2]; norm_num)
      (by simp [H, v1_w, dot2]; norm_num)
      (by norm_num)
      (by simp [omega, J, u0_w, v0_w, dot2])
      (by simp [omega, J, u0_w, v1_w, dot2]; norm_num)
end BornCHSH
#print axioms BornCHSH.chsh_graph_frustration
#print axioms BornCHSH.chsh_classical_bound
#print axioms BornCHSH.bornCHSH_eq_tsirelson
#print axioms BornCHSH.born_violates_bell
#print axioms BornCHSH.born_tsirelson_bound
#print axioms BornCHSH.H_omega_cauchy_schwarz_sq
#print axioms BornCHSH.eta_omega_bound
#print axioms BornCHSH.born_weighted_one_third_gap
#print axioms BornCHSH.born_symplectic_floor_raises_threshold
#print axioms BornCHSH.born_symplectic_floor_non_vacuous
