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

/-!
# Partie 8 : Pont CSW complet — Représentation orthonormale de Ci_8[1,4] et ϑ(Ci_8[1,4]) = 2 + √2
On prouve :
1. Borne supérieure de Lovász : pour TOUTE représentation orthonormale `v : Fin 8 → BornVec` de
   `Ci_8[1,4]` et toute poignée unitaire `c`, ∑ i, H(c, v i)² ≤ 2 + √2 (via un certificat SOS
   exact à 4 carrés).
2. Atteinte exacte : une représentation orthonormale explicite `ci8Vec : Fin 8 → BornVec` et
   `ci8Handle : BornVec` atteint exactement ∑ i, H(ci8Handle, ci8Vec i)² = 2 + √2.
-/

/-- Multiplication scalaire sur BornVec -/
def smul (r : ℝ) (u : BornVec) : BornVec :=
  ⟨(r * u.x.1, r * u.x.2), (r * u.xt.1, r * u.xt.2)⟩

/-- Identité SOS scalaire à 4 carrés certifiant la PSD de (2 + √2)I − M sur Ci_8[1,4] -/
theorem lovasz_ci8_scalar_sos (s x0 x1 x2 x3 x4 x5 x6 x7 : ℝ) (hs : s ^ 2 = 2) :
    (2 + s) * (x0 ^ 2 + x1 ^ 2 + x2 ^ 2 + x3 ^ 2 + x4 ^ 2 + x5 ^ 2 + x6 ^ 2 + x7 ^ 2) -
      (x0 + x1 + x2 + x3 + x4 + x5 + x6 + x7) ^ 2 +
      4 * (x0 * x1 + x1 * x2 + x2 * x3 + x3 * x4 + x4 * x5 + x5 * x6 + x6 * x7 + x7 * x0) +
      (4 - 2 * s) * (x0 * x4 + x1 * x5 + x2 * x6 + x3 * x7) =
    (x0 - x2 + x4 - x6) ^ 2 + (x1 - x3 + x5 - x7) ^ 2 +
      s * ((x0 - x4 + (s / 2) * (x1 - x3 - x5 + x7)) ^ 2 +
           (x2 - x6 + (s / 2) * (x1 + x3 - x5 - x7)) ^ 2) := by
  have h2 : s ^ 3 = 2 * s := by
    calc s ^ 3 = s ^ 2 * s := by ring
      _ = 2 * s := by rw [hs]
  ring_nf
  rw [h2, hs]
  ring

/-- Inégalité vectorielle clé pour le certificat dual de Lovász sur BornVec :
    si les paires adjacentes dans Ci_8[1,4] sont H-orthogonales, alors
    H(∑ w_i, ∑ w_i) ≤ (2 + √2) · ∑ H(w_i, w_i). -/
theorem lovasz_ci8_quad_bound (w : Fin 8 → BornVec)
    (horth : ∀ i j : Fin 8, chshAdj i j = true → H (w i) (w j) = 0) :
    let W := add (add (add (w 0) (w 1)) (add (w 2) (w 3)))
                 (add (add (w 4) (w 5)) (add (w 6) (w 7)))
    H W W ≤ (2 + Real.sqrt 2) *
      (H (w 0) (w 0) + H (w 1) (w 1) + H (w 2) (w 2) + H (w 3) (w 3) +
       H (w 4) (w 4) + H (w 5) (w 5) + H (w 6) (w 6) + H (w 7) (w 7)) := by
  intro W
  set s := Real.sqrt 2
  have hs : s ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hs_nn : 0 ≤ s := Real.sqrt_nonneg 2
  have hstep1 :
      H (w 0) (w 1) + H (w 1) (w 2) + H (w 2) (w 3) + H (w 3) (w 4) +
      H (w 4) (w 5) + H (w 5) (w 6) + H (w 6) (w 7) + H (w 7) (w 0) = 0 := by
    rw [horth 0 1 (by decide), horth 1 2 (by decide), horth 2 3 (by decide), horth 3 4 (by decide),
        horth 4 5 (by decide), horth 5 6 (by decide), horth 6 7 (by decide), horth 7 0 (by decide)]
    ring
  have hstep4 :
      H (w 0) (w 4) + H (w 1) (w 5) + H (w 2) (w 6) + H (w 3) (w 7) = 0 := by
    rw [horth 0 4 (by decide), horth 1 5 (by decide), horth 2 6 (by decide), horth 3 7 (by decide)]
    ring
  have hcoord : ∀ (f : BornVec → ℝ),
      0 ≤ (2 + s) * ((f (w 0)) ^ 2 + (f (w 1)) ^ 2 + (f (w 2)) ^ 2 + (f (w 3)) ^ 2 +
                     (f (w 4)) ^ 2 + (f (w 5)) ^ 2 + (f (w 6)) ^ 2 + (f (w 7)) ^ 2) -
          (f (w 0) + f (w 1) + f (w 2) + f (w 3) + f (w 4) + f (w 5) + f (w 6) + f (w 7)) ^ 2 +
          4 * (f (w 0) * f (w 1) + f (w 1) * f (w 2) + f (w 2) * f (w 3) + f (w 3) * f (w 4) +
               f (w 4) * f (w 5) + f (w 5) * f (w 6) + f (w 6) * f (w 7) + f (w 7) * f (w 0)) +
          (4 - 2 * s) * (f (w 0) * f (w 4) + f (w 1) * f (w 5) + f (w 2) * f (w 6) + f (w 3) * f (w 7)) := by
    intro f
    rw [lovasz_ci8_scalar_sos s (f (w 0)) (f (w 1)) (f (w 2)) (f (w 3))
          (f (w 4)) (f (w 5)) (f (w 6)) (f (w 7)) hs]
    positivity
  have h1 := hcoord (fun u => u.x.1)
  have h2 := hcoord (fun u => u.x.2)
  have h3 := hcoord (fun u => u.xt.1)
  have h4 := hcoord (fun u => u.xt.2)
  have hsum_eq :
      (2 + s) * (H (w 0) (w 0) + H (w 1) (w 1) + H (w 2) (w 2) + H (w 3) (w 3) +
                 H (w 4) (w 4) + H (w 5) (w 5) + H (w 6) (w 6) + H (w 7) (w 7)) - H W W =
      (2 + s) * (H (w 0) (w 0) + H (w 1) (w 1) + H (w 2) (w 2) + H (w 3) (w 3) +
                 H (w 4) (w 4) + H (w 5) (w 5) + H (w 6) (w 6) + H (w 7) (w 7)) - H W W +
        4 * (H (w 0) (w 1) + H (w 1) (w 2) + H (w 2) (w 3) + H (w 3) (w 4) +
             H (w 4) (w 5) + H (w 5) (w 6) + H (w 6) (w 7) + H (w 7) (w 0)) +
        (4 - 2 * s) * (H (w 0) (w 4) + H (w 1) (w 5) + H (w 2) (w 6) + H (w 3) (w 7)) := by
    rw [hstep1, hstep4]; ring
  have hexpand :
      (2 + s) * (H (w 0) (w 0) + H (w 1) (w 1) + H (w 2) (w 2) + H (w 3) (w 3) +
                 H (w 4) (w 4) + H (w 5) (w 5) + H (w 6) (w 6) + H (w 7) (w 7)) - H W W +
        4 * (H (w 0) (w 1) + H (w 1) (w 2) + H (w 2) (w 3) + H (w 3) (w 4) +
             H (w 4) (w 5) + H (w 5) (w 6) + H (w 6) (w 7) + H (w 7) (w 0)) +
        (4 - 2 * s) * (H (w 0) (w 4) + H (w 1) (w 5) + H (w 2) (w 6) + H (w 3) (w 7)) =
      ((2 + s) * ((w 0).x.1 ^ 2 + (w 1).x.1 ^ 2 + (w 2).x.1 ^ 2 + (w 3).x.1 ^ 2 +
                  (w 4).x.1 ^ 2 + (w 5).x.1 ^ 2 + (w 6).x.1 ^ 2 + (w 7).x.1 ^ 2) -
       ((w 0).x.1 + (w 1).x.1 + (w 2).x.1 + (w 3).x.1 + (w 4).x.1 + (w 5).x.1 + (w 6).x.1 + (w 7).x.1) ^ 2 +
       4 * ((w 0).x.1 * (w 1).x.1 + (w 1).x.1 * (w 2).x.1 + (w 2).x.1 * (w 3).x.1 + (w 3).x.1 * (w 4).x.1 +
            (w 4).x.1 * (w 5).x.1 + (w 5).x.1 * (w 6).x.1 + (w 6).x.1 * (w 7).x.1 + (w 7).x.1 * (w 0).x.1) +
       (4 - 2 * s) * ((w 0).x.1 * (w 4).x.1 + (w 1).x.1 * (w 5).x.1 + (w 2).x.1 * (w 6).x.1 + (w 3).x.1 * (w 7).x.1)) +
      ((2 + s) * ((w 0).x.2 ^ 2 + (w 1).x.2 ^ 2 + (w 2).x.2 ^ 2 + (w 3).x.2 ^ 2 +
                  (w 4).x.2 ^ 2 + (w 5).x.2 ^ 2 + (w 6).x.2 ^ 2 + (w 7).x.2 ^ 2) -
       ((w 0).x.2 + (w 1).x.2 + (w 2).x.2 + (w 3).x.2 + (w 4).x.2 + (w 5).x.2 + (w 6).x.2 + (w 7).x.2) ^ 2 +
       4 * ((w 0).x.2 * (w 1).x.2 + (w 1).x.2 * (w 2).x.2 + (w 2).x.2 * (w 3).x.2 + (w 3).x.2 * (w 4).x.2 +
            (w 4).x.2 * (w 5).x.2 + (w 5).x.2 * (w 6).x.2 + (w 6).x.2 * (w 7).x.2 + (w 7).x.2 * (w 0).x.2) +
       (4 - 2 * s) * ((w 0).x.2 * (w 4).x.2 + (w 1).x.2 * (w 5).x.2 + (w 2).x.2 * (w 6).x.2 + (w 3).x.2 * (w 7).x.2)) +
      ((2 + s) * ((w 0).xt.1 ^ 2 + (w 1).xt.1 ^ 2 + (w 2).xt.1 ^ 2 + (w 3).xt.1 ^ 2 +
                  (w 4).xt.1 ^ 2 + (w 5).xt.1 ^ 2 + (w 6).xt.1 ^ 2 + (w 7).xt.1 ^ 2) -
       ((w 0).xt.1 + (w 1).xt.1 + (w 2).xt.1 + (w 3).xt.1 + (w 4).xt.1 + (w 5).xt.1 + (w 6).xt.1 + (w 7).xt.1) ^ 2 +
       4 * ((w 0).xt.1 * (w 1).xt.1 + (w 1).xt.1 * (w 2).xt.1 + (w 2).xt.1 * (w 3).xt.1 + (w 3).xt.1 * (w 4).xt.1 +
            (w 4).xt.1 * (w 5).xt.1 + (w 5).xt.1 * (w 6).xt.1 + (w 6).xt.1 * (w 7).xt.1 + (w 7).xt.1 * (w 0).xt.1) +
       (4 - 2 * s) * ((w 0).xt.1 * (w 4).xt.1 + (w 1).xt.1 * (w 5).xt.1 + (w 2).xt.1 * (w 6).xt.1 + (w 3).xt.1 * (w 7).xt.1)) +
      ((2 + s) * ((w 0).xt.2 ^ 2 + (w 1).xt.2 ^ 2 + (w 2).xt.2 ^ 2 + (w 3).xt.2 ^ 2 +
                  (w 4).xt.2 ^ 2 + (w 5).xt.2 ^ 2 + (w 6).xt.2 ^ 2 + (w 7).xt.2 ^ 2) -
       ((w 0).xt.2 + (w 1).xt.2 + (w 2).xt.2 + (w 3).xt.2 + (w 4).xt.2 + (w 5).xt.2 + (w 6).xt.2 + (w 7).xt.2) ^ 2 +
       4 * ((w 0).xt.2 * (w 1).xt.2 + (w 1).xt.2 * (w 2).xt.2 + (w 2).xt.2 * (w 3).xt.2 + (w 3).xt.2 * (w 4).xt.2 +
            (w 4).xt.2 * (w 5).xt.2 + (w 5).xt.2 * (w 6).xt.2 + (w 6).xt.2 * (w 7).xt.2 + (w 7).xt.2 * (w 0).xt.2) +
       (4 - 2 * s) * ((w 0).xt.2 * (w 4).xt.2 + (w 1).xt.2 * (w 5).xt.2 + (w 2).xt.2 * (w 6).xt.2 + (w 3).xt.2 * (w 7).xt.2)) := by
    simp only [W, H, add, dot2]; ring
  linarith

/-- Borne supérieure de Lovász sur Ci_8[1,4] :
    pour toute représentation orthonormale `v : Fin 8 → BornVec` et toute poignée unitaire `c`,
    ∑ i : Fin 8, H(c, v i)² ≤ 2 + √2. -/
theorem lovasz_theta_ci8_le (v : Fin 8 → BornVec) (c : BornVec)
    (hc : H c c = 1)
    (hunit : ∀ i : Fin 8, H (v i) (v i) = 1)
    (horth : ∀ i j : Fin 8, chshAdj i j = true → H (v i) (v j) = 0) :
    (H c (v 0)) ^ 2 + (H c (v 1)) ^ 2 + (H c (v 2)) ^ 2 + (H c (v 3)) ^ 2 +
    (H c (v 4)) ^ 2 + (H c (v 5)) ^ 2 + (H c (v 6)) ^ 2 + (H c (v 7)) ^ 2 ≤
      2 + Real.sqrt 2 := by
  let w : Fin 8 → BornVec := fun i => smul (H c (v i)) (v i)
  have hw_orth : ∀ i j : Fin 8, chshAdj i j = true → H (w i) (w j) = 0 := by
    intro i j hij
    have hmul : H (w i) (w j) = H c (v i) * H c (v j) * H (v i) (v j) := by
      simp only [w, H, smul, dot2]; ring
    rw [hmul, horth i j hij, mul_zero]
  have hw_norm : ∀ i : Fin 8, H (w i) (w i) = (H c (v i)) ^ 2 := by
    intro i
    have hmul : H (w i) (w i) = (H c (v i)) ^ 2 * H (v i) (v i) := by
      simp only [w, H, smul, dot2]; ring
    rw [hmul, hunit i, mul_one]
  set W := add (add (add (w 0) (w 1)) (add (w 2) (w 3)))
               (add (add (w 4) (w 5)) (add (w 6) (w 7)))
  set S := (H c (v 0)) ^ 2 + (H c (v 1)) ^ 2 + (H c (v 2)) ^ 2 + (H c (v 3)) ^ 2 +
           (H c (v 4)) ^ 2 + (H c (v 5)) ^ 2 + (H c (v 6)) ^ 2 + (H c (v 7)) ^ 2
  have hS_nn : 0 ≤ S := by positivity
  have hcW : H c W = S := by
    simp only [W, S, w, H, add, smul, dot2]; ring
  have hcs : S ^ 2 ≤ H W W := by
    have h := H_cauchy_schwarz_sq c W
    rw [hc, one_mul, hcW] at h
    exact h
  have hquad := lovasz_ci8_quad_bound w hw_orth
  dsimp only at hquad
  rw [hw_norm 0, hw_norm 1, hw_norm 2, hw_norm 3,
      hw_norm 4, hw_norm 5, hw_norm 6, hw_norm 7] at hquad
  have hsq : S ^ 2 ≤ (2 + Real.sqrt 2) * S := le_trans hcs hquad
  by_cases hS0 : S = 0
  · rw [hS0]; positivity
  · have hS_pos : 0 < S := lt_of_le_of_ne hS_nn (Ne.symm hS0)
    nlinarith

/-- Représentation orthonormale explicite dans BornVec des 8 sommets de Ci_8[1,4]
    (produits tensoriels des bases optimales d'Alice 0, π/4 et de Bob ±π/8). -/
noncomputable def c8 : ℝ := Real.sqrt (2 + Real.sqrt 2) / 2
noncomputable def s8 : ℝ := Real.sqrt (2 - Real.sqrt 2) / 2
noncomputable def r2 : ℝ := 1 / Real.sqrt 2

theorem c8_sq : c8 ^ 2 = (2 + Real.sqrt 2) / 4 := by
  simp only [c8]
  rw [div_pow, Real.sq_sqrt (by positivity)]
  norm_num

theorem s8_sq : s8 ^ 2 = (2 - Real.sqrt 2) / 4 := by
  simp only [s8]
  have h2 : Real.sqrt 2 ≤ 2 := by
    rw [Real.sqrt_le_iff]; norm_num
  rw [div_pow, Real.sq_sqrt (by linarith)]
  norm_num

theorem c8_mul_s8 : c8 * s8 = Real.sqrt 2 / 4 := by
  have hnn1 : 0 ≤ c8 * s8 := by simp only [c8, s8]; positivity
  have hnn2 : 0 ≤ Real.sqrt 2 / 4 := by positivity
  have hsq : (c8 * s8) ^ 2 = (Real.sqrt 2 / 4) ^ 2 := by
    rw [mul_pow, c8_sq, s8_sq, div_pow, Real.sq_sqrt (by norm_num)]
    ring_nf
    rw [Real.sq_sqrt (by norm_num)]
    ring
  nlinarith

theorem r2_sq : r2 ^ 2 = 1 / 2 := by
  simp only [r2]
  rw [div_pow, one_pow, Real.sq_sqrt (by norm_num)]

/-- Produit tensoriel sur ℝ² × ℝ² vu comme BornVec -/
def kronBorn (a b : ℝ × ℝ) : BornVec :=
  ⟨(a.1 * b.1, a.1 * b.2), (a.2 * b.1, a.2 * b.2)⟩

/-- Les 8 sommets de Ci_8[1,4] dans l'ordre du cycle d'exclusivité CHSH :
    0:(0,0|0,0), 1:(1,1|0,1), 2:(1,0|1,1), 3:(0,0|1,0),
    4:(1,1|0,0), 5:(0,0|0,1), 6:(0,1|1,1), 7:(1,1|1,0). -/
noncomputable def ci8Vec : Fin 8 → BornVec
  | ⟨0, _⟩ => kronBorn (1, 0) (c8, s8)
  | ⟨1, _⟩ => kronBorn (0, 1) (s8, c8)
  | ⟨2, _⟩ => kronBorn (-r2, r2) (c8, -s8)
  | ⟨3, _⟩ => kronBorn (r2, r2) (c8, s8)
  | ⟨4, _⟩ => kronBorn (0, 1) (-s8, c8)
  | ⟨5, _⟩ => kronBorn (1, 0) (c8, -s8)
  | ⟨6, _⟩ => kronBorn (r2, r2) (s8, c8)
  | ⟨7, _⟩ => kronBorn (-r2, r2) (-s8, c8)

/-- Poignée unitaire (état de Bell |Φ+⟩) dans BornVec -/
noncomputable def ci8Handle : BornVec := ⟨(r2, 0), (0, r2)⟩

theorem ci8Handle_unit : H ci8Handle ci8Handle = 1 := by
  simp only [H, ci8Handle, dot2]
  have := r2_sq
  nlinarith

theorem ci8Vec_unit (i : Fin 8) : H (ci8Vec i) (ci8Vec i) = 1 := by
  have hc := c8_sq
  have hs := s8_sq
  have hr := r2_sq
  fin_cases i <;>
    (simp only [ci8Vec, kronBorn, H, dot2]; nlinarith)

theorem ci8Vec_orth (i j : Fin 8) (hij : chshAdj i j = true) :
    H (ci8Vec i) (ci8Vec j) = 0 := by
  have hc := c8_sq
  have hs := s8_sq
  have hcs := c8_mul_s8
  have hr := r2_sq
  fin_cases i <;> fin_cases j <;>
    first
    | exact absurd hij (by decide)
    | (simp only [ci8Vec, kronBorn, H, dot2]; nlinarith)

/-- Atteinte exacte du nombre de Lovász ϑ(Ci_8[1,4]) = 2 + √2 dans l'espace de Born -/
theorem lovasz_theta_ci8_attained :
    (H ci8Handle (ci8Vec 0)) ^ 2 + (H ci8Handle (ci8Vec 1)) ^ 2 +
    (H ci8Handle (ci8Vec 2)) ^ 2 + (H ci8Handle (ci8Vec 3)) ^ 2 +
    (H ci8Handle (ci8Vec 4)) ^ 2 + (H ci8Handle (ci8Vec 5)) ^ 2 +
    (H ci8Handle (ci8Vec 6)) ^ 2 + (H ci8Handle (ci8Vec 7)) ^ 2 =
      2 + Real.sqrt 2 := by
  simp only [ci8Handle, ci8Vec, kronBorn, H, dot2]
  have hc := c8_sq
  have hs := s8_sq
  have hcs := c8_mul_s8
  have hr := r2_sq
  have hr4 : r2 ^ 4 = 1 / 4 := by nlinarith
  have hsq2 : (Real.sqrt 2) ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  nlinarith

end BornCHSH

/-!
# Audit des axiomes (doit afficher uniquement : propext, Classical.choice, Quot.sound)
-/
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
#print axioms BornCHSH.born_weighted_le_signs
#print axioms BornCHSH.born_series_resistance_necessary
#print axioms BornCHSH.born_series_resistance_iff
#print axioms BornCHSH.lovasz_theta_ci8_le
#print axioms BornCHSH.lovasz_theta_ci8_attained
