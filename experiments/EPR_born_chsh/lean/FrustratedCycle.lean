/-
  Cycle frustré à quatre liens (CHSH pondéré) : partie sans Mathlib.
  Lean 4.26.0, bibliothèque de base seulement.

  Contenu :
  1. Signes ±1 : le cycle est frustré ; la valeur vaut (somme des poids) − 2·(plus petit poids).
  2. Certificat algébrique des « trois pas » : identité polynomiale sur ℤ et sa positivité,
     puis sa version vectorielle (somme sur les coordonnées, vecteurs entiers de toute dimension).

  Ce fichier NE contient PAS l'énoncé sur des vecteurs unité réels (borne de Tsirelson pondérée) :
  il demande Mathlib et se trouve, non compilé, dans `FrustratedCycleReal.lean`.
-/

namespace FrustratedCycle

/-- Un carré d'entier est positif (lemme local, pour ne dépendre d'aucune bibliothèque). -/
theorem sq_nonneg' (a : Int) : 0 ≤ a * a := by
  rcases Int.le_total 0 a with h | h
  · exact Int.mul_nonneg h h
  · have h' : 0 ≤ -a := Int.neg_nonneg.mpr h
    have := Int.mul_nonneg h' h'
    rwa [Int.neg_mul_neg] at this

/-- `s` est un signe : +1 ou −1. -/
def IsSign (s : Int) : Prop := s = 1 ∨ s = -1

/-! ## 1. Signes -/

/-- Frustration : aucun choix de signes ne satisfait trois accords et un désaccord. -/
theorem frustrated (a0 a1 b0 b1 : Int)
    (ha0 : IsSign a0) (ha1 : IsSign a1) (hb0 : IsSign b0) (hb1 : IsSign b1) :
    ¬ (a0 * b0 = 1 ∧ a0 * b1 = 1 ∧ a1 * b0 = 1 ∧ a1 * b1 = -1) := by
  rcases ha0 with rfl | rfl <;> rcases ha1 with rfl | rfl <;>
  rcases hb0 with rfl | rfl <;> rcases hb1 with rfl | rfl <;> decide

/-- Borne des signes, poids entiers positifs : la valeur ne dépasse pas
(somme des poids) − 2m dès que m minore les quatre poids.
L'hypothèse de positivité est nécessaire : sans elle l'énoncé est faux, et la première
version de ce fichier, qui l'oubliait, a été refusée par le noyau. -/
theorem signs_le (w00 w01 w10 w11 m : Int) (a0 a1 b0 b1 : Int)
    (ha0 : IsSign a0) (ha1 : IsSign a1) (hb0 : IsSign b0) (hb1 : IsSign b1)
    (p00 : 0 ≤ w00) (p01 : 0 ≤ w01) (p10 : 0 ≤ w10)
    (h00 : m ≤ w00) (h01 : m ≤ w01) (h10 : m ≤ w10) (h11 : m ≤ w11) :
    w00 * (a0 * b0) + w01 * (a0 * b1) + w10 * (a1 * b0) - w11 * (a1 * b1)
      ≤ w00 + w01 + w10 + w11 - 2 * m := by
  rcases ha0 with rfl | rfl <;> rcases ha1 with rfl | rfl <;>
  rcases hb0 with rfl | rfl <;> rcases hb1 with rfl | rfl <;> omega

/-- La borne est atteinte : on peut sacrifier n'importe lequel des quatre liens. -/
theorem signs_attained (w00 w01 w10 w11 : Int) :
    (∃ a0 a1 b0 b1 : Int, IsSign a0 ∧ IsSign a1 ∧ IsSign b0 ∧ IsSign b1 ∧
      w00 * (a0 * b0) + w01 * (a0 * b1) + w10 * (a1 * b0) - w11 * (a1 * b1)
        = w00 + w01 + w10 + w11 - 2 * w00) ∧
    (∃ a0 a1 b0 b1 : Int, IsSign a0 ∧ IsSign a1 ∧ IsSign b0 ∧ IsSign b1 ∧
      w00 * (a0 * b0) + w01 * (a0 * b1) + w10 * (a1 * b0) - w11 * (a1 * b1)
        = w00 + w01 + w10 + w11 - 2 * w01) ∧
    (∃ a0 a1 b0 b1 : Int, IsSign a0 ∧ IsSign a1 ∧ IsSign b0 ∧ IsSign b1 ∧
      w00 * (a0 * b0) + w01 * (a0 * b1) + w10 * (a1 * b0) - w11 * (a1 * b1)
        = w00 + w01 + w10 + w11 - 2 * w10) ∧
    (∃ a0 a1 b0 b1 : Int, IsSign a0 ∧ IsSign a1 ∧ IsSign b0 ∧ IsSign b1 ∧
      w00 * (a0 * b0) + w01 * (a0 * b1) + w10 * (a1 * b0) - w11 * (a1 * b1)
        = w00 + w01 + w10 + w11 - 2 * w11) := by
  refine ⟨⟨1, -1, -1, 1, ?_⟩, ⟨1, 1, 1, -1, ?_⟩, ⟨1, -1, 1, 1, ?_⟩, ⟨1, 1, 1, 1, ?_⟩⟩ <;>
    (refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> first | (left; rfl) | (right; rfl) | omega)

/-- Inégalité CHSH usuelle (poids égaux à 1) : au plus 2. -/
theorem chsh_le_two (a0 a1 b0 b1 : Int)
    (ha0 : IsSign a0) (ha1 : IsSign a1) (hb0 : IsSign b0) (hb1 : IsSign b1) :
    a0 * b0 + a0 * b1 + a1 * b0 - a1 * b1 ≤ 2 := by
  have h := signs_le 1 1 1 1 1 a0 a1 b0 b1 ha0 ha1 hb0 hb1 (by decide) (by decide) (by decide)
    (Int.le_refl _) (Int.le_refl _) (Int.le_refl _) (Int.le_refl _)
  omega

/-! ## 2. Les trois pas : certificat algébrique -/

/-- Identité polynomiale (un pas par lien fort de poids u, v, t ; lien faible de poids w). -/
theorem three_step_identity (u v t w x y z : Int) :
    u * v * t * (u * (x * x) + v * (y * y) + t * (z * z) - w * ((x + y + z) * (x + y + z)))
      = (u * v * t - w * (v * t + u * t + u * v)) * (u * (x * x) + v * (y * y) + t * (z * z))
        + w * (t * ((u * x - v * y) * (u * x - v * y)) + v * ((u * x - t * z) * (u * x - t * z))
              + u * ((v * y - t * z) * (v * y - t * z))) := by
  grind

/-- Positivité : si w·(vt + ut + uv) ≤ uvt (« la résistance du lien faible dépasse la somme
des autres »), étaler la torsion sur les trois liens forts coûte au moins autant que la
concentrer sur le lien faible. Scalaires entiers. -/
theorem three_step_scalar (u v t w x y z : Int) (hu : 0 ≤ u) (hv : 0 ≤ v) (ht : 0 ≤ t) (hw : 0 ≤ w)
    (h : w * (v * t + u * t + u * v) ≤ u * v * t) :
    u * v * t * (w * ((x + y + z) * (x + y + z)))
      ≤ u * v * t * (u * (x * x) + v * (y * y) + t * (z * z)) := by
  have id := three_step_identity u v t w x y z
  have sq : ∀ a : Int, 0 ≤ a * a := sq_nonneg'
  have c0 : 0 ≤ u * v * t - w * (v * t + u * t + u * v) := Int.sub_nonneg.mpr h
  have n1 : 0 ≤ u * (x * x) + v * (y * y) + t * (z * z) :=
    Int.add_nonneg (Int.add_nonneg (Int.mul_nonneg hu (sq x)) (Int.mul_nonneg hv (sq y)))
      (Int.mul_nonneg ht (sq z))
  have n2 : 0 ≤ t * ((u * x - v * y) * (u * x - v * y)) + v * ((u * x - t * z) * (u * x - t * z))
      + u * ((v * y - t * z) * (v * y - t * z)) :=
    Int.add_nonneg (Int.add_nonneg (Int.mul_nonneg ht (sq _)) (Int.mul_nonneg hv (sq _)))
      (Int.mul_nonneg hu (sq _))
  have rhs : 0 ≤ (u * v * t - w * (v * t + u * t + u * v)) * (u * (x * x) + v * (y * y) + t * (z * z))
      + w * (t * ((u * x - v * y) * (u * x - v * y)) + v * ((u * x - t * z) * (u * x - t * z))
            + u * ((v * y - t * z) * (v * y - t * z))) :=
    Int.add_nonneg (Int.mul_nonneg c0 n1) (Int.mul_nonneg hw n2)
  have : 0 ≤ u * v * t * (u * (x * x) + v * (y * y) + t * (z * z)
      - w * ((x + y + z) * (x + y + z))) := by rw [id]; exact rhs
  grind

/-! ### Version vectorielle : somme sur les coordonnées -/

/-- Une liste de triplets (xᵢ, yᵢ, zᵢ) : les coordonnées de trois vecteurs entiers x, y, z. -/
abbrev Triples := List (Int × Int × Int)

def nx (L : Triples) : Int := (L.map fun p => p.1 * p.1).sum
def ny (L : Triples) : Int := (L.map fun p => p.2.1 * p.2.1).sum
def nz (L : Triples) : Int := (L.map fun p => p.2.2 * p.2.2).sum
def nsum (L : Triples) : Int :=
  (L.map fun p => (p.1 + p.2.1 + p.2.2) * (p.1 + p.2.1 + p.2.2)).sum

/-- Trois pas, vecteurs entiers de dimension quelconque :
uvt · w · ‖x + y + z‖² ≤ uvt · (u‖x‖² + v‖y‖² + t‖z‖²). -/
theorem three_step_vector (u v t w : Int) (hu : 0 ≤ u) (hv : 0 ≤ v) (ht : 0 ≤ t) (hw : 0 ≤ w)
    (h : w * (v * t + u * t + u * v) ≤ u * v * t) (L : Triples) :
    u * v * t * (w * nsum L) ≤ u * v * t * (u * nx L + v * ny L + t * nz L) := by
  induction L with
  | nil => simp [nsum, nx, ny, nz]
  | cons p L ih =>
    obtain ⟨x, y, z⟩ := p
    have hs := three_step_scalar u v t w x y z hu hv ht hw h
    simp only [nsum, nx, ny, nz, List.map_cons, List.sum_cons] at ih ⊢
    grind

/-- Cas du jeu (1, 1, 1, w) : le seuil 1/3, écrit sans division (3w ≤ 1 devient 3p ≤ q pour w = p/q). -/
theorem one_third (p q : Int) (hp : 0 ≤ p) (hq : 0 ≤ q) (h : 3 * p ≤ q) (L : Triples) :
    p * nsum L ≤ q * (nx L + ny L + nz L) := by
  have key := three_step_vector q q q p hq hq hq hp (by
    have : p * (q * q + q * q + q * q) = (3 * p) * (q * q) := by grind
    rw [this]
    have hqq : 0 ≤ q * q := sq_nonneg' q
    have := Int.mul_le_mul_of_nonneg_right h hqq
    grind) L
  -- key : q³·(p·nsum) ≤ q³·(q·(nx+ny+nz)) ; on simplifie par q³ quand q > 0
  rcases Int.lt_or_eq_of_le hq with hpos | hzero
  · have hq3 : 0 < q * q * q := Int.mul_pos (Int.mul_pos hpos hpos) hpos
    have key' : q * q * q * (p * nsum L) ≤ q * q * q * (q * (nx L + ny L + nz L)) := by grind
    exact Int.le_of_mul_le_mul_left key' hq3
  · subst hzero
    have hp0 : p = 0 := by omega
    subst hp0; simp

/-- Le seuil est exact pour le lemme des trois pas : avec trois pas égaux, l'inégalité
équivaut à 3p ≤ q. (Mutant « 2p ≤ q » : faux.) -/
theorem one_third_sharp (p q : Int) :
    p * nsum [(1, 1, 1)] ≤ q * (nx [(1, 1, 1)] + ny [(1, 1, 1)] + nz [(1, 1, 1)]) ↔ 3 * p ≤ q := by
  simp [nsum, nx, ny, nz]
  omega

/-- Non-vacuité : les hypothèses de `three_step_vector` sont satisfaites par des poids non triviaux
(u, v, t, w) = (6, 3, 2, 1), cas d'égalité 1/w = 1/u + 1/v + 1/t. -/
example : (1 : Int) * (3 * 2 + 6 * 2 + 6 * 3) ≤ 6 * 3 * 2 := by decide

end FrustratedCycle

#print axioms FrustratedCycle.frustrated
#print axioms FrustratedCycle.signs_le
#print axioms FrustratedCycle.signs_attained
#print axioms FrustratedCycle.chsh_le_two
#print axioms FrustratedCycle.three_step_identity
#print axioms FrustratedCycle.three_step_scalar
#print axioms FrustratedCycle.three_step_vector
#print axioms FrustratedCycle.one_third
#print axioms FrustratedCycle.one_third_sharp
