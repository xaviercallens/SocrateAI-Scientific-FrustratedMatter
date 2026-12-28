import BornCHSH

namespace BornCHSH

/-!
# Partie 8 : Pont CSW complet — Représentation orthonormale de Ci_8[1,4] et ϑ(Ci_8[1,4]) = 2 + √2
On prouve :
1. Borne supérieure de Lovász : pour TOUTE représentation orthonormale `v : Fin 8 → BornVec` de
   `Ci_8[1,4]` et toute poignée unitaire `c`, ∑ i, H(c, v i)² ≤ 2 + √2 (via un certificat SOS
   exact à 4 carrés).
2. Atteinte exacte : une représentation orthonormale explicite `ci8Vec : Fin 8 → BornVec` et
   `ci8Handle : BornVec` atteint exactement ∑ i, H(ci8Handle, ci8Vec i)² = 2 + √2.
-/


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

#print axioms BornCHSH.lovasz_theta_ci8_le
#print axioms BornCHSH.lovasz_theta_ci8_attained
