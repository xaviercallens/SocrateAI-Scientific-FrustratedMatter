import BornCHSH
import BornCHSH_Phi


namespace BornCyclesP4
open BornCHSH BornCHSHPhi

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

end BornCyclesP4

#print axioms BornCyclesP4.born_general_cycle_phi_beats_all_signs
