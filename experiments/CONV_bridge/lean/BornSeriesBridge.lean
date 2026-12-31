import BornGeneralCycles
import SeriesCriterion

/-!
# Bridge: the dual certificate of a frustrated cycle and the Born-space vectors

Two files, written in two repositories, prove the same threshold from two sides.
* `SeriesCriterion.lean` (FrustratedOptimality, copied byte for byte): the dual certificate form
  `Convergence.cycleForm` is nonnegative iff the series-resistance criterion holds.
* `BornGeneralCycles.lean` (this repository): unit Born vectors beat the sign value iff it fails.

This file joins them. The mathematics is known (Hong, Lee, Wei 2021, Theorem 2; semidefinite
duality); only the formal link is added.
-/

namespace ConvergenceBridge
open BornCHSH

/-- Value of a family of Born vectors on the frustrated cycle: satisfied bonds of weight `w i`,
violated closing bond of weight `a`. -/
noncomputable def bornValue (N : ℕ) (w : ℕ → ℝ) (a : ℝ) (u : Fin (N + 1) → BornVec) : ℝ :=
  (∑ i : Fin N, w i * H (u i.castSucc) (u i.succ)) - a * H (u 0) (u (Fin.last N))

/-- Value of the signs that sacrifice the closing bond. It is the best sign value when that bond is
the weakest; no theorem below assumes it. -/
noncomputable def signValue (N : ℕ) (w : ℕ → ℝ) (a : ℝ) : ℝ :=
  (∑ i : Fin N, w i) - a

theorem sum_one_div_eq (N : ℕ) (w : ℕ → ℝ) :
    ∑ j ∈ Finset.range N, 1 / w j = ∑ i : Fin N, (w i)⁻¹ := by
  rw [Finset.sum_range]
  simp only [one_div]

/-- No family of unit Born vectors beats the sign value iff the dual certificate form is
nonnegative. -/
theorem no_born_advantage_iff_certificate (N : ℕ) (hN : 1 ≤ N) (w : ℕ → ℝ)
    (hw : ∀ j < N, 0 < w j) (a : ℝ) (ha : 0 < a) :
    (∀ u : Fin (N + 1) → BornVec, (∀ k, H (u k) (u k) = 1) →
        bornValue N w a u ≤ signValue N w a) ↔
      ∀ φ : ℕ → ℝ, 0 ≤ Convergence.cycleForm N w a φ := by
  have key := BornCyclesP4.born_general_cycle_series_resistance_iff N hN
    (fun i : Fin N => w i) a (fun i => hw i i.isLt) ha
  rw [Convergence.cycle_certificate_psd_iff N w hw a ha.le, sum_one_div_eq]
  constructor
  · intro h
    by_contra hc
    obtain ⟨u, hu, hlt⟩ := key.mpr (not_le.mp hc)
    exact absurd (h u hu) (not_le.mpr hlt)
  · intro h u hu
    by_contra hc
    exact absurd (key.mp ⟨u, hu, not_le.mp hc⟩) (not_lt.mpr h)

/-- Physical corollary read off the dual side: at equal weights, on a frustrated cycle of at least
three bonds, some unit Born vectors beat the sign value. `N = 3` is CHSH. -/
theorem equal_weights_born_advantage (N : ℕ) (hN : 2 ≤ N) (c : ℝ) (hc : 0 < c) :
    ∃ u : Fin (N + 1) → BornVec, (∀ k, H (u k) (u k) = 1) ∧
      signValue N (fun _ => c) c < bornValue N (fun _ => c) c u := by
  by_contra hno
  refine Convergence.equal_weights_not_psd N hN c hc ?_
  refine (no_born_advantage_iff_certificate N (by omega) (fun _ => c) (fun _ _ => hc) c hc).mp ?_
  intro u hu
  by_contra hlt
  exact hno ⟨u, hu, not_le.mp hlt⟩

end ConvergenceBridge

#print axioms ConvergenceBridge.no_born_advantage_iff_certificate
#print axioms ConvergenceBridge.equal_weights_born_advantage
