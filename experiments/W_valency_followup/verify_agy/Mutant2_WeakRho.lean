import Mathlib

namespace BudgetModelMutant2

noncomputable def bond (f : ℝ) (Z : ℝ) : ℝ := min 1 (Z * f)
noncomputable def eCsCl (f ρ rC : ℝ) : ℝ := -(bond f 8) + ρ * rC
noncomputable def eNaCl (f ρ rN : ℝ) : ℝ := -(bond f 6) + ρ * rN
noncomputable def eTh3P4 (f ρ rT : ℝ) : ℝ := -((12 * bond f 8 + 16 * bond f 6) / 28) + ρ * rT

-- Mutant 2: weaken `0 < ρ` to `0 ≤ ρ` in `th3p4_strictly_above` (false at ρ = 0, f = 1/6; must FAIL to compile)
theorem th3p4_strictly_above_weak_rho (f ρ rC rT rN : ℝ) (hρ : 0 ≤ ρ) (hr : (3 * rC + 4 * rN) / 7 < rT) :
    min (eCsCl f ρ rC) (eNaCl f ρ rN) < eTh3P4 f ρ rT := by
  have hmean : (3 * eCsCl f ρ rC + 4 * eNaCl f ρ rN) / 7 < eTh3P4 f ρ rT := by
    unfold eCsCl eNaCl eTh3P4
    have h := mul_le_mul_of_nonneg_left (le_of_lt hr) hρ
    linarith
  rcases le_total (eCsCl f ρ rC) (eNaCl f ρ rN) with h | h
  · rw [min_eq_left h]; linarith
  · rw [min_eq_right h]; linarith

end BudgetModelMutant2
