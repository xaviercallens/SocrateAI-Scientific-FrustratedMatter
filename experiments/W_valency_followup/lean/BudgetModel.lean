/-
Track W, lead W3 — the minimal ligand-budget model never selects Th3P4.
Written with AI assistance (Claude Code), 25–26 December 2026. Compiled against Mathlib; standard axioms only.

Scope, stated plainly: this file proves an elementary inequality about the MODEL of `../PREREG.md` (W3). It proves
nothing about real particles, nothing about the lattice sums themselves (the three numbers `rC`, `rT`, `rN` are
hypotheses here; they come from a floating-point computation), and nothing about the paper it is a comment on.
-/
import Mathlib

namespace BudgetModel

/-- Bonding term of a site with `Z` contacts when a contact saturates at the fraction `f` of the budget. -/
noncomputable def bond (f : ℝ) (Z : ℝ) : ℝ := min 1 (Z * f)

/-- Energy per particle of CsCl (coordination 8:8). -/
noncomputable def eCsCl (f ρ rC : ℝ) : ℝ := -(bond f 8) + ρ * rC
/-- Energy per particle of NaCl (coordination 6:6). -/
noncomputable def eNaCl (f ρ rN : ℝ) : ℝ := -(bond f 6) + ρ * rN
/-- Energy per particle of Th3P4: 12 sites with 8 contacts and 16 sites with 6 contacts per cell of 28. -/
noncomputable def eTh3P4 (f ρ rT : ℝ) : ℝ := -((12 * bond f 8 + 16 * bond f 6) / 28) + ρ * rT

/-- If the like-charge sum of Th3P4 is at least the 3:4 mean of those of CsCl and NaCl, then for every saturation
fraction `f` and every repulsion weight `ρ ≥ 0` the energy of Th3P4 is at least that of CsCl or that of NaCl:
Th3P4 is never strictly the lowest. -/
theorem th3p4_never_strictly_lowest (f ρ rC rT rN : ℝ) (hρ : 0 ≤ ρ) (hr : (3 * rC + 4 * rN) / 7 ≤ rT) :
    min (eCsCl f ρ rC) (eNaCl f ρ rN) ≤ eTh3P4 f ρ rT := by
  have hmean : (3 * eCsCl f ρ rC + 4 * eNaCl f ρ rN) / 7 ≤ eTh3P4 f ρ rT := by
    unfold eCsCl eNaCl eTh3P4
    have h := mul_le_mul_of_nonneg_left hr hρ
    linarith
  rcases le_total (eCsCl f ρ rC) (eNaCl f ρ rN) with h | h
  · rw [min_eq_left h]; linarith
  · rw [min_eq_right h]; linarith

/-- With a strict inequality on the like-charge sums and `ρ > 0`, Th3P4 is strictly above one of the two. -/
theorem th3p4_strictly_above (f ρ rC rT rN : ℝ) (hρ : 0 < ρ) (hr : (3 * rC + 4 * rN) / 7 < rT) :
    min (eCsCl f ρ rC) (eNaCl f ρ rN) < eTh3P4 f ρ rT := by
  have hmean : (3 * eCsCl f ρ rC + 4 * eNaCl f ρ rN) / 7 < eTh3P4 f ρ rT := by
    unfold eCsCl eNaCl eTh3P4
    have h := mul_lt_mul_of_pos_left hr hρ
    linarith
  rcases le_total (eCsCl f ρ rC) (eNaCl f ρ rN) with h | h
  · rw [min_eq_left h]; linarith
  · rw [min_eq_right h]; linarith

/-- The rule of the paper read as a cap: a site cannot hold more saturated contacts than `1/f`. -/
theorem contacts_le_inv (f : ℝ) (Z : ℝ) (hf : 0 < f) (hsat : Z * f ≤ 1) : Z ≤ 1 / f := by
  rw [le_div_iff₀ hf]; exact hsat

end BudgetModel

#print axioms BudgetModel.th3p4_never_strictly_lowest
#print axioms BudgetModel.th3p4_strictly_above
#print axioms BudgetModel.contacts_le_inv
