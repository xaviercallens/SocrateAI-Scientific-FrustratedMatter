/-
Track U (prereg/U_unequal_sharing.md). Arithmetic core of the ligand-budget model with equal or free sharing.
Scope: these theorems are about the model defined in the preregistration, not about any experiment. The combinatorial
facts used as hypotheses (numbers of stable contacts on the real contact graphs) are checked by exact max-flow in
`u_check.py`, not here. Written with AI assistance (Claude, Anthropic).
-/
import Mathlib

namespace UnequalSharing

/-- Energy per particle: `s` stable contacts, `c` geometric contacts, cost `m` per unstable contact. -/
def energy (s c m : ℝ) : ℝ := -s + m * (c - s)

/-- U1. Equal sharing with cap `k`: CsCl has `k/2` stable contacts per particle out of 4, Th3P4 has `3k/7` out of `24/7`
(the 8-coordinated sites are the bottleneck). Then the Th3P4 energy is `6/7` of the CsCl energy. -/
theorem equal_sharing_identity (k m : ℝ) :
    energy (3 * k / 7) (24 / 7) m = 6 / 7 * energy (k / 2) 4 m := by
  unfold energy; ring

/-- U1, consequence: Th3P4 is never strictly below both CsCl and the empty state (energy 0). -/
theorem equal_sharing_never_strictly_lowest (k m : ℝ) :
    min (energy (k / 2) 4 m) 0 ≤ energy (3 * k / 7) (24 / 7) m := by
  rw [equal_sharing_identity]
  rcases le_total (energy (k / 2) 4 m) 0 with h | h
  · rw [min_eq_left h]; linarith
  · rw [min_eq_right h]; positivity

/-- U2, sufficiency: with free sharing, giving `1/ZA` and `1/ZB` per contact stabilises every contact
as soon as `2 φ ≤ 1/ZA + 1/ZB`, within both budgets. -/
theorem free_sharing_sufficient (ZA ZB φ : ℝ) (hA : 0 < ZA) (hB : 0 < ZB) (h : 2 * φ ≤ 1 / ZA + 1 / ZB) :
    ∃ a b : ℝ, 0 ≤ a ∧ 0 ≤ b ∧ ZA * a ≤ 1 ∧ ZB * b ≤ 1 ∧ 2 * φ ≤ a + b :=
  ⟨1 / ZA, 1 / ZB, by positivity, by positivity, by field_simp; exact le_refl _, by field_simp; exact le_refl _, h⟩

/-- U2, necessity by counting: `nA` sites with `ZA` contacts and `nB` sites with `ZB` contacts (`nA ZA = nB ZB` contacts);
if every contact receives `2 φ` out of a total budget `nA + nB`, then `2 φ ≤ 1/ZA + 1/ZB`. -/
theorem free_sharing_necessary (nA nB ZA ZB φ : ℝ) (hnA : 0 < nA) (hnB : 0 < nB) (hA : 0 < ZA) (hB : 0 < ZB)
    (hE : nA * ZA = nB * ZB) (hbud : 2 * φ * (nA * ZA) ≤ nA + nB) : 2 * φ ≤ 1 / ZA + 1 / ZB := by
  have h1 : nA = (nA * ZA) * (1 / ZA) := by field_simp
  have h2 : nB = (nA * ZA) * (1 / ZB) := by rw [hE]; field_simp
  have hpos : 0 < nA * ZA := mul_pos hnA hA
  have : 2 * φ * (nA * ZA) ≤ (1 / ZA + 1 / ZB) * (nA * ZA) := by
    calc 2 * φ * (nA * ZA) ≤ nA + nB := hbud
      _ = (1 / ZA + 1 / ZB) * (nA * ZA) := by nlinarith [h1, h2]
  exact le_of_mul_le_mul_right this hpos

/-- The three thresholds, as valencies `1/φ`: 8 for CsCl, 48/7 for Th3P4, 6 for NaCl. -/
theorem thresholds : (1 / (8 : ℝ) + 1 / 8) / 2 = 1 / 8 ∧ (1 / (8 : ℝ) + 1 / 6) / 2 = 7 / 48 ∧ (1 / (6 : ℝ) + 1 / 6) / 2 = 1 / 6
    ∧ (1 / 8 : ℝ) < 7 / 48 ∧ (7 / 48 : ℝ) < 1 / 6 := by norm_num

/-- U3. Free sharing at `φ = 7/48`, any cost `m > 0`: Th3P4 (all `24/7` contacts stable) is strictly below NaCl (all 3
contacts stable), below the empty state, and below CsCl for every number `s` of stable CsCl contacts allowed by the
budget bound `s ≤ 1/(2 φ) = 24/7`. -/
theorem free_sharing_th3p4_lowest (m s : ℝ) (hm : 0 < m) (hs : s ≤ 24 / 7) :
    energy (24 / 7) (24 / 7) m < energy 3 3 m ∧ energy (24 / 7) (24 / 7) m < 0 ∧ energy (24 / 7) (24 / 7) m < energy s 4 m := by
  unfold energy
  refine ⟨by norm_num, by norm_num, ?_⟩
  nlinarith [hm, hs]

end UnequalSharing

#print axioms UnequalSharing.equal_sharing_identity
#print axioms UnequalSharing.equal_sharing_never_strictly_lowest
#print axioms UnequalSharing.free_sharing_sufficient
#print axioms UnequalSharing.free_sharing_necessary
#print axioms UnequalSharing.thresholds
#print axioms UnequalSharing.free_sharing_th3p4_lowest
