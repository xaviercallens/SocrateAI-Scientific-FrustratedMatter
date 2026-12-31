/-
Series-resistance criterion for a frustrated weighted cycle, both directions, any length.

Setting (gauge where exactly one bond of the cycle is violated):
vertices 0, 1, …, n; satisfied bonds (j, j+1) of weight w j > 0 for j < n;
the violated bond (n, 0) of weight a.  The dual certificate of the Max-Cut / Ising SDP is
the signed Laplacian whose quadratic form on potentials φ is
  Q φ = Σ_{j<n} w j (φ (j+1) - φ j)^2 - a (φ n - φ 0)^2 .
The certificate is positive semidefinite iff a · Σ_{j<n} 1 / w j ≤ 1,
i.e. iff the violated weight times the series resistance of the rest is at most 1.

This statement is known in the literature (Hong, Lee, Wei 2021, Theorem 2: weighted cycles);
the file formalises it, it does not claim it.
-/
import Mathlib

open Finset

namespace Convergence

/-- Core inequality, stated on the bond differences `d j`. -/
theorem series_criterion (n : ℕ) (w : ℕ → ℝ) (hw : ∀ j < n, 0 < w j) (a : ℝ) (ha : 0 ≤ a) :
    (∀ d : ℕ → ℝ, a * (∑ j ∈ range n, d j) ^ 2 ≤ ∑ j ∈ range n, w j * d j ^ 2) ↔
      a * ∑ j ∈ range n, 1 / w j ≤ 1 := by
  have hpos : ∀ j ∈ range n, 0 < 1 / w j := fun j hj => one_div_pos.mpr (hw j (mem_range.mp hj))
  constructor
  · intro h
    -- witness: the current through the series network, d j = 1 / w j
    have hS : ∑ j ∈ range n, w j * (1 / w j) ^ 2 = ∑ j ∈ range n, 1 / w j := by
      refine sum_congr rfl fun j hj => ?_
      have := (hw j (mem_range.mp hj)).ne'
      field_simp
    have h1 := h (fun j => 1 / w j)
    rw [hS] at h1
    rcases (sum_nonneg fun j hj => (hpos j hj).le : 0 ≤ ∑ j ∈ range n, 1 / w j).lt_or_eq with hS0 | hS0
    · -- a S^2 ≤ S with S > 0 gives a S ≤ 1
      have : a * (∑ j ∈ range n, 1 / w j) * (∑ j ∈ range n, 1 / w j)
          ≤ 1 * ∑ j ∈ range n, 1 / w j := by nlinarith
      exact le_of_mul_le_mul_right this hS0
    · rw [← hS0]; simp
  · intro hcrit d
    rcases n.eq_zero_or_pos with hn | hn
    · subst hn; simp
    have hSpos : 0 < ∑ j ∈ range n, 1 / w j :=
      sum_pos hpos ⟨0, mem_range.mpr hn⟩
    -- Sedrakyan / Cauchy–Schwarz: (Σ d)^2 / Σ (1/w) ≤ Σ d^2 / (1/w) = Σ w d^2
    have hT := sq_sum_div_le_sum_sq_div (range n) d hpos
    have hR : ∑ j ∈ range n, d j ^ 2 / (1 / w j) = ∑ j ∈ range n, w j * d j ^ 2 := by
      refine sum_congr rfl fun j hj => ?_
      have := (hw j (mem_range.mp hj)).ne'
      field_simp
    rw [hR, div_le_iff₀ hSpos] at hT
    have hQ : 0 ≤ ∑ j ∈ range n, w j * d j ^ 2 :=
      sum_nonneg fun j hj => mul_nonneg (hw j (mem_range.mp hj)).le (sq_nonneg _)
    calc a * (∑ j ∈ range n, d j) ^ 2
        ≤ a * ((∑ j ∈ range n, w j * d j ^ 2) * ∑ j ∈ range n, 1 / w j) :=
          mul_le_mul_of_nonneg_left hT ha
      _ = (∑ j ∈ range n, w j * d j ^ 2) * (a * ∑ j ∈ range n, 1 / w j) := by ring
      _ ≤ (∑ j ∈ range n, w j * d j ^ 2) * 1 := mul_le_mul_of_nonneg_left hcrit hQ
      _ = ∑ j ∈ range n, w j * d j ^ 2 := mul_one _

/-- Quadratic form of the cycle certificate on vertex potentials. -/
noncomputable def cycleForm (n : ℕ) (w : ℕ → ℝ) (a : ℝ) (φ : ℕ → ℝ) : ℝ :=
  ∑ j ∈ range n, w j * (φ (j + 1) - φ j) ^ 2 - a * (φ n - φ 0) ^ 2

/-- The certificate of a frustrated cycle is PSD iff the series-resistance criterion holds. -/
theorem cycle_certificate_psd_iff (n : ℕ) (w : ℕ → ℝ) (hw : ∀ j < n, 0 < w j)
    (a : ℝ) (ha : 0 ≤ a) :
    (∀ φ : ℕ → ℝ, 0 ≤ cycleForm n w a φ) ↔ a * ∑ j ∈ range n, 1 / w j ≤ 1 := by
  rw [← series_criterion n w hw a ha]
  constructor
  · intro h d
    -- potentials φ k = Σ_{j<k} d j have bond differences d j and closing difference Σ d
    have h1 := h (fun k => ∑ j ∈ range k, d j)
    simp only [cycleForm, sum_range_succ_sub_sum, range_zero, sum_empty, sub_zero] at h1
    linarith
  · intro h φ
    have h1 := h (fun j => φ (j + 1) - φ j)
    simp only [sum_range_sub (fun k => φ k)] at h1
    simp only [cycleForm]
    linarith

/-- Equal weights: the certificate of every frustrated cycle with at least three bonds fails.
This is the cycle-level content of the WP5 H2 prediction; it is not H2 itself. -/
theorem equal_weights_not_psd (n : ℕ) (hn : 2 ≤ n) (c : ℝ) (hc : 0 < c) :
    ¬ ∀ φ : ℕ → ℝ, 0 ≤ cycleForm n (fun _ => c) c φ := by
  rw [cycle_certificate_psd_iff n (fun _ => c) (fun _ _ => hc) c hc.le]
  simp only [sum_const, card_range, nsmul_eq_mul]
  have : c * (n * (1 / c)) = n := by field_simp
  rw [this]
  have : (2 : ℝ) ≤ n := by exact_mod_cast hn
  linarith

end Convergence
