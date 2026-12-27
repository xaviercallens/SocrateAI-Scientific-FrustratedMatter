import Mathlib.NumberTheory.Divisors
import Mathlib.Tactic

/-!
# Track Q: the coset identity of the charged honeycomb, shell by shell

See `prereg/Q_honeycomb_euler_quarantine.md`. Written with AI assistance (Claude, Anthropic); no tier is set by an AI.

A point `a + b ω` of `ℤ[ω]` (`ω = exp(2πi/3)`, nearest-neighbour distance 1) is the pair `(a, b)`; its squared length is
`Q (a, b) = a² - ab + b²`. The three cosets of `A = (1 - ω) ℤ[ω]` are `a + b ≡ 0, 1, 2 (mod 3)`:
`A` (charge `+1`, contains the origin), `B = 1 + A` (charge `-1`; `A ∪ B` is the honeycomb), and the hexagon centres.

* `coset_identity` (every `n`): `2 c(n) = 3 r(n/3) [3 ∣ n] - r(n)`, where `c(n) = #A_n - #B_n` and `r(n)` counts all of
  `ℤ[ω]` on the shell. This is steps 2-4 of the hand proof: the bijection `x ↦ (1 - ω) x`, the symmetry `x ↦ -x`, and the
  partition into three cosets. It is the coefficient form of `M(s) = 3 (3^(1-s) - 1) Z(s) / 6`, with
  `Z(s) = Σ' |x|^(-2s)` over `ℤ[ω]`.
* NOT formalised: the classical formula `r(n) = 6 Σ_{d ∣ n} χ₋₃(d)` (that is `Z(s) = 6 ζ(s) L(s, χ₋₃)`), tier [L].
  `charged_coefficients_of_r_formula` takes it as an explicit hypothesis; `r_formula_upto` checks it for `1 ≤ n ≤ 30`
  only, by `decide +kernel` (a bounded check), and `charged_coefficients_upto` combines the two on that range.
* `mutant_refused`: the coefficients of the wrong factor `3 (3^(-s) - 1) ζ L` are refused at `n ≤ 3`.
-/

namespace FrustratedMatter.Honeycomb

/-- `Q (a, b) = a² - ab + b² = |a + b ω|²`. -/
def Q (p : ℤ × ℤ) : ℤ := p.1 ^ 2 - p.1 * p.2 + p.2 ^ 2

/-- `i ↦ i - n`, used to enumerate `[-n, n]` (a computable box, so that `decide` can run). -/
def shiftEmb (n : ℕ) : ℕ ↪ ℤ := ⟨fun i => (i : ℤ) - n, fun a b h => by simpa using h⟩

@[simp] lemma shiftEmb_apply (n i : ℕ) : shiftEmb n i = (i : ℤ) - n := rfl

/-- The integers `-n, ..., n`. -/
def side (n : ℕ) : Finset ℤ := (Finset.range (2 * n + 1)).map (shiftEmb n)

/-- The square `[-n, n]²`; it contains every point with `Q = n` (`box_bound`). -/
def box (n : ℕ) : Finset (ℤ × ℤ) := side n ×ˢ side n

/-- The points of `ℤ[ω]` at squared distance `n`. -/
def full (n : ℕ) : Finset (ℤ × ℤ) := (box n).filter (fun p => Q p = n)

/-- The points at squared distance `n` in the coset `a + b ≡ k (mod 3)`. -/
def shell (n : ℕ) (k : ℤ) : Finset (ℤ × ℤ) := (full n).filter (fun p => (p.1 + p.2) % 3 = k)

/-- `r(n) = #{x ∈ ℤ[ω] : |x|² = n}`. -/
def r (n : ℕ) : ℕ := (full n).card

/-- The charged shell count `c(n) = #{x ∈ A : |x|² = n} - #{x ∈ B : |x|² = n}`. -/
def c (n : ℕ) : ℤ := ((shell n 0).card : ℤ) - (shell n 1).card

/-- The character `χ₋₃`. -/
def chi3 (d : ℕ) : ℤ := if d % 3 = 1 then 1 else if d % 3 = 2 then -1 else 0

/-- `R(n) = Σ_{d ∣ n} χ₋₃(d)`, the coefficients of `ζ(s) L(s, χ₋₃)`. -/
def R (n : ℕ) : ℤ := ∑ d ∈ n.divisors, chi3 d

lemma mem_side {n : ℕ} {a : ℤ} : a ∈ side n ↔ -(n : ℤ) ≤ a ∧ a ≤ n := by
  unfold side
  rw [Finset.mem_map]
  constructor
  · rintro ⟨i, hi, rfl⟩
    rw [Finset.mem_range] at hi
    rw [shiftEmb_apply]
    omega
  · rintro ⟨h1, h2⟩
    refine ⟨(a + n).toNat, ?_, ?_⟩
    · rw [Finset.mem_range]; omega
    · rw [shiftEmb_apply]; omega

/-- Every point with `Q = n` lies in `[-n, n]²`, since `4 Q(a, b) = (2a - b)² + 3b² = (2b - a)² + 3a²`. -/
lemma box_bound {n : ℕ} {p : ℤ × ℤ} (h : Q p = n) : p ∈ box n := by
  obtain ⟨a, b⟩ := p
  simp only [Q] at h
  simp only [box, Finset.mem_product, mem_side]
  have hb : 3 * b ^ 2 ≤ 4 * (n : ℤ) := by nlinarith [sq_nonneg (2 * a - b)]
  have ha : 3 * a ^ 2 ≤ 4 * (n : ℤ) := by nlinarith [sq_nonneg (2 * b - a)]
  have hn : (0 : ℤ) ≤ n := by positivity
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩⟩ <;> nlinarith

lemma mem_full {n : ℕ} {p : ℤ × ℤ} : p ∈ full n ↔ Q p = n := by
  unfold full
  rw [Finset.mem_filter]
  exact ⟨fun h => h.2, fun h => ⟨box_bound h, h⟩⟩

lemma mem_shell {n : ℕ} {k : ℤ} {p : ℤ × ℤ} : p ∈ shell n k ↔ Q p = n ∧ (p.1 + p.2) % 3 = k := by
  unfold shell
  rw [Finset.mem_filter, mem_full]

/-- The three cosets partition the shell. -/
lemma r_eq_sum (n : ℕ) : r n = (shell n 0).card + (shell n 1).card + (shell n 2).card := by
  unfold r
  rw [Finset.card_eq_sum_card_fiberwise (f := fun p : ℤ × ℤ => (p.1 + p.2) % 3) (t := {0, 1, 2})]
  · simp [Finset.sum_insert, shell]
    ring
  · intro p _
    simp only [Finset.coe_insert, Finset.coe_singleton, Set.mem_insert_iff, Set.mem_singleton_iff]
    omega

/-- `x ↦ -x` maps `B` onto the hexagon centres and keeps `Q`. -/
lemma card_one_eq_card_two (n : ℕ) : (shell n 1).card = (shell n 2).card := by
  apply Finset.card_nbij' (fun p => -p) (fun p => -p)
  · intro p hp
    simp only [Finset.mem_coe, mem_shell] at hp ⊢
    obtain ⟨a, b⟩ := p
    simp only [Prod.fst_neg, Prod.snd_neg, Q] at hp ⊢
    constructor
    · rw [← hp.1]; ring
    · omega
  · intro p hp
    simp only [Finset.mem_coe, mem_shell] at hp ⊢
    obtain ⟨a, b⟩ := p
    simp only [Prod.fst_neg, Prod.snd_neg, Q] at hp ⊢
    constructor
    · rw [← hp.1]; ring
    · omega
  · intro p _
    simp
  · intro p _
    simp

/-- Multiplication by `1 - ω`: `(a + b ω)(1 - ω) = (a + b) + (2b - a) ω`. -/
def mulOneSubOmega (p : ℤ × ℤ) : ℤ × ℤ := (p.1 + p.2, 2 * p.2 - p.1)

/-- Its inverse on `A`: `b = (u + v) / 3`, `a = u - b`. -/
def divOneSubOmega (p : ℤ × ℤ) : ℤ × ℤ := (p.1 - (p.1 + p.2) / 3, (p.1 + p.2) / 3)

lemma Q_mulOneSubOmega (p : ℤ × ℤ) : Q (mulOneSubOmega p) = 3 * Q p := by
  simp only [Q, mulOneSubOmega]
  ring

/-- `#A_n = r(n/3)` if `3 ∣ n`, and `0` otherwise. -/
lemma card_zero_eq (n : ℕ) : (shell n 0).card = if 3 ∣ n then r (n / 3) else 0 := by
  split_ifs with h
  · obtain ⟨m, rfl⟩ := h
    rw [Nat.mul_div_cancel_left m (by norm_num)]
    symm
    unfold r
    apply Finset.card_nbij' mulOneSubOmega divOneSubOmega
    · intro p hp
      simp only [Finset.mem_coe, mem_full, mem_shell] at hp ⊢
      refine ⟨?_, ?_⟩
      · rw [Q_mulOneSubOmega, hp]; push_cast; ring
      · simp only [mulOneSubOmega]; omega
    · intro p hp
      simp only [Finset.mem_coe, mem_full, mem_shell] at hp ⊢
      have key : mulOneSubOmega (divOneSubOmega p) = p := by
        obtain ⟨u, v⟩ := p
        simp only [mulOneSubOmega, divOneSubOmega] at hp ⊢
        simp only [Prod.mk.injEq]
        omega
      have h3 := Q_mulOneSubOmega (divOneSubOmega p)
      rw [key, hp.1] at h3
      push_cast at h3
      linarith
    · intro p _
      obtain ⟨a, b⟩ := p
      simp only [mulOneSubOmega, divOneSubOmega]
      simp only [Prod.mk.injEq]
      omega
    · intro p hp
      simp only [Finset.mem_coe, mem_shell] at hp
      obtain ⟨u, v⟩ := p
      simp only [mulOneSubOmega, divOneSubOmega] at hp ⊢
      simp only [Prod.mk.injEq]
      omega
  · rw [Finset.card_eq_zero, Finset.eq_empty_iff_forall_notMem]
    intro p hp
    rw [mem_shell] at hp
    apply h
    obtain ⟨a, b⟩ := p
    obtain ⟨hq, hk⟩ := hp
    simp only [Q] at hq
    obtain ⟨t, ht⟩ : ∃ t, b = 3 * t - a := ⟨(a + b) / 3, by simp only at hk; omega⟩
    have hn : (n : ℤ) = 3 * (3 * t ^ 2 - a * (3 * t - a)) := by
      rw [← hq, ht]; ring
    exact Int.natCast_dvd_natCast.mp ⟨3 * t ^ 2 - a * (3 * t - a), by rw [hn]; push_cast; ring⟩

/-- **Coset identity, every `n`**: `2 c(n) = 3 r(n/3) [3 ∣ n] - r(n)`. -/
theorem coset_identity (n : ℕ) :
    2 * c n = 3 * (if 3 ∣ n then (r (n / 3) : ℤ) else 0) - r n := by
  have h1 := r_eq_sum n
  have h2 := card_one_eq_card_two n
  have h3 := card_zero_eq n
  unfold c
  split_ifs at h3 ⊢ <;> omega

/-- Given the classical formula `r(m) = 6 R(m)` for every `m ≥ 1` (tier [L], not formalised here), the charged counts are
the Dirichlet coefficients of `3 (3^(1-s) - 1) ζ(s) L(s, χ₋₃)`. -/
theorem charged_coefficients_of_r_formula (hr : ∀ m, 1 ≤ m → (r m : ℤ) = 6 * R m) (n : ℕ) (hn : 1 ≤ n) :
    c n = 9 * (if 3 ∣ n then R (n / 3) else 0) - 3 * R n := by
  have h := coset_identity n
  have hrn := hr n hn
  split_ifs at h ⊢ with h3
  · have hr3 := hr (n / 3) (by omega)
    omega
  · omega

/-- Bounded check, NOT a proof for all `n`: the classical formula `r(n) = 6 R(n)` for `1 ≤ n ≤ 30`, by kernel evaluation. -/
theorem r_formula_upto : ∀ n ≤ 30, 1 ≤ n → (r n : ℤ) = 6 * R n := by
  decide +kernel

/-- Bounded: the charged counts equal the coefficients of `3 (3^(1-s) - 1) ζ(s) L(s, χ₋₃)` for `1 ≤ n ≤ 30`
(`coset_identity` for every `n`, plus `r_formula_upto` on the range). -/
theorem charged_coefficients_upto (n : ℕ) (hn : 1 ≤ n) (hN : n ≤ 30) :
    c n = 9 * (if 3 ∣ n then R (n / 3) else 0) - 3 * R n := by
  have h := coset_identity n
  have hrn := r_formula_upto n hN hn
  split_ifs at h ⊢ with h3
  · have hr3 := r_formula_upto (n / 3) (by omega) (by omega)
    omega
  · omega

/-- Control (must be refused): the coefficients of the wrong factor `3 (3^(-s) - 1) ζ L` fail at `n = 3`. -/
theorem mutant_refused : ¬ ∀ n ≤ 3, 1 ≤ n → c n = 3 * (if 3 ∣ n then R (n / 3) else 0) - 3 * R n := by
  decide +kernel

/-- Control: the first charged shells, `c(1), ..., c(9) = -3, 0, 6, -3, 0, 0, -6, 0, 6`. -/
theorem first_shells : [c 1, c 2, c 3, c 4, c 5, c 6, c 7, c 8, c 9] = [-3, 0, 6, -3, 0, 0, -6, 0, 6] := by
  decide +kernel

end FrustratedMatter.Honeycomb

#print axioms FrustratedMatter.Honeycomb.coset_identity
#print axioms FrustratedMatter.Honeycomb.charged_coefficients_of_r_formula
#print axioms FrustratedMatter.Honeycomb.r_formula_upto
#print axioms FrustratedMatter.Honeycomb.charged_coefficients_upto
#print axioms FrustratedMatter.Honeycomb.mutant_refused
#print axioms FrustratedMatter.Honeycomb.first_shells
