/-!
# Exact O(2,2;Z) Metric Invariance for Discrete B-Field Shears & Factorized T-Duality

Mathlib-free Tier-A core module (`v4.34.0-rc2`, zero `sorry`, standard axioms only)
for `DoubleFieldTheory` in `SocrateAI-Scientific-Agora-LeanMaster`, aligned with
`docs/RIGOR_ROADMAP.md` §1 (statement-adequacy + kernel-verified non-tautological proofs).

Represents generalized tangent-plus-cotangent vectors `V = (x1, x2, p1, p2) : Int × Int × Int × Int`
with canonical `O(2,2;Z)` inner product `η(u, v) = u.x1*v.p1 + u.x2*v.p2 + u.p1*v.x1 + u.p2*v.x2`.
-/

namespace DoubleFieldTheory.OddMetricInvariance

/-- Generalized `O(2,2;Z)` vector with 2 winding coordinates `(x1, x2)` and 2 momentum coordinates `(p1, p2)`. -/
structure GenVec2 where
  x1 : Int
  x2 : Int
  p1 : Int
  p2 : Int
  deriving DecidableEq, Repr

/-- Canonical `O(2,2;Z)` symmetric bilinear pairing `η(u, v)`. -/
def eta2 (u v : GenVec2) : Int :=
  u.x1 * v.p1 + u.x2 * v.p2 + u.p1 * v.x1 + u.p2 * v.x2

/-- Factorized T-duality reflection along torus circle 1: `(x1, x2, p1, p2) ↦ (p1, x2, x1, p2)`. -/
def factorizedT1 (u : GenVec2) : GenVec2 :=
  ⟨u.p1, u.x2, u.x1, u.p2⟩

/-- Factorized T-duality reflection along torus circle 2: `(x1, x2, p1, p2) ↦ (x1, p2, p1, x2)`. -/
def factorizedT2 (u : GenVec2) : GenVec2 :=
  ⟨u.x1, u.p2, u.p1, u.x2⟩

/-- Antisymmetric integer B-field shear parameterized by `b : Int`:
    `p1 ↦ p1 + b * x2`, `p2 ↦ p2 - b * x1`, leaving `(x1, x2)` fixed. -/
def bShear (b : Int) (u : GenVec2) : GenVec2 :=
  ⟨u.x1, u.x2, u.p1 + b * u.x2, u.p2 - b * u.x1⟩

/-- Symmetry of the `O(2,2;Z)` pairing. -/
theorem eta2_symm (u v : GenVec2) : eta2 u v = eta2 v u := by
  cases u with
  | mk ux1 ux2 up1 up2 =>
    cases v with
    | mk vx1 vx2 vp1 vp2 =>
      simp only [eta2]
      rw [Int.mul_comm ux1 vp1, Int.mul_comm ux2 vp2, Int.mul_comm up1 vx1, Int.mul_comm up2 vx2]
      omega

/-- Factorized T-duality along cycle 1 is an involution preserving `η`. -/
theorem factorizedT1_involutive (u : GenVec2) : factorizedT1 (factorizedT1 u) = u := by
  cases u; rfl

/-- The `O(2,2;Z)` pairing `eta2` is preserved by factorized T-duality along torus circle 1. -/
theorem eta2_factorizedT1_invariant (u v : GenVec2) :
    eta2 (factorizedT1 u) (factorizedT1 v) = eta2 u v := by
  cases u; cases v
  simp only [factorizedT1, eta2]
  omega

/-- Factorized T-duality along cycle 2 is an involution preserving `η`. -/
theorem factorizedT2_involutive (u : GenVec2) : factorizedT2 (factorizedT2 u) = u := by
  cases u; rfl

/-- The `O(2,2;Z)` pairing `eta2` is preserved by factorized T-duality along torus circle 2. -/
theorem eta2_factorizedT2_invariant (u v : GenVec2) :
    eta2 (factorizedT2 u) (factorizedT2 v) = eta2 u v := by
  cases u; cases v
  simp only [factorizedT2, eta2]
  omega

/-- `T1` and `T2` commute, generating the `Z_2 × Z_2` factorized T-duality subgroup. -/
theorem factorizedT1_T2_comm (u : GenVec2) :
    factorizedT1 (factorizedT2 u) = factorizedT2 (factorizedT1 u) := by
  cases u; rfl

/-- Antisymmetric integer B-field shear preserves `O(2,2;Z)` pairing `η(B_b u, B_b v) = η(u, v)` identically! -/
theorem eta2_bShear_invariant (b : Int) (u v : GenVec2) :
    eta2 (bShear b u) (bShear b v) = eta2 u v := by
  cases u with
  | mk ux1 ux2 up1 up2 =>
    cases v with
    | mk vx1 vx2 vp1 vp2 =>
      simp only [bShear, eta2, Int.mul_add, Int.add_mul, Int.mul_sub, Int.sub_mul]
      have h1 : ux1 * (b * vx2) = b * (ux1 * vx2) := by rw [← Int.mul_assoc, Int.mul_comm ux1 b, Int.mul_assoc]
      have h2 : ux2 * (b * vx1) = b * (ux2 * vx1) := by rw [← Int.mul_assoc, Int.mul_comm ux2 b, Int.mul_assoc]
      have h3 : (b * ux2) * vx1 = b * (ux2 * vx1) := Int.mul_assoc b ux2 vx1
      have h4 : (b * ux1) * vx2 = b * (ux1 * vx2) := Int.mul_assoc b ux1 vx2
      rw [h1, h2, h3, h4]
      omega

/-- Group composition law for B-field shears: `B_{b1} ∘ B_{b2} = B_{b1 + b2}`. -/
theorem bShear_comp (b1 b2 : Int) (u : GenVec2) :
    bShear b1 (bShear b2 u) = bShear (b1 + b2) u := by
  cases u with
  | mk ux1 ux2 up1 up2 =>
    simp [bShear, Int.add_mul]
    exact ⟨by omega, by omega⟩

/-- Negative control: a SYMMETRIC (non-antisymmetric) B-shift `p1 ↦ p1 + x2, p2 ↦ p2 + x1`
    violates `O(2,2;Z)` invariance! -/
theorem symmetric_bShift_violates_eta2 :
    ¬ (∀ u v : GenVec2,
        let f : GenVec2 → GenVec2 := fun w => ⟨w.x1, w.x2, w.p1 + w.x2, w.p2 + w.x1⟩
        eta2 (f u) (f v) = eta2 u v) := by
  intro h
  have h0 := h ⟨1, 0, 0, 0⟩ ⟨0, 1, 0, 0⟩
  simp [eta2] at h0

#print axioms factorizedT1_involutive
#print axioms eta2_factorizedT1_invariant
#print axioms eta2_factorizedT2_invariant
#print axioms factorizedT1_T2_comm
#print axioms eta2_bShear_invariant
#print axioms bShear_comp
#print axioms symmetric_bShift_violates_eta2

end DoubleFieldTheory.OddMetricInvariance
