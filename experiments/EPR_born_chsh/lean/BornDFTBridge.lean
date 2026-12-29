import BornCHSH
import OddMetricInvariance

/-!
# Phase 3: Formal Lean 4 Bridge `Agora-LeanMaster/DoubleFieldTheory` ↔ `BornCHSH`

Preregistration: `prereg/P_BORN_DFT_BRIDGE.md` (28 Dec 2026).
Upstream audited source: `xaviercallens/SocrateAI-Scientific-Agora-LeanMaster`,
`DoubleFieldTheory/OddMetricInvariance.lean` (SHA-256 `cb8f9417db7544a64dbdac1d5ecd1bf34eabc78626c6b64097d0fe18eac32d0c`,
0 `sorry`, compiles verbatim under Lean `4.26.0` with `[propext, Quot.sound]`).

Certifies:
1. Canonical isometric embedding `embed : GenVec2 → BornVec` preserving `η` (`embed_eta`).
2. Identification of the factorized T-duality product `T1 ∘ T2` with `BornCHSH.J` (`embed_T1_T2_eq_J`)
   and invariance of `BornCHSH.H`, `BornCHSH.eta`, and `bornCHSHOf` under `T1`, `T2`, and `J`.
3. Exact symplectic shift under discrete `O(2,2;ℤ)` B-field shear (`omega_bShear_shift`),
   while `η` remains strictly invariant (`eta_bShear_invariant`).
4. Explicit integer `GenVec2` witness (`b = 1`, exact rational norm `3`) where `b = 0` has zero
   symplectic pairing (`ω = 0`), while `bShear 1` induces a symplectic floor `δ = 2/3 > 0`
   activating `BornCHSH.born_symplectic_floor_raises_threshold` (`S_(1,1,1,1/3) ≤ 8/3 - (2/3)^4/6`).
5. Negative controls: `omega_bShear_zero_eq` and `symmetric_bShift_breaks_born_eta`.
-/

namespace BornDFTBridge

open BornCHSH
open DoubleFieldTheory.OddMetricInvariance

/-- Canonical isometric embedding of integer `O(2,2;ℤ)` generalized vectors into `BornVec`. -/
def embed (u : GenVec2) : BornVec :=
  ⟨((u.x1 : ℝ), (u.x2 : ℝ)), ((u.p1 : ℝ), (u.p2 : ℝ))⟩

/-- `embed` preserves the neutral `O(2,2)` bilinear pairing `η` identically. -/
theorem embed_eta (u v : GenVec2) :
    (eta2 u v : ℝ) = BornCHSH.eta (embed u) (embed v) := by
  simp only [eta2, BornCHSH.eta, embed, dot2]
  push_cast
  ring

/-- The product of the two factorized T-duality reflections `T1 ∘ T2` coincides with `BornCHSH.J`. -/
theorem embed_T1_T2_eq_J (u : GenVec2) :
    embed (factorizedT1 (factorizedT2 u)) = BornCHSH.J (embed u) := rfl

/-- Factorized T-duality `T1` preserves the positive-definite generalized metric `H`. -/
theorem H_factorizedT1_invariant (u v : GenVec2) :
    BornCHSH.H (embed (factorizedT1 u)) (embed (factorizedT1 v)) =
      BornCHSH.H (embed u) (embed v) := by
  simp only [BornCHSH.H, embed, factorizedT1, dot2]
  ring

/-- Factorized T-duality `T2` preserves the positive-definite generalized metric `H`. -/
theorem H_factorizedT2_invariant (u v : GenVec2) :
    BornCHSH.H (embed (factorizedT2 u)) (embed (factorizedT2 v)) =
      BornCHSH.H (embed u) (embed v) := by
  simp only [BornCHSH.H, embed, factorizedT2, dot2]
  ring

/-- Factorized T-duality `T1` preserves `BornCHSH.eta` (lifted from `eta2_factorizedT1_invariant`). -/
theorem eta_factorizedT1_invariant (u v : GenVec2) :
    BornCHSH.eta (embed (factorizedT1 u)) (embed (factorizedT1 v)) =
      BornCHSH.eta (embed u) (embed v) := by
  rw [← embed_eta, ← embed_eta, eta2_factorizedT1_invariant]

/-- Factorized T-duality `T2` preserves `BornCHSH.eta` (lifted from `eta2_factorizedT2_invariant`). -/
theorem eta_factorizedT2_invariant (u v : GenVec2) :
    BornCHSH.eta (embed (factorizedT2 u)) (embed (factorizedT2 v)) =
      BornCHSH.eta (embed u) (embed v) := by
  rw [← embed_eta, ← embed_eta, eta2_factorizedT2_invariant]

/-- Compact `O(2,2;ℤ) ∩ O(4)` invariance: `bornCHSHOf` is invariant under `T1`, `T2`, and `J`. -/
theorem bornCHSH_factorizedT1_invariant (u0 u1 v0 v1 : GenVec2) :
    bornCHSHOf (embed (factorizedT1 u0)) (embed (factorizedT1 u1))
               (embed (factorizedT1 v0)) (embed (factorizedT1 v1)) =
      bornCHSHOf (embed u0) (embed u1) (embed v0) (embed v1) := by
  simp only [bornCHSHOf, eta_factorizedT1_invariant]

theorem bornCHSH_factorizedT2_invariant (u0 u1 v0 v1 : GenVec2) :
    bornCHSHOf (embed (factorizedT2 u0)) (embed (factorizedT2 u1))
               (embed (factorizedT2 v0)) (embed (factorizedT2 v1)) =
      bornCHSHOf (embed u0) (embed u1) (embed v0) (embed v1) := by
  simp only [bornCHSHOf, eta_factorizedT2_invariant]

theorem bornCHSH_J_invariant (u0 u1 v0 v1 : BornVec) :
    bornCHSHOf (BornCHSH.J u0) (BornCHSH.J u1) (BornCHSH.J v0) (BornCHSH.J v1) =
      bornCHSHOf u0 u1 v0 v1 := by
  simp only [bornCHSHOf, eta_J_invariant]

/-- Discrete B-field shear preserves `BornCHSH.eta` identically. -/
theorem eta_bShear_invariant (b : Int) (u v : GenVec2) :
    BornCHSH.eta (embed (bShear b u)) (embed (bShear b v)) =
      BornCHSH.eta (embed u) (embed v) := by
  rw [← embed_eta, ← embed_eta, eta2_bShear_invariant]

/-- Core bridge identity: discrete `O(2,2;ℤ)` B-field shear shifts `BornCHSH.omega`
    by `2 * b * (u.x1 * v.x2 - u.x2 * v.x1)` while leaving `η` invariant. -/
theorem omega_bShear_shift (b : Int) (u v : GenVec2) :
    BornCHSH.omega (embed (bShear b u)) (embed (bShear b v)) =
      BornCHSH.omega (embed u) (embed v) +
        2 * (b : ℝ) * ((u.x1 : ℝ) * (v.x2 : ℝ) - (u.x2 : ℝ) * (v.x1 : ℝ)) := by
  simp only [BornCHSH.omega, embed, bShear, dot2]
  push_cast
  ring

/-- Negative control 1: with `b = 0` (vanishing B-field), `omega` is unchanged. -/
theorem omega_bShear_zero_eq (u v : GenVec2) :
    BornCHSH.omega (embed (bShear 0 u)) (embed (bShear 0 v)) =
      BornCHSH.omega (embed u) (embed v) := by
  rw [omega_bShear_shift]
  simp

/-- Negative control 2: a symmetric (non-antisymmetric) B-shift violates `BornCHSH.eta`. -/
theorem symmetric_bShift_breaks_born_eta :
    ¬ (∀ u v : GenVec2,
        let f : GenVec2 → GenVec2 := fun w => ⟨w.x1, w.x2, w.p1 + w.x2, w.p2 + w.x1⟩
        BornCHSH.eta (embed (f u)) (embed (f v)) = BornCHSH.eta (embed u) (embed v)) := by
  intro h
  have h0 := h ⟨1, 0, 0, 0⟩ ⟨0, 1, 0, 0⟩
  simp [BornCHSH.eta, embed, dot2] at h0

/-!
## B-Field Shear Activation of P3 (`born_symplectic_floor_raises_threshold`)

Integer `GenVec2` witness with exact rational norm `3` after `bShear 1`:
- `g_u0 = ⟨0, 0, 1, 0⟩`, `g_u1 = ⟨0, 0, 0, 1⟩` (already `H`-unit).
- `g_v0 = ⟨0, 2, 0, 1⟩`, `g_v1 = ⟨0, -2, 0, 1⟩`.
- At `b = 0`: `omega (embed g_u0) (J (embed g_v0)) = 0` and `omega (embed g_u0) (J (embed g_v1)) = 0`.
- At `b = 1`: `bShear 1 g_v0 = ⟨0, 2, 2, 1⟩` and `bShear 1 g_v1 = ⟨0, -2, -2, 1⟩` both have
  `H`-norm² `= 9 = 3²`; after normalizing by `1/3`, both satisfy `|ω(u0, J v_j')| = 2/3 > 0`,
  activating P3 with `S_(1,1,1,1/3) ≤ 8/3 - (2/3)^4 / 6 < 8/3`.
-/

def g_u0 : GenVec2 := ⟨0, 0, 1, 0⟩
def g_u1 : GenVec2 := ⟨0, 0, 0, 1⟩
def g_v0 : GenVec2 := ⟨0, 2, 0, 1⟩
def g_v1 : GenVec2 := ⟨0, -2, 0, 1⟩

/-- Before B-field shear (`b = 0`), both symplectic pairings vanish identically (`δ = 0`). -/
theorem unsheared_omega_zero :
    BornCHSH.omega (embed g_u0) (BornCHSH.J (embed g_v0)) = 0 ∧
    BornCHSH.omega (embed g_u0) (BornCHSH.J (embed g_v1)) = 0 := by
  simp [BornCHSH.omega, BornCHSH.J, embed, g_u0, g_v0, g_v1, dot2]

/-- Applying `bShear 1` and normalizing by `1/3` produces `H`-unit `BornVec`s with symplectic floor
    `δ = 2/3 > 0` satisfying `BornCHSH.born_symplectic_floor_raises_threshold`. -/
theorem bShear_activates_symplectic_floor_P3 :
    let u0 := embed g_u0
    let u1 := embed g_u1
    let v0 := smul (1 / 3 : ℝ) (embed (bShear 1 g_v0))
    let v1 := smul (1 / 3 : ℝ) (embed (bShear 1 g_v1))
    let δ : ℝ := 2 / 3
    0 < δ ∧
    H u0 u0 = 1 ∧ H u1 u1 = 1 ∧ H v0 v0 = 1 ∧ H v1 v1 = 1 ∧
    δ ^ 2 ≤ (BornCHSH.omega u0 (BornCHSH.J v0)) ^ 2 ∧
    δ ^ 2 ≤ (BornCHSH.omega u0 (BornCHSH.J v1)) ^ 2 ∧
    bornWeightedOneThird u0 u1 v0 v1 ≤ (8 / 3 : ℝ) - δ ^ 4 / 6 ∧
    bornWeightedOneThird u0 u1 v0 v1 < (8 / 3 : ℝ) := by
  intro u0 u1 v0 v1 δ
  have hδpos : (0 : ℝ) < δ := by norm_num [δ]
  have hu0 : H u0 u0 = 1 := by simp [u0, H, embed, g_u0, dot2]
  have hu1 : H u1 u1 = 1 := by simp [u1, H, embed, g_u1, dot2]
  have hv0 : H v0 v0 = 1 := by
    simp [v0, smul, H, embed, bShear, g_v0, dot2]; norm_num
  have hv1 : H v1 v1 = 1 := by
    simp [v1, smul, H, embed, bShear, g_v1, dot2]; norm_num
  have hδle : δ ^ 2 ≤ 1 := by norm_num [δ]
  have hf0 : δ ^ 2 ≤ (BornCHSH.omega u0 (BornCHSH.J v0)) ^ 2 := by
    simp [δ, u0, v0, smul, BornCHSH.omega, BornCHSH.J, embed, bShear, g_u0, g_v0, dot2]
    norm_num
  have hf1 : δ ^ 2 ≤ (BornCHSH.omega u0 (BornCHSH.J v1)) ^ 2 := by
    simp [δ, u0, v1, smul, BornCHSH.omega, BornCHSH.J, embed, bShear, g_u0, g_v1, dot2]
    norm_num
  have hbound : bornWeightedOneThird u0 u1 v0 v1 ≤ (8 / 3 : ℝ) - δ ^ 4 / 6 :=
    born_symplectic_floor_raises_threshold u0 u1 v0 v1 δ hu0 hu1 hv0 hv1 hδle hf0 hf1
  have hstrict : bornWeightedOneThird u0 u1 v0 v1 < (8 / 3 : ℝ) := by
    have h4 : (0 : ℝ) < δ ^ 4 / 6 := by positivity
    linarith
  exact ⟨hδpos, hu0, hu1, hv0, hv1, hf0, hf1, hbound, hstrict⟩

end BornDFTBridge

#print axioms BornDFTBridge.embed_eta
#print axioms BornDFTBridge.embed_T1_T2_eq_J
#print axioms BornDFTBridge.H_factorizedT1_invariant
#print axioms BornDFTBridge.H_factorizedT2_invariant
#print axioms BornDFTBridge.eta_factorizedT1_invariant
#print axioms BornDFTBridge.eta_factorizedT2_invariant
#print axioms BornDFTBridge.bornCHSH_factorizedT1_invariant
#print axioms BornDFTBridge.bornCHSH_factorizedT2_invariant
#print axioms BornDFTBridge.bornCHSH_J_invariant
#print axioms BornDFTBridge.eta_bShear_invariant
#print axioms BornDFTBridge.omega_bShear_shift
#print axioms BornDFTBridge.omega_bShear_zero_eq
#print axioms BornDFTBridge.symmetric_bShift_breaks_born_eta
#print axioms BornDFTBridge.unsheared_omega_zero
#print axioms BornDFTBridge.bShear_activates_symplectic_floor_P3
