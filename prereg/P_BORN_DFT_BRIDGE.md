# Preregistration — Phase 3: Formal Lean 4 Bridge `Agora-LeanMaster/DoubleFieldTheory` ↔ `BornCHSH.lean`

- **ID**: `P_BORN_DFT_BRIDGE`
- **Date frozen**: 2026-12-28 (before writing `BornDFTBridge.lean`)
- **Rule compliance**: `AGENTS.md` (preregister first, tiers on every claim, `Producer != Verifier`, `H-TIER`, `taskset -c 2,3 nice -n 10`).
- **Upstream audited source**: `xaviercallens/SocrateAI-Scientific-Agora-LeanMaster`, `DoubleFieldTheory/OddMetricInvariance.lean` (SHA-256 recorded in `AUDIT_DOUBLEFIELDTHEORY_BRIDGE.md`, 0 `sorry`, compiles verbatim under Lean `4.26.0` with axioms `[propext, Quot.sound]`).

## 1. Hypothesis & Theorems to Mechanize (Target: proposed Tier `[A]`)
We define a standalone Lean 4 + Mathlib module `experiments/EPR_born_chsh/lean/BornDFTBridge.lean` importing `BornCHSH` and the verbatim `DoubleFieldTheory/OddMetricInvariance.lean` module, and prove without `sorry`, `admit`, `native_decide`, or custom axioms:
1. **Canonical isometric embedding (`embed_eta`)**: `embed : GenVec2 → BornVec := fun u => ⟨(u.x1, u.x2), (u.p1, u.p2)⟩` satisfies `(eta2 u v : ℝ) = BornCHSH.eta (embed u) (embed v)`.
2. **Factorized T-duality ↔ Born involution (`embed_T1_T2_eq_J`)**: `embed (factorizedT1 (factorizedT2 u)) = BornCHSH.J (embed u)`, and both `factorizedT1` and `factorizedT2` preserve `BornCHSH.H` and `BornCHSH.eta`.
3. **B-field shear ↔ symplectic form shift (`omega_bShear_shift`)**:
   `BornCHSH.omega (embed (bShear b u)) (embed (bShear b v)) = BornCHSH.omega (embed u) (embed v) + 2 * (b : ℝ) * ((u.x1 : ℝ) * (v.x2 : ℝ) - (u.x2 : ℝ) * (v.x1 : ℝ))`,
   while `BornCHSH.eta (embed (bShear b u)) (embed (bShear b v)) = BornCHSH.eta (embed u) (embed v)` (`eta_bShear_invariant`).
4. **Compact $O(2,2;\mathbb{Z}) \cap O(4)$ invariance (`bornCHSH_factorizedT1_invariant`, `bornCHSH_factorizedT2_invariant`)**: `bornCHSHOf` is invariant under simultaneous action of `factorizedT1`, `factorizedT2`, or `J`.
5. **B-field activation of P3 (`bShear_activates_symplectic_floor_P3`)**: An explicit integer `GenVec2` witness (`b = 1`) normalized to `H`-unit `BornVec`s where un-sheared vectors have `omega = 0` (`δ = 0`), while `bShear 1` induces a strictly positive symplectic floor `δ > 0` satisfying all hypotheses of `BornCHSH.born_symplectic_floor_raises_threshold` (`bornWeightedOneThird ≤ 8/3 - δ⁴/6 < 8/3`).

## 2. Negative Controls & Kill Criterion
- **Negative control 1 (`omega_bShear_zero_eq`)**: When `b = 0` (no B-field), `omega` is strictly unchanged.
- **Negative control 2 (`symmetric_bShift_breaks_born_eta`)**: The symmetric shift `p1 ↦ p1 + x2, p2 ↦ p2 + x1` breaks `BornCHSH.eta` invariance (mirroring `OddMetricInvariance.symmetric_bShift_violates_eta2`).
- **Mutation gate (kill criterion)**: ≥ 5 targeted false mutants (wrong factor `2*b → b`, wrong sign on `omega_bShear_shift`, claiming `bShear` preserves `H`, claiming `bShear` preserves `omega`, claiming `b = 0` gives `δ > 0`) must be 100% killed (`rc != 0`) by `lake env lean`.
- **Axiom gate**: `#print axioms` must contain only subsets of `{propext, Classical.choice, Quot.sound}`.
- **Epistemic boundary**: Certifies finite-dimensional algebraic bridge only; does not claim a physical string-theory derivation of Bell correlations (Tier `[C]` modeling hypothesis).
- **Budget**: ≤ 20 min CPU (`taskset -c 2,3 nice -n 10`), zero GPU.
