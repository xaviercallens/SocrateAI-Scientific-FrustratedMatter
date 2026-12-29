# Preregistration — Phase 4: Lean 4 Mechanization of P1 & P2 (`Φ ∈ (0, π)`) in `BornCHSH_Phi.lean`

- **ID**: `P_BORN_PHI_P1_P2`
- **Date frozen**: 2026-12-28 (before writing `BornCHSH_Phi.lean`)
- **Rule compliance**: `AGENTS.md` (preregister first, tiers on every claim, `Producer != Verifier`, `H-TIER`, `taskset -c 2,3 nice -n 10`).
- **Upstream preregistration**: Extends `prereg/EPR_BORN_OMEGA.md` (frozen 27 Dec 2026), upgrading the analytical paper proofs `[C]` of P1 (falsification: no threshold for `Φ ∈ (0, π)`) and P2 (dimensional collapse `S_w^B(Φ) = S_w^{U1}(Φ)`) to proposed Tier `[A]` Lean 4 kernel proofs.

## 1. Exact Mathematical Functional & Theorems to Mechanize
For positive weights `w1 w2 w3 w4 : ℝ` (`> 0`), holonomy `Φ : ℝ`, and `H`-unit vectors `u0 u1 v0 v1 : BornVec`:
- Define `rotPhi (Φ : ℝ) (w : BornVec) : BornVec` implementing `e^{iΦ}` on `ℝ² × ℝ² ≅ ℂ²`:
  `⟨(cos Φ * w.x.1 - sin Φ * w.xt.1, cos Φ * w.x.2 - sin Φ * w.xt.2), (sin Φ * w.x.1 + cos Φ * w.xt.1, sin Φ * w.x.2 + cos Φ * w.xt.2)⟩`.
- Verify `H (u) (rotPhi Φ w) = cos Φ * H u w - sin Φ * omega u w = Re(e^{iΦ} h(u, w))` and `rotPhi_isometry : H (rotPhi Φ w) (rotPhi Φ w) = H w w`.
- Define the Born holonomy functional:
  `bornPhi w1 w2 w3 w4 Φ u0 u1 v0 v1 := w1 * eta u0 v0 + w2 * eta u0 v1 + w3 * eta u1 v0 + w4 * H u1 (rotPhi Φ (J v1))`.
- Define classical real-sign functional `classicalPhi w1 w2 w3 w4 Φ (a0 a1 b0 b1 : Bool)`.
- Define the `U(1)` (`d = 1`) sector predicate `isU1 (u : BornVec) : Prop := u.x.2 = 0 ∧ u.xt.2 = 0`.

### Headline Theorems (0 `sorry`, standard axioms only)
1. **P1 (`born_phi_beats_every_classical_sign` & `born_phi_strict_advantage_open_interval`)**:
   For EVERY `Φ ∈ (0, π)` (i.e. `0 < Real.sin Φ`) and ALL `w1, w2, w3, w4 > 0`, there exist `H`-unit `U(1)` vectors `u0, u1, v0, v1 : BornVec` such that for ALL 16 classical sign assignments `(a0, a1, b0, b1 : Bool)`:
   `classicalPhi w1 w2 w3 w4 Φ a0 a1 b0 b1 < bornPhi w1 w2 w3 w4 Φ u0 u1 v0 v1`.
   *(Proves P1 globally on `(0, π)`: the `1/3` threshold is strictly singular at `Φ = π` where `sin π = 0`.)*
2. **P2 (`born_phi_dimensional_collapse`)**:
   For EVERY `Φ` with `0 ≤ Real.sin Φ` (in particular all `Φ ∈ [0, π]`), ALL `w1, w2, w3, w4 > 0`, and ANY `H`-unit 4D `BornVec` quadruple `(u0, u1, v0, v1)`, there exists an `H`-unit `U(1)` quadruple `(u0', u1', v0', v1')` (`isU1` for all four) such that:
   `bornPhi w1 w2 w3 w4 Φ u0 u1 v0 v1 ≤ bornPhi w1 w2 w3 w4 Φ u0' u1' v0' v1'`.
   *(Proves `S_w^B(Φ) = S_w^{U1}(Φ)` with zero gap, certifying exact dimensional collapse from `ℂ²` to `S¹`.)*

## 2. Negative Controls & Kill Criterion
- **Negative control N1 (`born_phi_zero_eq_sum`)**: At `Φ = 0`, `bornPhi ≤ w1 + w2 + w3 + w4`, attained by classical all-`+1` signs (zero advantage).
- **Negative control N2 (`born_phi_pi_eq_bornWeighted`)**: At `Φ = π`, `bornPhi w1 w2 w3 w4 π` reduces identically to `BornCHSH.bornWeighted w1 w2 w3 w4` (recovering the exact `1/3` threshold).
- **Negative control N3 (`born_phi_tree_w4_zero`)**: When `w4 = 0`, `bornPhi ≤ w1 + w2 + w3`, attained classically for all `Φ`.
- **Mutation gate (kill criterion)**: ≥ 5 targeted false mutants (claiming P1 holds at `Φ = 0`, claiming P1 holds at `Φ = π` with `w = (1,1,1,1/3)`, dropping `0 < w4`, dropping `0 ≤ sin Φ` in P2, flipping sign of `sin Φ` in `rotPhi`) must be 100% killed (`rc != 0`) by `lake env lean`.
- **Axiom gate**: `#print axioms` strictly within `{propext, Classical.choice, Quot.sound}`.
- **Budget**: ≤ 25 min CPU (`taskset -c 2,3 nice -n 10`), zero GPU.
