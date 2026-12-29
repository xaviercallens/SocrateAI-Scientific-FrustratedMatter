# Preregistration — Phase 8: Para-Quaternionic Born Triple, Symplectic TLM Boundary & Asymmetric CHSH (`BornTLM.lean`)

- **ID**: `P_BORN_TLM_ASYMMETRIC`
- **Date frozen**: 2026-12-28 (before writing `BornTLM.lean`)
- **Rule compliance**: `AGENTS.md` (preregister first, tiers on every claim, `Producer != Verifier`, `H-TIER`, `H-GCP`, no novelty claimed where prior art exists in `docs/LITERATURE_2026-12-28_born_chsh_epr.md`, `taskset -c 2,3 nice -n 10`).
- **Literature anchor**: Grounded directly in the updated literature review (`docs/LITERATURE_2026-12-28_born_chsh_epr.md`):
  - **Prior art (no novelty claimed)**:
    1. Para-quaternionic Born triple `(I, J, K)` (`I² = -1, J² = K² = +1`, pairwise anti-commuting): Freidel–Leigh–Minic (Phys. Lett. B 730, 302, 2014; arXiv:1307.7080).
    2. Real Tsirelson–Landau–Masanes (TLM) quantum correlation boundary in `(2,2,2)`: Tsirelson (1987), Landau (1987, 1988), Masanes (quant-ph/0309137, 2003); PRA 109, 022408 (2024).
    3. Asymmetric CHSH Tsirelson bound `|β(E00 + E01) + E10 - E11| ≤ 2√(1 + β²)`: Woodhead–Acín–Pironio (*Quantum* 5, 443, 2021); Sekatski et al. (*Quantum* 5, 444, 2021); Wooltorton–Brown–Colbeck (PRL 132, 210802, 2024).
  - **Specific contribution of this phase**:
    1. Self-contained Lean 4 + Mathlib (`<= 350` lines, coach-compliant) formalization uniting the Freidel–Leigh–Minic `(I, J, K)` triple, the TLM correlation boundary, and the Woodhead–Acín–Pironio asymmetric CHSH bound in `BornVec`.
    2. **Born–Hermitian / Symplectic TLM boundary (`born_TLM_hermitian_bound`)**: projecting `Jv0, Jv1` orthogonal to the complex line `span{u_i, I u_i}` yields the exact global symplectic tightening
       `|(c00*c01 + ω00*ω01) - (c10*c11 + ω10*ω11)| ≤ √((1 - c00² - ω00²)(1 - c01² - ω01²)) + √((1 - c10² - ω10²)(1 - c11² - ω11²))`,
       which reduces identically to real TLM on Lagrangian slices (`ω = 0`) and globally contracts the correlation boundary under a nonzero symplectic form `ω`.

## 1. Formal Targets (`experiments/EPR_born_chsh/lean/BornTLM.lean`, proposed Tier `[A]`)
1. **Para-quaternionic Born triple**: `I_born`, `K_born`, with `I_born_sq`, `K_born_sq`, `I_J_anticomm`, `K_J_anticomm`, `K_I_anticomm`, `H_I_born_eq_omega`, `H_self_I_born`, `I_born_isometry`.
2. **Real TLM boundary**: `born_TLM_real_bound` for all $H$-unit `u0, u1, v0, v1 : BornVec`.
3. **Born–Hermitian / Symplectic TLM boundary**: `born_TLM_hermitian_bound` for all $H$-unit `u0, u1, v0, v1 : BornVec`, plus Lagrangian reduction corollary `born_TLM_hermitian_reduces_to_real` and rational non-vacuity witness `born_TLM_hermitian_non_vacuous` exhibiting strict contraction vs real TLM (`ω ≠ 0`).
4. **Asymmetric CHSH (Woodhead–Acín–Pironio 2021)**: `born_asymmetric_chsh_tsirelson_bound` (`|S_β| ≤ 2√(1 + β²)` for all `β : ℝ`), `born_asymmetric_chsh_attained` (exact attainment for all `β : ℝ`), and `born_asymmetric_chsh_violates_classical` (`2 * max β 1 < 2√(1 + β²)` for all `β > 0`).

## 2. Kill Criteria & Hygiene
- **Line budget (ASH coach compliance)**: `BornTLM.lean` MUST be `<= 350` lines (well below the 400-line coach cap), zero machine-path leaks, `0 sorry`.
- **Axiom gate**: `#print axioms` on every main theorem strictly in `{propext, Classical.choice, Quot.sound}`.
- **Mutation gate**: ≥ 5 targeted false mutants (dropping `- ω_ij²` from RHS of `born_TLM_hermitian_bound`, flipping `+ ω00*ω01` to `- ω00*ω01`, replacing `2√(1 + β²)` with `2 * max β 1`, dropping `β > 0` in classical violation, dropping unit norm) must be 100% killed (`rc != 0`).
- **Budget**: ≤ 15 min CPU (`taskset -c 2,3 nice -n 10`), zero GPU.
