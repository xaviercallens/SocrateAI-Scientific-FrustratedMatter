# Preregistration — Phase 9: Born–Symplectic CHSH Complementarity Circle & Quantitative Self-Testing Rigidity (`BornRigidity.lean`)

- **ID**: `P_BORN_RIGIDITY_COMPLEMENTARITY`
- **Date frozen**: 2026-12-28 (before writing `BornRigidity.lean`, Arb C7, or Python cross-checks)
- **Rule compliance**: `AGENTS.md` (preregister first, tiers on every claim, `Producer != Verifier`, `H-TIER`, `H-GCP`, honest literature positioning in `docs/LITERATURE_2026-12-28_born_chsh_epr.md`, `taskset -c 2,3 nice -n 10`).
- **Literature anchor**:
  - **Prior art (no novelty claimed)**:
    1. Self-testing rigidity of the Tsirelson point (`H u0 u1 = H v0 v1 = 0`) and asymmetric CHSH (`H u0 u1 = 0`, `H v0 v1 = (β² - 1)/(β² + 1)`): Tsirelson (1987), Mayers–Yao (2004), Woodhead–Acín–Pironio (*Quantum* 5, 443, 2021), Wooltorton–Brown–Colbeck (PRL 132, 210802, 2024), Barizien–Bancal (PRL 133, 010201, 2024).
  - **Specific contribution of this phase**:
    1. **Born–Symplectic CHSH Complementarity Circle (`born_chsh_symplectic_circle`, `born_asym_chsh_symplectic_circle`)**: coupling the real Born CHSH functional `S_η` and the symplectic CHSH functional `S_ω := ω(u0, Jv0) + ω(u0, Jv1) + ω(u1, Jv0) - ω(u1, Jv1)` obeys the exact quadratic trade-off `S_η² + S_ω² ≤ 8` (and `S_{η,β}² + S_{ω,β}² ≤ 4(1 + β²)` for all `β ∈ ℝ`), attained on the entire circle `(2√2 cos θ, 2√2 sin θ)` for every `θ ∈ ℝ`.
    2. **Bell–Symplectic Monogamy (`born_symplectic_nonlocality_monogamy`)**: `|S_ω| > 2 ⇒ |S_η| < 2` (symplectic CHSH violation strictly forbids real Born Bell violation).
    3. **Unified quantitative & exact self-testing rigidity in `BornVec`**: zero-sqrt polynomial bounds `S_η² + 2 H(v0, v1)² ≤ 8` and `S_η² + 2 H(u0, u1)² ≤ 8`, forcing `H u0 u1 = 0 ∧ H v0 v1 = 0 ∧ S_ω = 0` at Tsirelson's bound, plus full asymmetric rigidity (`H v0 v1 = (β² - 1)/(β² + 1)`, `S_{ω,β} = 0`, and `β ≠ 0 ⇒ H u0 u1 = 0`) at `S_{η,β}² = 4(1 + β²)`.

## 1. Formal Targets (`experiments/EPR_born_chsh/lean/BornRigidity.lean`, proposed Tier `[A]`)
1. `born_chsh_symplectic_circle` (`S_η² + S_ω² ≤ 8`).
2. `born_asym_chsh_symplectic_circle` (`S_{η,β}² + S_{ω,β}² ≤ 4(1 + β²)`).
3. `born_symplectic_nonlocality_monogamy` (`2 < |S_ω| → |S_η| < 2`).
4. `born_chsh_symplectic_circle_attained` (`∀ θ : ℝ`, exact attainment `(2√2 cos θ, 2√2 sin θ)`).
5. `born_tsirelson_bob_orthogonality_bound` (`S_η² + 2 H(v0, v1)² ≤ 8`) and `born_tsirelson_alice_orthogonality_bound` (`S_η² + 2 H(u0, u1)² ≤ 8`).
6. `born_tsirelson_exact_rigidity` (`S_η² = 8 → H u0 u1 = 0 ∧ H v0 v1 = 0 ∧ S_ω = 0`).
7. `born_asymmetric_chsh_exact_rigidity` (`S_{η,β}² = 4(1 + β²) → H v0 v1 = (β² - 1)/(β² + 1) ∧ S_{ω,β} = 0 ∧ (β ≠ 0 → H u0 u1 = 0)`).

## 2. Independent Numerical & Arb Cross-Validation (Tier `[B]` / `[X]`)
- **Arb 256-bit Tier `[B]` check C7** in `experiments/EPR_born_chsh/arb_checker/src/main.rs` (keeping `main.rs <= 380` lines): verify complementarity circle & asymmetric self-testing overlap `H(v0,v1) = (β² - 1)/(β² + 1)` + false-bound mutant killed.
- **Pure-Python cross-validation + pytest suite** (`experiments/EPR_born_chsh/tools/born_tlm_rigidity_check.py` + `tests/test_born_tlm_rigidity.py`, `<= 250` lines, stdlib-only): 500 seeded random unit `BornVec` quadruples verifying zero violations of `BornTLM` and `BornRigidity` bounds + exact witness attainment at `1e-12` tolerance.

## 3. Kill Criteria & Hygiene
- **Line budget**: `BornRigidity.lean <= 350` lines (`0 sorry`, 0 warnings, 0 machine-path leaks).
- **Axiom gate**: `#print axioms` strictly in `{propext, Classical.choice, Quot.sound}`.
- **Mutation gate**: ≥ 5 targeted false mutants on `BornRigidity.lean` (tightening `8` to `7`, tightening `2 * (H v0 v1)^2` to `4 * (H v0 v1)^2`, flipping sign in `(β² - 1)/(β² + 1)` to `(1 - β²)/(β² + 1)`, dropping `β ≠ 0` in `H u0 u1 = 0`, changing monogamy `< 2` to `< 1`) must be 100% killed (`rc != 0`).
- **Budget**: ≤ 15 min CPU (`taskset -c 2,3 nice -n 10`), zero GPU.
