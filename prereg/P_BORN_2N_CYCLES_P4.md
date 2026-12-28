# Preregistration — Phase 6: General $2n$-Cycles (P4), 6-Cycle Braunstein–Caves $3\sqrt{3}$, Arb Tier `[B]` Extension & ASH Goal-Loop Driver

- **ID**: `P_BORN_2N_CYCLES_P4`
- **Date frozen**: 2026-12-28 (before writing `BornCyclesP4.lean`, `arb_checker` C5, or `ash_goal_loop.py`)
- **Rule compliance**: `AGENTS.md` (preregister first, tiers on every claim, `Producer != Verifier`, `H-TIER`, `H-GCP`, `taskset -c 2,3 nice -n 10`).
- **Upstream preregistrations**: Completes prediction **P4** of `prereg/EPR_BORN_OMEGA.md` (frozen 27 Dec 2026) and generalizes the 6-cycle results (`P2`: $3\sqrt{3}$ witness and $1/w \ge \sum 1/w_j$) of `prereg/EPR_CYCLE.md`.

## 1. Hypotheses & Formal Targets (Lean 4 + Mathlib, proposed Tier `[A]`)
In `experiments/EPR_born_chsh/lean/BornCyclesP4.lean` (importing `BornCHSH` and `BornCHSH_Phi`, 0 `sorry`, standard axioms only):
1. **General $N$-step series-resistance sufficiency (`born_general_cycle_series_resistance_le`)**:
   For ANY $N \ge 1$, ANY $N + 1$ $H$-unit `BornVec`s `a : Fin (N + 1) → BornVec`, ANY positive weights `w : Fin N → ℝ` (`> 0`) and frustrated closing weight `w_last ≥ 0`:
   if `w_last * (∑ i : Fin N, (w i)⁻¹) ≤ 1`, then
   `∑ i : Fin N, w i * H (a i) (a i.succ) - w_last * H (a 0) (a (Fin.last N)) ≤ (∑ i : Fin N, w i) - w_last`.
   *(Zero vector advantage over classical signs for EVERY cycle length $N$ in `BornVec`.)*
2. **6-cycle Braunstein–Caves Tsirelson bound (`born_six_cycle_le_three_sqrt_three`) and exact attainment (`born_six_cycle_attained`)**:
   For ALL 6 $H$-unit `BornVec`s, `S_6 ≤ 3 * Real.sqrt 3` (certified via an exact 4-square SOS identity), strictly violating the classical 6-cycle sign bound `4` (`born_six_cycle_violates_classical : 4 < 3 * Real.sqrt 3`), and attained by explicit `H`-unit vectors using `1, 1/2, √3/2`.
3. **6-cycle exact threshold $w = 1/5$ and symplectic floor P3 raise (`born_six_cycle_symplectic_floor_raises_threshold`)**:
   At weights `(1, 1, 1, 1, 1, 1/5)`, `S_(1,1,1,1,1,1/5) ≤ 24/5` for all $H$-unit vectors; under a symplectic floor `|ω(a1, a0)| ≥ δ` and `|ω(a1, a2)| ≥ δ` (`δ ∈ (0, 1]`), `S_(1,1,1,1,1,1/5) ≤ 24/5 - δ⁴ / 10 < 24/5`, with an explicit rational Pythagorean non-vacuity witness (`δ = 3/5`).
4. **General $N$-cycle P4 revision for $\Phi \in (0, \pi)$ (`born_general_cycle_phi_beats_signs`)**:
   For ANY $N \ge 2$, ANY positive weights `(w, w_last > 0)`, and ANY `Φ ∈ (0, π)`, there exists an `H`-unit `U(1)` configuration strictly beating EVERY classical `±1` sign assignment on the $(N+1)$-cycle (confirming P4's revision that the series-resistance threshold is specific to `Φ = π`).

## 2. 256-Bit Arb Tier `[B]` Extension (`arb_checker`, C5)
Extend `experiments/EPR_born_chsh/arb_checker/src/main.rs` with unit test `cert_six_cycle_p4_and_mutant`:
- Certify `4 < 3√3 < 6` (`[5.196152422706631880582339 +/- ...]`).
- Certify 6-cycle P3 threshold gap `24/5 - (3/5)^4 / 10 < 24/5` and strict separation against a false mutant bound `24/5 - δ^2` at `δ = 1/5`.

## 3. Automated ASH Goal-Loop & Coach Driver (`tools/ash_goal_loop.py`)
Build a zero-dependency stdlib tool that polls AMCP inbox for `AgoraSwarmHermes` / Claude Code `review_verdict` or coaching events, executes local deterministic verification oracles (`lean_corpus_gate.py --strict`, `cargo test --release`, `agora-ctl gate`, `agora-ctl route`), and outputs a deterministic receipt JSON without ever violating `H-TIER` or `H-GCP`.

## 4. Kill Criteria & Controls
- **Lean mutation kill criterion**: ≥ 5 targeted false mutants on `BornCyclesP4.lean` (tightening `3√3` to `5`, weakening series-resistance condition, claiming `24/5 - δ^2`, dropping `0 < Φ < π` in general P4, dropping unit norm) must be 100% killed (`rc != 0`).
- **Axiom gate**: `#print axioms` strictly in `{propext, Classical.choice, Quot.sound}`.
- **Arb gate**: `cargo test --release` 6/6 passed, `ALL_ARB_TIER_B_CHECKS_PASSED`.
- **ASH gate**: `agora-ctl gate` `penalty_energy = 0.0`, `agora_pr_loop.py check` `ok = true`, `agora-ctl loop plan` `accepted = true`.
- **Budget**: ≤ 20 min CPU (`taskset -c 2,3 nice -n 10`), zero GPU.
