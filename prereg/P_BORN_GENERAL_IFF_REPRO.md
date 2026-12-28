# Preregistration — Phase 7: General $N$-Cycle Exact Equivalence (`↔`) & Self-Contained Reproducible Lake Package

- **ID**: `P_BORN_GENERAL_IFF_REPRO`
- **Date frozen**: 2026-12-28 (before extending `BornCyclesP4.lean` or adding `lakefile.toml` / `verify_all.sh`)
- **Rule compliance**: `AGENTS.md` (preregister first, tiers on every claim, `Producer != Verifier`, `H-TIER`, `H-GCP`, `taskset -c 2,3 nice -n 10`).
- **Upstream preregistration**: Completes the necessity direction of `prereg/P_BORN_2N_CYCLES_P4.md` (Phase 6), unifying CHSH (`N = 3`), Braunstein–Caves (`N = 5`), and all frustrated $(N + 1)$-cycles (`∀ N ≥ 1`) into a single exact `↔` theorem in Lean 4 + Mathlib.

## 1. Formal Target (Lean 4 + Mathlib, proposed Tier `[A]`)
Extend `experiments/EPR_born_chsh/lean/BornCyclesP4.lean` with:
1. **`stereo_dist_sq` (exact rational stereographic chord identity)**:
   For `stereoVec (t : ℝ) : BornVec := ⟨((1 - t^2)/(1 + t^2), 2*t/(1 + t^2)), (0, 0)⟩`,
   prove `H (stereoVec t) (stereoVec t) = 1` and
   `H (sub (stereoVec u) (stereoVec v)) (sub (stereoVec u) (stereoVec v)) = 4 * (u - v)^2 / ((1 + u^2) * (1 + v^2))`.
2. **`born_general_cycle_series_resistance_necessary`**:
   For EVERY `N ≥ 1`, EVERY `w : Fin N → ℝ` (`∀ i, 0 < w i`), and `w_last > 0`:
   if `1 < w_last * (∑ i : Fin N, (w i)⁻¹)`, then there exists `a : Fin (N + 1) → BornVec` with `∀ k, H (a k) (a k) = 1` such that
   `(∑ i : Fin N, w i) - w_last < (∑ i : Fin N, w i * H (a i.castSucc) (a i.succ)) - w_last * H (a 0) (a (Fin.last N))`.
   *(Zero square roots, zero trigonometry: exact rational stereographic step `t_k = ε * ∑_{j < k} (w j)⁻¹` with `ε = Δ / (2 * R * (1 + Δ))`, `Δ = w_last * R - 1`.)*
3. **`born_general_cycle_series_resistance_iff`**:
   Exact biconditional `↔` combining sufficiency (`born_general_cycle_series_resistance_le`) and necessity (`born_general_cycle_series_resistance_necessary`) for ALL `N ≥ 1`.

## 2. Reproducible Lake Package & One-Command V2 Harness
- Add `experiments/EPR_born_chsh/lean/lean-toolchain` (`leanprover/lean4:v4.26.0`), `experiments/EPR_born_chsh/lean/lakefile.toml` (all 7 verified modules), `experiments/EPR_born_chsh/lean/.gitignore` (ignoring `.lake/`), and `experiments/EPR_born_chsh/tools/verify_all.sh` so an independent cross-model verifier (`Claude Code` / `Hermes`) can replay the entire Tier `[A]`/`[B]` verification stack in one command.

## 3. Kill Criteria
- **Axiom gate**: `#print axioms` strictly in `{propext, Classical.choice, Quot.sound}`.
- **Mutation gate**: ≥ 3 targeted false mutants on the new necessity/`↔` theorems (replacing `1 < w_last * R` with `1 ≤ w_last * R`, dropping `hN : 1 ≤ N`, dropping `0 < w_last`) must be 100% killed (`rc != 0`).
- **ASH gate**: `agora-ctl gate` `penalty_energy = 0.0`, `agora_pr_loop.py check` `ok = true`, `agora-ctl loop plan` `accepted = true`.
- **Budget**: ≤ 15 min CPU (`taskset -c 2,3 nice -n 10`), zero GPU.
