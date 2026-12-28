# Independent cross-family verification — `FrustratedCycle.lean` & `FrustratedCycleReal.lean` (28 Dec 2026)

- **Producer**: Claude (Fable 5.2), archive `EPR_cycle_frustre.zip`, preregistration `prereg/EPR_CYCLE.md` (SHA-256 `ba499a84886a0bdc7cdfe0175e0eddaf9cc1a6758f636d3d84e7da59c315b8d5`).
- **Independent Verifier (other model family)**: Antigravity (`agy` / Gemini), remote Linux VM, Lean `4.26.0` + Mathlib `v4.26.0`.
- **Verdict**: `accept_with_notes` (verbatim accept for `FrustratedCycle.lean`; accept with 1-line notation scope fix for `FrustratedCycleReal.lean`). **No epistemic tier is self-promoted; tier promotion stays with the owner (`H-TIER`).**

## 1. Input integrity
| File | Recorded SHA-256 | Verified SHA-256 | Match |
|---|---|---|---|
| `prereg/EPR_CYCLE.md` | `ba499a84886a0bdc…` | `ba499a84886a0bdc7cdfe0175e0eddaf9cc1a6758f636d3d84e7da59c315b8d5` | YES |
| `lean/FrustratedCycle.lean` | `9089da3bd401c172…` | `9089da3bd401c17281ed8b9828709b0a83d64251c707ee07a65022c2c19b472c` | YES |
| `lean/FrustratedCycleReal.lean` (verbatim from zip) | — | `db0b38544c22e42d152b1e63221d771a55d43cdb4776592eb2f13d0ff1fc526b` | YES |
| `lean/FrustratedCycleReal.lean` (1-line fix) | — | `9fc5aab72d3be1daf6929f0b07186dc9f430eff2ac15b6ded494956b35bfeb3e` | YES |

## 2. Independent Lean 4.26.0 kernel replay

### 2.1 `lean/FrustratedCycle.lean` (standalone, zero Mathlib)
- Command: `lean FrustratedCycle.lean` (toolchain `leanprover/lean4:v4.26.0`).
- Exit code: `0` (0 errors, 0 warnings).
- Static scan (ignoring comments): `sorry = 0`, `admit = 0`, `native_decide = 0`, `axiom = 0`.
- Exact `#print axioms` output:
  - `'FrustratedCycle.frustrated' does not depend on any axioms`
  - `'FrustratedCycle.signs_le'`, `'FrustratedCycle.signs_attained'`, `'FrustratedCycle.chsh_le_two'` depend on `[propext, Quot.sound]`
  - `'FrustratedCycle.three_step_identity'`, `'FrustratedCycle.three_step_scalar'`, `'FrustratedCycle.three_step_vector'`, `'FrustratedCycle.one_third'`, `'FrustratedCycle.one_third_sharp'` depend on `[propext, Classical.choice, Quot.sound]`
- Independent mutation replay (**5/5 killed**):
  - `FC_M1_half` (`3 * p ≤ q` → `2 * p ≤ q`): KILLED (`rc=1`)
  - `FC_M2_3m` (`- 2 * m` → `- 3 * m`): KILLED (`rc=1`)
  - `FC_M3_drop_pos` (drop weight nonnegativity in `signs_le`): KILLED (`rc=1`)
  - `FC_M4_drop_res` (drop series-resistance hypothesis): KILLED (`rc=1`)
  - `FC_M5_unfrust` (`a1 * b1 = -1` → `a1 * b1 = 1`): KILLED (`rc=1`)

### 2.2 `lean/FrustratedCycleReal.lean` (Lean 4.26.0 + Mathlib `v4.26.0`)
- Verbatim run: failed solely on line 17 because `open RealInnerProductSpace` binds `⟪x, y⟫` without the `_ℝ` suffix used in the statements (`⟪x, y⟫_ℝ`).
- Minimal fix (1 line, theorem statements and proof bodies untouched): `open RealInnerProductSpace` → `open scoped InnerProductSpace`.
- Recompiled with `lake env lean FrustratedCycleReal.lean`: exit code `0` (0 errors, 0 warnings).
- Static scan: `sorry = 0`, `admit = 0`, `native_decide = 0`, `axiom = 0`.
- Exact `#print axioms` output:
  - `'FrustratedCycle.three_step_real'` depends on `[propext, Classical.choice, Quot.sound]`
  - `'FrustratedCycle.inner_eq_one_sub_half_dist_sq'` depends on `[propext, Classical.choice, Quot.sound]`
  - `'FrustratedCycle.vectors_le_signs'` depends on `[propext, Classical.choice, Quot.sound]`
  - `'FrustratedCycle.one_third_real'` depends on `[propext, Classical.choice, Quot.sound]`
- Independent mutation audit (**5/5 killed**):
  - `FCR_M1_half` (`w ≤ 1/3` → `w ≤ 1/2`): KILLED (`linarith failed to find a contradiction`)
  - `FCR_M3_drop_unit` (drop `‖a0‖ = 1` in `vectors_le_signs`): KILLED (`unsolved goals`)
  - `FCR_M4_tighter_bound` (`≤ 3 - w` → `≤ 3 - 2 * w`): KILLED (`linarith failed to find a contradiction`)
  - `FCR_M2_drop_res` & `FCR_M5_three_step_drop_h`: KILLED at downstream call arity (`Function expected`).

## 3. Independent numerical reproduction (P2 & P3, tier `[X]`)
Re-implemented from scratch in Python 3 stdlib (distinct PRNG seed `2026122799`, grid-refined planar solver):
- 4-cycle (500 random positive weight tuples outside the `1e-3` exclusion band): `0` exceptions; smallest predicted positive gap `1.07e-5`; largest predicted zero gap `4.44e-16`.
- 6-cycle (200 random positive weight tuples): `0` exceptions; smallest predicted positive gap `7.91e-5`; largest predicted zero gap `4.44e-16`.
- P3 product bias `(p, q)`: exact agreement (`<= 1.11e-16`) with `RESULT_P2.json` and the Lawson–Linden–Popescu formula for `pq < 0.5` (`(0.6, 0.6)`, `(0.7, 0.7)`), and zero advantage (`<= 1.11e-16`) for `pq > 0.5` (`(0.72, 0.7)`, `(0.75, 0.7)`, `(0.8, 0.7)`, `(0.9, 0.6)`).

## 4. Not covered
- `p2_test.py` and `chsh_twist.py` were not executed directly because `numpy` is not installed in the remote VM's default Python environment; P2 and P3 were independently reproduced via a pure-stdlib Python implementation instead.
- `BornCHSH.lean` (Parties 1–8) was modified/extended by this `agy` session and is therefore **not** independently verified here — it requires an independent cross-model verifier (Claude Code / Hermes).
