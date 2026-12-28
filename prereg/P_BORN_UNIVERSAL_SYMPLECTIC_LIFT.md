# Preregistration — Phase 10: Universal Born–Symplectic Complementarity Lifting Theorem (`BornUniversalLift.lean`)

- **ID**: `P_BORN_UNIVERSAL_SYMPLECTIC_LIFT`
- **Date frozen**: 2026-12-28 (before writing `BornUniversalLift.lean`, Arb C8, or Python cross-validation)
- **Rule compliance**: `AGENTS.md` (preregister first, tiers on every claim, `Producer != Verifier`, `H-TIER`, `H-GCP`, honest literature positioning in `docs/LITERATURE_2026-12-28_born_chsh_epr.md`, `taskset -c 2,3 nice -n 10`).
- **Mathematical insight**:
  Because the complex structure `I_born` (`I² = -1`, `H(I_born u, w) = ω(u, w)`, `H(u, I_born u) = 0`) generates an exact $SO(2) \cong U(1)$ isometry action `rotCS c s u := c·u + s·I_born u` (`c² + s² = 1`) on `BornVec` that rotates every bilinear Born correlator pair `(η(u, v), ω(u, Jv))` by `SO(2)`, **any** Tsirelson bound `B_η(u, v) ≤ C` for **any** finite `(m, n)` bipartite Bell matrix `M : Fin m → Fin n → ℝ` automatically lifts — without trigonometry — to an exact **Born–Symplectic Complementarity Circle** `B_η(u, v)² + B_ω(u, v)² ≤ C²`, universal Bell–Symplectic monogamy whenever `C² ≤ 2 L²`, vanishing symplectic partner `B_ω = 0` at every Tsirelson-saturating point, and full `SO(2)` orbit attainment on the circle `A² + B² = C²`.

## 1. Formal Targets (`experiments/EPR_born_chsh/lean/BornUniversalLift.lean`, proposed Tier `[A]`)
1. Algebraic $SO(2)$ isometry `rotCS`: `H_rotCS_self`, `rotCS_unit`, `eta_rotCS_left`, `omega_rotCS_left`.
2. General `(m, n)` bipartite Bell functional `bellEta M u v` & symplectic partner `bellOmega M u v` with rotation law `bellEta_rotCS` and `bellOmega_rotCS`.
3. **Universal Born–Symplectic Complementarity Lifting Theorem (`born_universal_symplectic_lift`)**:
   `(∀ unit u v, bellEta M u v ≤ C) → ∀ unit u v, (bellEta M u v)² + (bellOmega M u v)² ≤ C²`.
4. **Universal Saturation Vanishing (`born_universal_saturation_forces_omega_zero`)**:
   If `bellEta M u v = C`, then `bellOmega M u v = 0`.
5. **Universal Full-Circle Orbit (`born_universal_circle_orbit`)**:
   Any saturating witness (`bellEta = C`) generates witnesses achieving `(c·C, -s·C)` for every `(c, s)` with `c² + s² = 1`.
6. **Universal Bell–Symplectic Monogamy (`born_universal_monogamy`)**:
   If `C² ≤ 2 L²` and `L < |bellOmega M u v|`, then `|bellEta M u v| < L`.
7. **Concrete Instantiations**:
   - **6-Cycle Braunstein–Caves Complementarity Circle (`born_six_cycle_symplectic_circle`)**: `S_{η,6}² + S_{ω,6}² ≤ 27` + monogamy (`|S_{ω,6}| > 4 → |S_{η,6}| < 4`) + exact circle attainment.
   - **4-Cycle Weighted Below-Threshold Complementarity Circle (`born_weighted_series_symplectic_circle`)**: when `w * (1/u + 1/v + 1/t) ≤ 1`, `S_{η,w}² + S_{ω,w}² ≤ (u + v + t - w)²`.

## 2. Independent Cross-Validation & Synthesis
- **Pure-Python cross-validation + pytest** (`experiments/EPR_born_chsh/tools/born_universal_lift_check.py` + `tests/test_born_universal_lift.py`, `<= 220` lines, stdlib-only, coach-eligible under `ignore_ci`): 500 seeded random unit trials for 6-cycle (`S_6² + S_{ω,6}² ≤ 27`), weighted 4-cycle `(1,1,1,1/3)` (`≤ 64/9`), and random `(3, 3)` Bell matrix orbit checks.
- **256-bit Arb Tier `[B]` check C8** in `experiments/EPR_born_chsh/arb_checker/src/main.rs` (keeping `main.rs <= 395` lines): certify 6-cycle complementarity circle `27` + monogamy `27 < 32` (`4 < 3√3`, `|S_{ω,6}| > 4 ⇒ |S_{η,6}| < √11 < 4`) + false-bound mutant `26` killed.
- **Paper Draft** (`experiments/EPR_born_chsh/PAPER_DRAFT.md`, pure Markdown, coach-eligible): full, referee-ready scientific synthesis of Phases 1–10 with strict tier labels, honest literature boundaries, and complete theorem index.

## 3. Kill Criteria & Hygiene
- `BornUniversalLift.lean <= 350` lines, `0 sorry`, `0` warnings, `#print axioms` strictly in `{propext, Classical.choice, Quot.sound}`.
- ≥ 5 targeted false mutants on `BornUniversalLift.lean` (tightening `27` to `26`, tightening `C^2` to `C^2 / 2`, flipping `s * omega` sign in `eta_rotCS_left`, dropping `c^2 + s^2 = 1`, tightening monogamy `2 * L^2` to `3 * L^2`) 100% killed (`rc != 0`).
- Budget: ≤ 15 min CPU (`taskset -c 2,3 nice -n 10`), zero GPU.
