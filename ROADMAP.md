# ROADMAP.md (physics & formal-verification tracks, updated 2026-12-28; plans only, no results)
Rules as in AGENTS.md: preregister, producer is not verifier, no tier set by the producer.

## Track I — Frustrated Matter / Lattice Zeros (from 2026-12-19)
1. Now: import F32 dominance half-planes (NaCl 2.29, CsCl 2.363, ZnS 2.2065; tier B proposed upstream) and F30 (four pent2 zeros) as physical statements about charged orders, with their caveats.
2. Statistical-physics reading: `docs/FISHER_ZEROS.md`. Next: literature check, then P-F1..P-F3.
3. Zero density by mean motion (Jessen-Tornehave) compared with observed counts; then sigma_B from the Bohr torus (upstream F31) with preregistered predictions on new orders.
4. Beyond ordinary crystals: quasicrystals (Fibonacci chain zero already recertified upstream), E8 and Leech shells, random charge orders.
5. Later, bolder: link sigma_B to a measurable (Madelung-type energy differences, diffraction intensities of `tools/bct_diffraction.py`); a prediction of sigma_B that holds across very different materials would be the strongest piece.
Not to do: present the musical-interval rule as new (classical two-dominant-exponential principle; the decisive col test failed).

## Track II — Born Geometry, Weighted CHSH Frustration & Veridials / ASH Integration (added 2026-12-28)
Detailled plan: `experiments/EPR_born_chsh/IMPLEMENTATION_PLAN.md`.
1. **Cross-model certification of PR #12 & `rusty-SUNDIALS` PR #137 (via ASH / AMCP)** : independent verification (`VERIFY.md`) by Claude Code / Hermes of `BornCHSH.lean` (Parts 1–8), `arb_checker` (256-bit Arb Tier `[B]`), and `examples/born_chsh_phase_a.rs` (`sundials-provenance`) before owner merge (`H-TIER`).
2. **Tier `[B]` Arb 256-bit enclosures (`experiments/EPR_born_chsh/arb_checker`)** : reuse `ball.rs` (`flint3-sys = 3.6.1`, `SocrateAI-Numerica/phase3/c1_checker`) to certify P1 strict advantage, P3 closed-form margin, and global 2D Arb box enclosures over `[-max_r, max_r]^2`, plus fail-closed mutant checks.
3. **Formal bridge `Agora-LeanMaster/DoubleFieldTheory` ↔ `BornCHSH.lean`** : unify Lean 4 toolchain (`v4.26.0` or `v4.32.2` with shared Disk-2 Mathlib cache) and formalize `BornDFTBridge.lean` (`embed_eta`, `embed_T1_T2_eq_J`, and `omega_bShear_shift` linking $O(2,2;\mathbb{Z})$ $B$-field shears to the symplectic floor $\delta > 0$).
4. **Optional Lean 4 Part 9 (`Φ ∈ (0, π)`)** : mechanize analytical paper proofs P1 (first-order phase relaxation, no threshold for `Φ ∈ (0, π)`) and P2 (dimensional collapse `S_w^B(Φ) = S_w^{U1}(Φ)`) in Lean 4 + Mathlib.
5. **T4 GCP Lean corpus & local prover loop (ASH `Goal G3 / G4 / G6`)** : unify Disk-2 shared Mathlib cache, ingest kernel-filtered (`0 sorry`) Lean modules from `SocrateAI-Numerica` (176 files), `SocrateAI-Lean-Lib`, `DoubleFieldTheory` (173 thms), `QuantumComputing`, and `FrustratedMatter` into the CPU RAG index, and benchmark a 7B `Q4_K_M` Lean prover + Pantograph/LeanREPL in `GWAYA-Lite` on held-out `lean_ramp` + `MiniF2F` (real kernel pass@k with Wilson 95% CI).
