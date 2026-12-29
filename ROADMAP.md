# ROADMAP.md (physics & formal-verification tracks, updated 2026-12-28; plans only, no results)
Rules as in AGENTS.md: preregister, producer is not verifier, no tier set by the producer.

## Track I — Frustrated Matter / Lattice Zeros (from 2026-12-19)
1. Now: import F32 dominance half-planes (NaCl 2.29, CsCl 2.363, ZnS 2.2065; tier B proposed upstream) and F30 (four pent2 zeros) as physical statements about charged orders, with their caveats.
2. Statistical-physics reading: `docs/FISHER_ZEROS.md`. Next: literature check, then P-F1..P-F3.
3. Zero density by mean motion (Jessen-Tornehave) compared with observed counts; then sigma_B from the Bohr torus (upstream F31) with preregistered predictions on new orders.
4. Beyond ordinary crystals: quasicrystals (Fibonacci chain zero already recertified upstream), E8 and Leech shells, random charge orders.
5. Later, bolder: link sigma_B to a measurable (Madelung-type energy differences, diffraction intensities of `tools/bct_diffraction.py`); a prediction of sigma_B that holds across very different materials would be the strongest piece.
Not to do: present the musical-interval rule as new (classical two-dominant-exponential principle; the decisive col test failed).

## Track II — Born Geometry, Weighted CHSH Frustration & Veridials / ASH Integration (updated 2026-12-29)
Detailed archive: `experiments/EPR_born_chsh/PAPER_DRAFT.md` & `experiments/EPR_born_chsh/PHYSICS_DEMONSTRATION.md`.
1. **V1.0.0 release (`v1.0.0-epr-born-chsh`) on `main` — 16 modular Lean 4 files (204 clean theorems, 0 `sorry`, 56/56 mutants killed) + 256-bit Arb checker (`C1`–`C8`, 9/9 tests) + exact `4×4` quantum/Heisenberg/Josephson/tilted-CHSH demos**:
   - Completed Phases 1–12 covering `FrustratedCycle`/`Real` (V2-verified `[A]`), `OddMetricInvariance`, `BornCHSH`, `BornCHSH_Series`, `BornCHSH_Lovasz`, `BornDFTBridge`, `BornCHSH_Phi`, `BornSixCycle`, `BornGeneralCycles` (`∀ N ≥ 1` iff), `BornCyclesPhi`, `BornTLM` (Symplectic TLM + asymmetric CHSH), `BornRigidity`, `BornUniversalLift`, `BornQuantumPhysics` (Werner, finite-$T$ Heisenberg `0 < T_Bell < T_ent`, Josephson bias, quartic falsification), and `BornTiltedCHSH` (non-zero marginals, unconditional monogamy, exact `cos²(2θ)` partial-entanglement rigidity).
2. **Independent cross-family V2 certification (`H-TIER`, `Producer != Verifier`)**: one-command replay via `experiments/EPR_born_chsh/tools/verify_all.sh` by a non-Gemini verifier (`Claude Code` / `Hermes`) required before promoting `Born*` modules from proposed `[A]` or `arb_checker` from proposed `[B]`.
3. **Open mathematical extensions**: (a) exact symplectic-floor TLM polytope when $|\omega(u_i, Jv_j)| \ge \delta$ on all 4 correlators simultaneously; (b) multipartite $k$-party Born tensor lifting (3-qubit Mermin–GHZ / WWZB inequalities).
4. **T4 GCP Lean corpus & local prover loop (`H-GCP`, ASH `Goal G3 / G4 / G6`)**: ingest kernel-filtered (`0 sorry`) Lean modules across repositories into the CPU RAG index and benchmark local Lean prover loops under owner-approved GPU execution.
