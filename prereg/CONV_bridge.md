# CONV_bridge preregistration: one theorem joining the dual certificate and the Born-space vectors
2026-12-30. Claude (project thread, on Xav's request to show reuse between the repositories). Not frozen, not tagged:
that is the owner's decision. No FOUNDATIONS id is used; the inputs are two Lean files, each already in a repository.

- Dual side: `SeriesCriterion.lean`, FrustratedOptimality, commit `4e3b700a0171792680a3961e8e2b804d1df19246`,
  sha256 `1b67a44bebac6511a1fbe50feb955c540ca9e9c1a6944d626bace313ed4d082a`. Copied here byte for byte.
- Primal side: `born_general_cycle_series_resistance_iff`, `experiments/EPR_born_chsh/lean/BornGeneralCycles.lean`.

**Hypothesis.** For a frustrated cycle of any length, "no family of unit Born vectors beats the sign value" is equivalent
to "the dual certificate form is nonnegative". This is the item left open in
`program/CONVERGENCE_CERTIFICATS.md`, section 7, of FrustratedOptimality ("Pont dual, primal").

**Route.** (1) State the equivalence using the definitions of both files, without restating either. (2) Prove it from the
two existing equivalences. (3) Derive one physical corollary from the dual side alone: at equal weights, on three bonds or
more, unit Born vectors beat the signs. (4) Compile with the pinned Lean 4.26.0 and Mathlib, in CI.

**Metric.** The file compiles; `#print axioms` lists only `propext`, `Classical.choice`, `Quot.sound`; three false variants
of the statements do not compile, and the unmodified file does under the same command.

**Kill criterion.** The two sides do not speak of the same weights or the same violated bond, so that the equivalence needs
an extra hypothesis: then the sentence "two faces of one duality" is withdrawn.

**Budget.** 12 iterations, CPU only. **Tier expected.** Proposed [A], awaiting an independent verifier.

**What a positive result would NOT show.** Nothing new in mathematics: the criterion is Hong, Lee and Wei (2021), Theorem 2,
and the equivalence is semidefinite duality on a cycle. Nothing about general graphs, about KEPA, or about experiments.
