# AGENTS.md - rules for every session (human or agent)

1. **Preregister first.** Before any run, write `prereg/P<n>_<name>.md`: hypothesis, theorems used (by FOUNDATIONS id),
   metric, kill criterion, budget. Do not edit a prereg after its run starts; add dated amendments instead.
2. **Tiers on every claim.** [A] Lean; [B] certified (Arb ball arithmetic or rigorous intervals); [B*] float64
   outward-rounded intervals; [C] hand proof; [L] cited literature; [X] floating point; [S] simulation at finite
   temperature (statistical, with error bars). A physics statement inherits the weakest tier of its chain.
3. **Mathematics before physics.** A physics claim names the FOUNDATIONS theorem or conjecture it uses. If it uses a
   conjecture, say so in the claim itself.
4. **Producer != verifier.** No tier is promoted, and nothing enters a paper, without an independent verifier who re-runs
   the decisive computations (VERIFY.md next to RESULT.md).
5. **Zero temperature is not finite temperature.** Ground-state theorems say nothing about phases at T > 0 without a
   free-energy computation ([S] or harmonic [X]).
6. **Lattices are not all configurations.** Results "among lattices" must be worded that way until non-lattice
   competitors are excluded.
7. **No novelty claim** without a literature review recorded in `docs/LITERATURE.md`.
8. **Compute hygiene.** `taskset -c 2,3 nice -n 10` for Python, Cargo, Lake, MD codes; runs longer than 30 min are
   detached with checkpoints; large outputs in `scratch/` (git-ignored); every error recorded in the experiment's LOG.md.
9. **Experiments** live in `experiments/P<n>_<name>/` with PREREG link, LOG.md, RESULT.md, VERIFY.md.
