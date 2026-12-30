# CONV_bridge: result (30 December 2026)

Preregistration: `prereg/CONV_bridge.md` (not frozen, not tagged). Producer: Claude. **No independent verifier yet; no tier
is set.** Proposed [A].

**Outcome: the hypothesis holds.** `lean/BornSeriesBridge.lean` compiles with Lean 4.26.0 and Mathlib v4.26.0, on the first
compilation, in GitHub Actions (`conv-bridge`, commit of the branch before this file).

| Statement | In words |
|---|---|
| `no_born_advantage_iff_certificate` | For a frustrated cycle of any length, no family of unit Born vectors beats the sign value if and only if the dual certificate form is nonnegative |
| `equal_weights_born_advantage` | At equal weights, on three bonds or more, some unit Born vectors beat the signs |

- **Axioms:** `propext`, `Classical.choice`, `Quot.sound` for both.
- **Reuse:** the first proof only combines the two existing equivalences. The second takes `equal_weights_not_psd` from
  FrustratedOptimality and gives a statement about Born vectors. `SeriesCriterion.lean` is that repository's file, byte for byte.
- **Mutants:** three false variants are refused, and the unmodified file passes under the same command. The third is refused
  because its hypothesis no longer has the right type, which is a weak control.

**What this does not show.** The mathematics is known (Hong, Lee and Wei 2021, Theorem 2; semidefinite duality). Nothing is
said about graphs with several cycles, where the exactness condition is a comparison of two weighted Laplacians.
`signValue` is the sign value when the closing bond is the sacrificed one. It is the best sign value only if that bond is the
weakest, which the theorem does not assume.

**Replay:** `cd lean && lake exe cache get`, then `python3 ../check_bridge.py`.
