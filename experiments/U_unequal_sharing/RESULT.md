# Track U — a ligand budget with unequal sharing: result (26 Dec 2026)

All tiers are **proposed**; none is set. Producer: Claude (Anthropic). Not verified by anyone else. Preregistration:
`../../prereg/U_unequal_sharing.md` (sha256 in `PREREG.sha256`). Output: `u_output.txt`; Lean: `lean/UnequalSharing.lean`.

## The question
The preprint's rule is "valency capped at n_tot/n_int". Track W showed that if every contact takes the same share from both
partners, the intermediate phase Th3P4 (coordination 8:6) is never the unique minimum. Which single change makes it appear?

## Model
Budget 1 per particle; a contact is stable when the two partners together bring 2 phi. Energy per particle:
minus the number of stable contacts, plus m > 0 per neighbour at contact distance whose contact is not stable.
"Equal sharing": each partner must bring phi. "Free sharing": only the sum counts.

## Results
| Id | Claim | Outcome | Tier proposed |
|---|---|---|---|
| U1 | Equal sharing: E_Th3P4 = (6/7) E_CsCl for every cap k and every m, so Th3P4 is never strictly below both CsCl and the empty state | exact max-flow on the real contact graphs, k = 1..8: **holds**; Lean: `equal_sharing_identity`, `equal_sharing_never_strictly_lowest` | A for the arithmetic (needs a human reading of the statements), B for the graph counts |
| U2 | Free sharing: all contacts stable iff 2 phi <= 1/Z_A + 1/Z_B; thresholds 1/phi = 8 (CsCl), 48/7 = 6.857 (Th3P4), 6 (NaCl) | exact max-flow: feasible at each threshold, infeasible 1e-6 above: **holds**; Lean: `free_sharing_sufficient`, `free_sharing_necessary`, `thresholds` | idem |
| U3 | Free sharing: for every m > 0 Th3P4 is strictly lowest at phi = 7/48; winners in the order CsCl, Th3P4, NaCl as phi grows | **holds** at phi = 7/48 for m from 0.01 to 100 (exact), Lean: `free_sharing_th3p4_lowest` for every m > 0; the order of the winners is shown only in the mean-field table | A for the statement at 7/48; X for the order |
| U4 | Kill criterion: any disagreement between the flow computations and U1–U3 | **none** | — |

Controls: coordination 8:8, 8:6 (12 + 16 sites), 6:6 pass; negative control passes (with equal sharing the Th3P4 threshold
goes back to 8: 84 of 96 contacts at cap 7); the mutant flow that ignores the budget is caught (3 checks fail).
`#print axioms` for the six theorems: `[propext, Classical.choice, Quot.sound]` (`lean/build_output.txt`).

In words: the one ingredient "the two partners of a contact may contribute unequally" is enough. The 8-coordinated sites
then give 1/8 of their budget per contact, the 6-coordinated sites 1/6, and the structure is fully bonded down to a valency
of 48/7 = 6.86, the harmonic mean of 8 and 6 — the "7" of the sequence 8, 7, 6. With equal contributions the same structure
needs a valency of 8, where CsCl is better.

## Exploratory (I had done this arithmetic by hand before freezing; not a test)
- The three symmetric systems (1/f = 9.1, 5.9, 4.8) are consistent with "all contacts stable in the observed lattice, not in
  the next denser one" for lambda in (0.735, 0.794]. A scale below 1 is the direction the preprint itself expects
  (two-particle simulations under-predict coordination). Two free parameters, three points.
- Asymmetric systems of SI 3.5, with the extension v_A/Z_A + v_B/Z_B >= 2/lambda: CaF2 (1) needs lambda <= 0.756, CaF2 (2)
  lambda <= 0.975, UH3 lambda <= 0.942 or 1.59 depending on which particle sits on the 12-coordinated site (not stated in
  the text I read). A common lambda in (0.735, 0.756] would fit all six. I do not claim this as support: the window is
  narrow, the extension was chosen after seeing the numbers, and no competing lattice was examined for these systems.

## What is not shown
- That the experiment works this way. The model has no chain statistics, no entropy, no electrostatics, no temperature,
  and three structures only (AGENTS rules 5, 6). m is an assumption: without a cost for unstable contacts (m = 0) nothing
  selects a lower coordination (this was W3).
- That free sharing is physically available. In Th3P4 it means the 6-coordinated particles put more chains into each
  interface than the 8-coordinated ones (1/6 against 1/8 of the budget); whether identical particles do this is exactly
  what the preprint's SI 3.5 measures for asymmetric systems and does not report for the symmetric Th3P4 system.
  **This is a testable difference**: per-particle interface fractions in Th3P4 in the ratio 4:3.
- Novelty. A published explanation of Th3P4 in the same family of particles exists (Xia et al., Soft Matter 2022: osmotic
  pressure of like neighbours, from simulated free energies). The literature pass found no budget model with unequal
  sharing, but it was a limited search (LOG.md).
- For partly bonded structures the table uses the budget bound as if it were attained (mean field). The theorem at
  phi = 7/48 does not need it.

## Reproduce
```sh
python3 -I u_check.py            # exit 0, 2 s
python3 -I u_check.py mutant     # exit 1
# Lean 4 with Mathlib: lake env lean lean/UnequalSharing.lean
```

## Verification requested
An independent verifier (another model family, then the owner) is asked to: recompute the three thresholds with another
method (linear programming rather than flow); re-derive the Th3P4 contact graph; read the six Lean statements against the
sentences above; try a non-uniform assignment that beats the thresholds; and judge whether "free sharing" is a fair
reading of the preprint's mechanism. No tier is set by me.

## Addendum, 26 Dec 2026 — cross-family review
A second model family reviewed this track together with track B; its report and scripts are in
`../B_bohr_frontier/verify_agy/` (section 5 of `REPORT.md`, `verify_protocol_and_u.py`, `lean_compile_output.txt`).
It rebuilt Th3P4 from the generators of the space group, recovered the three thresholds 1/8, 7/48, 1/6 by its own linear
programme and by an exact flow, found no assignment beating 7/48 on a 2×2×2 supercell (768 free variables), confirmed U1
for caps 0 to 10, and compiled the Lean file (standard axioms). It found no error. It did not judge whether "free
sharing" is a fair reading of the preprint's mechanism: that question stays open and is for the owner, as is the tier.
Written with AI assistance (Claude, Anthropic).
