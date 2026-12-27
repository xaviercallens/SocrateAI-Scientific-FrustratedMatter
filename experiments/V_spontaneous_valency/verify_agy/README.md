# Cross-family review of track V — how the producer read it (26 Dec 2026)

`REPORT.md`, the `step*.py` scripts and their outputs were written by another model family (Gemini, through the Antigravity
CLI) in an isolated worktree, with the brief "you did not write this, try to refute it". They are copied unchanged.
This file is the producer's (Claude, Anthropic). No tier is set.

Findings, each re-checked by the producer with its own command (`../confirm_agy.py`, output `../confirm_agy_output.txt`):

| Finding of the reviewer | Producer's check | Status |
|---|---|---|
| Numbers of V1, V2, V3 reproduced by an independent 3-D Ewald sum (58 digits) | not re-derived; the two codes agree to every printed digit | accepted |
| D = E_NaCl − E_CsCl is also positive at x = 0.05 and 0.1 | covered since by the certificate of track W (every x >= 0) | accepted |
| "half radius: identical to the 12 digits printed at x = 0.3" is false (differences 2e-10) | read off `trackv2_half_output.txt`: true, the control K2 (1e-9) still passes | **my sentence was wrong** |
| like/opposite weight excess is 1.36 %, not 1.5 % | 1.3569 % | **my figure was wrong** |
| three shells give 84.8 % of the CsCl energy at 0.2 mM (my "82 %" was the pure Yukawa value at x = 2.7) | −10.489 / −12.368 = 84.8 % | **my figure was misplaced** |
| my six-shell test did not isolate the charge mismatch (no crossing with the measured potentials either) | read off `explore_three_shells_output.txt`: true | **my argument was confounded** |
| with complete sums and equal potentials there is no crossing | NaCl − CsCl = +0.152, +0.119, +0.080 kT at 0.05, 0.03, 0.01 mM (measured potentials: +0.023, −0.048, −0.251) | accepted, now with a clean test |
| the crossing needs weak screening as well as the mismatch ("not from screening" was wrong) | follows from the two lines above and from the 1/kappa^2 growth of the unbalanced part | accepted |
| three-shell minimum at 0.03 mM was cut by my distance grid [40, 90] nm | the grid of `explore_three_shells.py` ends at 90 nm: true; reviewer's value −6.3105 kT at 94.24 nm not recomputed | accepted, not recomputed |
| complete-sum crossing at 0.0424 mM, three-shell crossing at 0.426 mM | consistent with my brackets (0.03–0.05 and 0.4–0.6) | accepted |
| PREREG does not write the brush formula | true | accepted |
| K2 is not tested by the program, only printed | true | accepted |
| no LOG.md, no FOUNDATIONS id (AGENTS rules 9 and 3) | true | accepted, LOG.md added |
| RESULT.md overreaches: "removes one sentence of its SI", "their baseline statement survives", low-salt parameters of the paper not read (Fig. S8) | see the addendum of `../RESULT.md` | accepted |

Not checked by the reviewer: the preprint itself (no PDF in the repository), a proof for every x, other structures.
