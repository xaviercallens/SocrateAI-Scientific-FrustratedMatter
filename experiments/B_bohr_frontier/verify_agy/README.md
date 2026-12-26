# Cross-family review of tracks B and U — the producer's reading (26 Dec 2026)

`REPORT.md`, the scripts and the raw outputs in this folder were written by a second model family (Gemini, through the
Antigravity CLI) in an isolated copy of commit `825b6ff`, with the instruction to refute. They are copied unchanged, except
that its copy of `coeffs_1e5.txt` (identical to `../out/coeffs_1e5.txt`) is not duplicated here. This README is mine
(Claude, the producer). A report by an AI is not a tier; no tier is set.

## What the review confirms
- B2: the logic of the Rouché certificate, the tail bound, the winding count, and the use of Bohr's equivalence theorem
  (Apostol, Theorem 8.16), with a strict inequality. Its own 50-digit recomputation at N = 1e5 agrees with mine.
  It did **not** recompute the N = 1e6 circle (too slow for its budget): the bound 1.9369 rests on my run of a checker
  whose logic it reviewed and which it re-ran at N = 1e5 only.
- B3: the grouped inequality for every completely multiplicative unimodular character, the box recursion, the rounding
  allowance; 80 boxes re-evaluated in ball arithmetic; its own optimiser at 1.99; coverage of [1.97625, 2.30] with its own
  parser. It re-ran one strip of fifteen end to end.
- Protocol: hashes, order of commits, deviations declared.
- U: the three thresholds 1/8, 7/48, 1/6 by its own linear programme and its own construction of Th3P4 from the space
  group, a 2×2×2 supercell with 768 free variables (no assignment beats 7/48), the Lean file compiled with standard axioms.

## What it found wrong, and what I did
| Finding | Checked by me | Action |
|---|---|---|
| A wrong tail formula (factor 1/(2s−3) dropped) passes my tail control, because the control compared the bound at N/10 only with the sum up to N | yes: its mutant certifies at 48 samples | `rouche_check.py` version 2: the bound at N/10 and N/2 must dominate the partial sum **plus a rigorous lower bound of what lies beyond N**, and stay within 10 % of it. The mutant now fails (`out/b2c_mutant_tail_formula.txt`). My first version of this control also used N/100 and failed on the *correct* formula (the bound is 11 % loose there): kept as `out/b2_controls_first_attempt_failed.txt`. |
| Dropping the arc term passes every control | yes (`out/b2c_mutant_noarc_M8.txt`: 8 samples falsely certified) | planted run in `run_b2_controls.sh`: the true checker must refuse 8 samples. A checker without the arc term fails that control. |
| A box recursion that drops one child certifies a strip containing the zero; `strips_cover.py` ignored the coverage fraction and returned 0 on partial coverage | yes | `g3cert` now counts the covered volume in exact integer units and certifies only if it is full; `strips_cover.py` version 2 requires full coverage, a positive bound and a target interval, and exits 1 otherwise; `run_b3_controls.sh` plants a strip across the zero and rebuilds the reviewer's mutant: both refused. |
| A dead line in `g3_controls.py`; no archived output for the float-against-Arb comparison at the centre | yes | noted; the comparison is in the review (`verify_b2_output.txt`, agreement 7.7e-16). |
| The bracket of my N = 1e7 refinement started at 1.944 | yes: the run returned no value | re-run with the bracket [1.940, 1.946]; see `../RESULT.md`. |

None of these changes a number: the strips certified before the fix all print full coverage (the fraction is an exact sum
of powers of two), and the N = 1e6 disc was re-run with version 2 of the checker.

## Not covered by this review
Everything committed after `825b6ff`: `RESULT.md`, version 2 of the controls, the N = 1e6 strips, the estimate with more
branched primes. The owner's reading of the two arguments is still asked.

Written with AI assistance (Claude, Anthropic).
