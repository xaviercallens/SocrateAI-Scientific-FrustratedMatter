# Cross-family verification of tracks M and E (25 December 2026)

Verifier: agy (Gemini Carbon, High), in an isolated worktree, at commit `0ba0735`, with the brief "you did not write this, try
to refute it; no commit, no push, no pull request". Its report is `REPORT.md`, copied unchanged (it already writes paths as
`<repo>/`; in it `<repo>/verify_agy_ME/` is this folder). Its build products and logs are not copied. Track S was not
submitted. No tier is set by this report or by this note. Written with AI assistance (Claude Code, the producer).

## What the verifier confirmed with its own code
- M: the lattice-point count, the 109 exact zeros among b_1..b_2000, A(N) to 1e7 recomputed in exact rationals (largest
  relative gap with the producer's printed values 4.3e-13), the decade slopes, M2, M3, and that M4 cannot run as preregistered.
- E: the three certificates re-run (same boxes, same bounds), and 61 points per crystal recomputed by two other methods
  (largest gap with Arb 1.3e-26); the crystals; the Madelung controls; proofs 1 and 3.

## What it found, each confirmed by the producer with a separate command
| # | Finding | Producer's check | Effect on a verdict |
|---|---|---|---|
| 1 | M grid: the first decade has 6 points after de-duplication, so the slope column of `out/run_nacl_1e7.txt` is not over one decade for n < 100 (row 18 compares A(18) with A(1)) | read the file and `main.rs` lines 47-53: confirmed | none: every quoted slope is at a power of ten, where the ratio is 10 |
| 2 | M: the general sentence on Hewitt–Williamson in `RESULT.md` says "least" for "infimum", omits "by a positive constant" and the condition sigma >= sigma_a(Z) | read: confirmed | none for NaCl (sigma_a = 3/2 < 1.752); wording corrected in the addendum |
| 3 | M: two diagnostic lines missing from `out/controls.txt` | not re-run by the producer | none |
| 4 | E, proof 2: the displayed step "1.07 x 16.5 x exp(-pi) < 0.76" is false as printed (0.76294) | mpmath: 0.762941...: confirmed | none: the bound used is 2 (N+1)^(3/2) exp(-pi N); corrected in the addendum |
| 5 | E: "all within 1.7e-6 of 1.3" should be 1.8e-6 | 1.3000017438616072 - 1.3 = 1.744e-6: confirmed | none |
| 6 | E: when certification fails, the script prints "undecided at width 1e-6" for boxes that are certified positive | read lines 118-127: confirmed | none on a verdict (exit code and RESULT line are right); labels to fix |
| 7 | E mutants: dropping the whole dual sum is caught by `controls.py` but not by the sign runs; deleting shells 8 to 60, or replacing the box enclosure by a point value, passes `controls.py` and the sign runs | leading deleted term recomputed: 5.7e-12 at s = 1/2, below the 1e-9 tolerance: confirmed for the second; the third not re-run | **the controls are weaker than stated**: they do not test the enclosure on boxes, and their tolerance is far above the ball radius |

## What this changes
- No verdict changes. The corrections of items 2, 4, 5 are dated addenda in the two `RESULT.md` files.
- Item 7 is owed work: an enclosure control on boxes (the value at each end must lie in the box value) and a tolerance tied
  to the reference accuracy. Until it is done, the sentence "all controls ran" must be read with this limit.
- Not checked by the verifier: the certificates of article 1 used for the right-hand end, the interval ]1/2 ; 0.501[, the
  primary text of Hewitt–Williamson, tracks F and S.
