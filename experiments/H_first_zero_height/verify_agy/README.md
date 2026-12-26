# Cross-family review of tracks C and H — producer's reading

`REPORT.md` and the files beside it were written by Gemini 4 Carbon (High) through the Antigravity CLI, on commit
b8cd14d, in an isolated worktree, without network. They are copied unchanged; two binaries and a regenerable table
(r3_200000.txt) are not copied. The one file added by the producer is `producer_confirm_m1_r0.025_M64.txt`.
The report is data. Written with AI assistance (Claude, Anthropic). No tier is set here.

## Confirmed by the reviewer with its own code
- Track C: the fcc tail bound is proved; the simple cubic certificate is reproduced digit for digit and six circle
  points agree with a 50-digit mpmath computation using its own r_3; the lattice-inversion sentence is correct and
  needs only the Cauchy product (not Hewitt–Williamson) for the negative direction.
- Track H: the Kac–Rice formula is derived and shown equal to the Jessen density; the sampler is audited (kernel
  homogeneous within a level, `trial` and `rotate` consistent, drift reset); plain Monte Carlo with 2e6 samples agrees
  with the level curves at 1.75 and 1.80; total density by the Jessen route 0.0522 +- 0.0004 on [1.55, 1.93].

## Findings, each checked by the producer with one command
1. **A mutant of the Rouché checker survives every control of track C**: evaluating L and the tail at the right edge of
   the disc instead of the left. Checked: on the simple cubic disc of radius 0.025 with 64 samples the correct script
   refuses (`../../C_cubic_frontier/out/k5_planted_r0.025_M64.txt`, exit 1) and the mutant prints CERTIFIED
   (`producer_confirm_m1_r0.025_M64.txt`). The shipped script is correct (left edge); the control set was incomplete.
   New control K5 for track C: this planted run must fail. Same weakness in track D's checker, not yet controlled.
2. **Rounding in the wrong direction**: the dominance abscissa of the simple cubic sum is 2.289517, not "2.2895".
   Checked by a float sum: the sum over n >= 2 at 2.2895 is 6.00016 > 6. Correct statement: sigma*_sc <= 2.28952,
   inversion absolutely convergent for m >= 4.57904.
3. **`analyse2.py` did not follow the frozen rule** (round-1 values kept for sigma <= 1.75; the script kept them up to
   1.80). Fixed; old output kept as `../out2/analysis_before_review_fix.txt`. Changes: log10 H(1.80) 3.10 -> 3.09,
   log10 H(1.75) 2.34 -> 2.33, total 0.04831 -> 0.04841 (the reviewer computed 0.04839; the script prints 0.04841). No verdict changes.
4. Control K2 compared a mean over three slightly different radii with a count at one radius. With the rescaling the
   reviewer finds 3.447e-4 against 3.755e-4 +- 0.14e-4 (2.25 standard errors, 8 %): passes under the frozen rule
   (25 %), less comfortably than printed. Not recomputed by the producer.
5. The total 0.0483 is 7.5 % below the reviewer's Jessen value 0.0522; the reviewer attributes it to the noise of three
   seeds at 1.55.
6. Wording: "out of reach of any direct search" states a statistical expectation as a fact. Corrected in RESULT.md.
   "Poisson reading" in the PREREG is the wrong name for a mean return time (the PREREG is not edited).

## Not covered by the review
Mutants of the sampler (task H(e): **not run**); plain Monte Carlo at 1.85 and beyond (out of budget); truncation
control at the round-2 radius or beyond 1.85; the float optima; the literature; track D.
