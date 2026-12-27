# Track ZC — result: zinc blende and CuAu lie above rock salt at every screening (27 Dec 2026)

Producer: Claude Code (written with AI assistance). Preregistration: `prereg/ZC_all_x.md` (tag `prereg/ZC`), frozen
before the computation. Outputs: `zc_controls_output.txt`, `zc_output.txt`; every number below is copied from them.
**Not yet verified by another model family.** No tier is set by an AI.

## Verdicts
- **ZC-1: held.** e_ZnS(x) - e_NaCl(x) > 0 for every x >= 0. Piece 1 ([0, 2], Ewald): 2000 boxes, none bisected, smallest
  lower bound 3.3343e-02. Piece 2 ([2, 8], shell sums of exp(x) F): 6000 boxes, smallest lower bound 2.4524e-01.
  Piece 3 ([8, infinity)): exp(x) F >= 1.000000 - 0.156991 - (tail 4.09e-107) >= 0.843009.
- **ZC-2: held.** e_CuAu(x) - e_NaCl(x) > 0 for every x >= 0. Piece 1: 2000 boxes, smallest lower bound 4.4350e-02.
  Piece 2: 6000 boxes, smallest lower bound 3.2640e-01. Piece 3: >= 1.000000 - 0.168311 - (tail 1.49e-117) >= 0.831689.

## What follows, if this survives review
With the certificate of article 4 (CsCl below NaCl for every x), at equal contact and for every screening length:
CsCl < NaCl < zinc blende and CsCl < NaCl < CuAu (four-ion cell, c/a = 1). By the linearity argument of track Y (as
corrected: non-zero positive measure, absolutely convergent sums), the same order holds for that whole family of
potentials, including inverse powers above 3. This is a statement about point charges on fixed lattices only.

## Controls (25 of 25 pass in the final run)
C1 first shells and F(0) against the verifier of track Z (0.0547547706222 vs 0.054754771; 0.0765986158956 vs
0.076598616); C2 two Ewald splittings agree to 1e-59; C3 shell sums against Ewald sums at x = 2, 5, 8; C4 tails against
actual remainders; C5 and C6 mutants detected (planted sign change: 813 and 814 boxes undecided); C7 the same code on
NaCl/CsCl gives D(0) = 0.0075550892189031 and D(1) = 0.0069283596374782120, as in track W.

## Failed runs, kept
- Run 1 (`*_run1_failed.txt`): the script stopped on an assertion. With the Ewald real-space cut at 10 the tail bound
  for zinc blende was useless (0.6727) and the control at R = 8 was undefined: the bound uses cubic cells, which are
  large for this structure. Design error. Cut raised to 14 (tail bound 2.629e-15); no prediction was changed.
- Run 2 (`*_run2_failed.txt`): control C4 failed because it obtained the remainder by subtracting two sums, and the
  terms (about 1e-63) were lost in the rounding. Design error of the control. The remainder is now summed directly.

## Limits
- Tail bounds and the monotonicity of each Ewald term in x are those of track W; they were reviewed there, not again
  here for the two new structures (cell volumes, numbers of translates, reciprocal weights are new and unreviewed).
- CuAu against zinc blende is not certified (their first shells cancel). Equal density is not treated. One c/a only.
- No finite-size ions, no temperature, no other competitor structure.

## Verification request
Check the lattice data of zinc blende and CuAu (real shells, reciprocal points and weights, tail constants), recompute
F at a few x by another method, write mutants of your own, and re-run the certificate.

## Corrections after cross-family verification (27 Dec 2026)
Verifier: agy (Gemini family); report in `verify_agy/REPORT.md` (machine paths replaced by markers, nothing else changed;
it also covers work of another repository). Verdict for ZC-1 and ZC-2: **accept with corrections**. The verifier rebuilt
the four structures from their unit cells (all shells and reciprocal weights match), recomputed F at ten values of x by
theta functions (agreement below 4e-57), checked the tail bounds, the monotonicity and piece 3 by hand, re-ran the
certificate (output identical byte for byte) and judged the paragraph "What follows" justified. It also says that the
ordering itself is textbook or folklore (Madelung constants; Leunissen 2005, Hynninen 2006) and that only the
certificate for every x is likely new. The text above is left as first written. Its findings, all on the controls:
1. Three of its seven mutants passed all 25 controls: Ewald tail set to zero; tails dropped in the assembly; signs of
   zinc-blende shells flipped for 20 < r <= 30. Reason: C4 did not test the reciprocal tail nor call the assembled tail,
   and no control tests the outer shells of the shell route beyond the tails. Version 2 of the script adds C8
   (reciprocal tail against an actual remainder, assembled tail non-zero; `zc_controls_output_v2.txt`, 27 of 27 pass).
   **Still open:** no control would catch a tail dropped inside `certify`, nor a wrong sign in shells 20 < r <= 30.
   The verifier's independent recomputation covers the values, not these two code paths.
2. C1 and C2 compare midpoints of balls, not upper bounds (harmless at this precision; not changed).
The certificate lines of the script are unchanged between version 1 and version 2.
