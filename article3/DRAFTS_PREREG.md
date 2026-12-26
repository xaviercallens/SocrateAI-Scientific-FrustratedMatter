# Article 3 — three preregistration DRAFTS, not frozen (25 December 2026)

Written with AI assistance (Claude Code). **Drafts for the owner: nothing below is frozen, hashed or run.** A draft becomes
a preregistration when the owner edits it, a sha256 is taken and it is committed before any computation. Thresholds marked
[owner] are his to set; my proposals are given so that he has something to strike out.

## Draft A — a stability index from the first three shells
- Object: for a charged crystal with shell data (n1, a1), (n2, a2), (n3, a3), on the vertical line of the two-term zeros
  (real part sigma_2 where |a1| n1^(-sigma) = |a2| n2^(-sigma)), the ratio
  rho = |a3| n3^(-sigma_2) / (|a1| n1^(-sigma_2)).
  By Rouché on a small disc around each two-term zero, rho small enough forces one zero of the three-term sum nearby.
  The exact constant is to be derived before freezing (it depends on T2 and on the disc radius), and written here.
- No threshold is tuned on ZnS and CsCl. The index is computed for both and reported; it is not a test.
- Prediction to freeze [owner], proposal: over the new crystals of draft B, the fraction of zeros in the band decreases
  when rho increases (rank correlation below -0.5 [owner]). Falsified otherwise.
- Known weakness: three shells may not be the right truncation; a fourth shell can be larger than the third.

## Draft B — out-of-sample alignment: cuprite, perovskite (three sites), wurtzite
- Frozen first: T2 and the phase (k or k + 1/2) for each crystal, from the signs and norms of its first two shells; the band
  (same half-width as F45); the window of heights (same as F45); the index rho of draft A.
- Then: certified zero lists by the F45 method, unchanged.
- Criteria, as in F45: per crystal, hypothesis supported if the binomial tail is below 1e-3 with band probability 0.2.
- Controls: ZnS and CsCl replayed must give 11 of 11 and 6 of 9; the wrong-period control of F45, including its known
  failure on CsCl, reported as it comes.
- My estimate before any computation, to be recorded: [to be written by Claude before the run, after rho is computed and
  before any zero is seen].

## Draft C — SiC polytypes 3C, 6H, 4H, 2H (ideal structures, point charges)
- Step 0, blocking: literature (Madelung constants of polytypes; any statement on zeros), and the four structures written
  with exact rational coordinates.
- Witness: 3C must reproduce zinc blende, 2H must reproduce the ideal wurtzite of F48, to the digits of those rounds.
- Quantity: the lowest certified zero-free abscissa U for each polytype, same method and same budget for all four.
- Prediction to freeze [owner]: U is monotone in hexagonality (0, 1/3, 1/2, 1). Proposal for the reading: "monotone" is
  declared only if consecutive differences exceed the step of the ladder; otherwise "not resolved".
- What a positive result would not show: that the true abscissa is monotone (U is only an upper bound).
- Budget: unknown for 8- and 12-atom cells; a trial at a small node cap is run first and may not be turned into a
  prediction (lesson of F48).
