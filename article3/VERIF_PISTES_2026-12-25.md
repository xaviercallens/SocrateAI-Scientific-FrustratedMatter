# Article 3 — verification of the three leads of 25 December 2026 (evening)

Written with AI assistance (Claude Code). "Article 3" is read as the physical continuation of the charged-crystal paper
(article 1, Zenodo 10.5281/zenodo.25485659). The leads are conjectures sent by the owner with "vérifier selon les
instructions". Sources checked: the rounds F44 to F48 of the repository `SocrateAI-Scientific-FrustratedOptimality`, read
tonight. Nothing was computed for these three leads. No tier is set; no second model family has read this.

## 1. "What selects the good crystals" — the rule is exact for two terms; the stability radius is the open part
- Checked by hand: a sum reduced to its first two shells, a1 n1^(-s) + a2 n2^(-s), vanishes exactly when
  (n2/n1)^s = -a2/a1. All its zeros are on one vertical line, at heights (arg(-a2/a1) + 2 pi k) / ln(n2/n1).
  Opposite signs: heights k T2. Equal signs: heights (k + 1/2) T2, with T2 = 2 pi / ln(n2/n1). This is the rule recorded in
  F44 (`experiments/F44_temoins/RESULT.md`), and it is indeed one line.
- Checked in the repository: F45 gives 11 of 11 zeros in the band for zinc blende (hypothesis supported) and 6 of 9 for
  CsCl (hypothesis refuted), on certified counts.
- **Warning on the proposed prediction** ("the radius separates ZnS from CsCl"): both numbers are known, so this is a fit
  to two points, not a prediction. It becomes a test only through lead 2. The index must therefore be defined from the
  first three shells alone, with no free threshold tuned on ZnS and CsCl. See `DRAFTS_PREREG.md`, draft A.

## 2. Out-of-sample test — possible, and still blind as far as I can tell
- F46 to F48 (cuprite, perovskite seen from its three sites, wurtzite) certify zero-free half-planes. I found no list of
  zero positions for these crystals in those folders (keyword search, not a full reading), so their alignment has not
  been looked at. The test is still blind for me.
- These three were not used to find the rule (F44 dates from before them and used scrambled witnesses, F45 used CsCl and
  ZnS). Correct.
- Cost: zero lists need the certified search of F45 run on new crystals (hours, not minutes).

## 3. Polytypes — the idea stands; one premise is inexact
- "F48 missed its prediction precisely there": not quite. The prediction F48 missed was about the search budget (it
  predicted that the target 2.15 would not be reached; it was, in 2.5 million nodes). It says nothing about stacking. A
  later commit also withdrew the claim that ideal wurtzite is "the tightest case".
- The SiC series (3C, 6H, 4H, 2H; hexagonality 0, 1/3, 1/2, 1) is not in either repository. Needed first: the ideal
  structures (positions, charges), a literature check on Madelung constants of polytypes, and the dominance bound for
  cells of 8 and 12 atoms, whose cost is unknown.
- The question "is the zero-free half-plane monotone in hexagonality?" compares four certified bounds, each of which is
  only an upper bound on the true abscissa. A monotone list of bounds would not prove a monotone abscissa. Draft C says so.

## What can enter an article today
Only what a verifier has accepted (rule 4 of this repository): tracks M and E, cross-checked by agy on 25 December
(`experiments/VERIFY_agy_M_E_2026-12-25/`). Track S is not cross-checked. The three leads above are not started.
