# Article 3 — PREREG A+B: does the two-shell beat order the zeros of crystals not used to find the rule?

Frozen 25 December 2026 (night), before any scan of cuprite, perovskite or wurtzite. Written with AI assistance (Claude
Code). The owner wrote "fige" after reading `DRAFTS_PREREG.md`; where the drafts left a threshold to him, the proposal of
the draft is taken, and this is said. Never edited afterwards; dated addenda only. Stage X (floating point): proposed tier
X at best. No tier is set by the producer.

## Known before writing (declared)
The first shells of the five new cases (`ab_analyse.py index`, identical to the outputs of F47 and F48 in the other
repository); their certified zero-free abscissas (F46 to F48); the F45 results for zinc blende (11 of 11) and CsCl (6 of 9).
No zero of the five new cases has been seen by me: none is listed in the folders I searched.

## Frozen quantities (computed from the first three shells only; printed by `ab_analyse.py index`)
| case | T2 | zeros expected near | rho |
|---|---|---|---|
| cuprite seen from O | 4.8358867036 | (k + 1/2) T2 (equal signs) | 1.2388 |
| perovskite seen from A | 15.4962416778 | k T2 | 0.3058 |
| perovskite seen from B | 5.7192017348 | k T2 | 1.3912 |
| perovskite seen from O | 9.0647202837 | k T2 | 1.5000 |
| ideal wurtzite seen from Zn | 6.4059929778 | k T2 | 0.0796 |
rho = |a3| n3^(-sigma_2) / (|a1| n1^(-sigma_2)), sigma_2 being the abscissa of the two-term zeros. In sample, not a test:
zinc blende 0.70, CsCl 4.00.
Rouché constant, derived as the draft required: on a disc of radius 0.1 T2 around a two-term zero, the two-term sum is at
least 1 - exp(-0.2 pi) = 0.467 times its first term on the circle; so a three-term zero is guaranteed in the band when
rho (n3/n1)^(0.1 T2) < 0.467. **Zinc blende (rho = 0.70) does not satisfy this and is aligned all the same**: the
sufficient condition does not explain the in-sample data. It is recorded, not used as a criterion.

## Method (that of F45 stage X, unchanged)
Scanner `zeroscan/` (the F45 scanner with the five kinds added; their first coefficients checked against F47 and F48).
Scan of |Z| on the grid 0.025 x 0.02, N = 100000 (450000 for wurtzite, same radius as zinc blende); Newton from each local
minimum; each zero re-evaluated at 4N and kept if |Z| < 1e-3.
Windows: sigma from 1.55 to the certified zero-free abscissa (cuprite 2.10; perovskite A 2.25, B 1.97, O 1.96; wurtzite
2.15); heights from 10 to 300.

## Criteria
- **B, per crystal** (as F45): x = kept zeros within 0.1 T2 of the expected heights, n = kept zeros.
  Supported if P(Bin(n, 0.2) >= x) < 1e-3; refuted otherwise; inconclusive if n < 8.
- **A**: Spearman correlation between rho and x/n over the new cases with n >= 8. Held if below -0.5 (proposal of the
  draft, taken). Inconclusive if fewer than 4 such cases. With at most five points this is a weak test, and said so.
- Negative control: the same zeros against the period T2 times the golden ratio; expected P > 0.01 (reported as it comes).
- Controls that must pass, otherwise no verdict: zinc blende and CsCl on the F45 windows give n = 11, x = 11 and n = 9, x = 6.

## My estimates, written before any scan
Wurtzite: supported (0.8). Perovskite A: supported (0.6). Perovskite O: supported (0.5; its shells 1, 2, 4, 8 share the
period). Cuprite: refuted or inconclusive (0.6). Perovskite B: refuted (0.6). Prediction A: held (0.55).

## What a positive result would not show
Completeness of the zero lists (no certified count, stage B of F45 is not run); anything beyond height 300; a mechanism.
