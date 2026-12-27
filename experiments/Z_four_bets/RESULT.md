# Track Z — result of four quick bets on pair potentials (27 Dec 2026)

Producer: Claude Code session (written with AI assistance). Protocol: `prereg/Z_four_bets.md` (hash in `PREREG.sha256`,
committed before the run). First run is the only run. **Floating point on a grid: tier X at best. No tier is set by an
AI. Not verified by another model family yet.** Numbers copied from `z_output.txt`.

| Bet | Prediction | Outcome | Verdict |
|---|---|---|---|
| B1 | equal contact: NaCl below zinc blende at every screening | 0 wrong sign on 297 grid points, x from 0.2 to 60; exp(x) times the difference goes from 0.0665 (x = 0.2) to 1.00000 | **held** |
| B6, first part | equal contact: CsCl below CuAu (L1_0) at every screening | 0 wrong sign; exp(x) times the difference from 0.1022 to 1.99976 | **held** |
| B6, second part | NaCl is above CuAu somewhere at small x | no sign change: NaCl is below CuAu on the whole grid (exp(x) times the difference from 0.0930 to 1.00000) | **failed** (I gave it 60 %) |
| B2 | equal density: ZnS < NaCl < CsCl on the whole grid and for p = 4, 6, 9, 12 | 0 wrong sign in either comparison; ordered at the four exponents | **held** (on [0.3, 20] this repeats article 4, Section 5) |
| B5 | D_p increasing in p on 41 values from 1.05 to 24 | no decrease; from 0.00815 (p = 1.05) to 0.906 (p = 24) | **held** |

## What the bets add up to, if they survive review
At equal contact the grid gives **CsCl < NaCl < CuAu and NaCl < ZnS** at every screening tested. By the linearity
argument of track Y, each inequality that holds for all x extends to every positive mixture of screened Coulomb
potentials with convergent sums. At equal density the order of the three classical structures is exactly the reverse,
ZnS < NaCl < CsCl, on the whole grid and for the four inverse powers. The gap between CsCl and NaCl at equal contact
grows with the exponent: the Coulomb case p = 1 is the one where the two are closest (0.0076 against 1 at large p).
Equal-density values for inverse powers (energy per ion, NaCl contact = 1): p = 4: -2.7613, -1.9316, -1.4251;
p = 6: -4.2576, -2.3942, -1.5302; p = 9: -7.0941, -2.7623, -1.4282; p = 12: -11.1570, -2.9115, -1.2127 (ZnS, NaCl, CsCl).

## Controls
Shell counts of the four crystals; D(x) of track Y at x = 0.2, 1, 2, 8; D_3.5 = 0.0684934275 and D_4 = 0.0883511909
against the verifier's ball-arithmetic values of track Y (within 1e-9); mutant (second shell of zinc blende flipped):
caught by the shell-count control and breaks B1 (`z_mutant_output.txt`). All passed on the first run.

## Limits
- A grid is not a proof: nothing between grid points, nothing for x in (0, 0.2), nothing beyond 60 except the stated
  limit. The family statement needs "for all x", which only CsCl against NaCl has (certificate of article 4).
- At x = 0 only literature Madelung constants; no CuAu constant was used.
- B5 below p = 3 is a screened limit (integral), not a convergent sum; the small-x piece uses D(0) from the verifier of
  track Y and a quadratic model on [0, 0.2].
- CuAu here is the ideal L1_0 with c/a = 1 at contact; the literature's CuAu phase appears under compression, a different
  constraint. "Un- or metastable at contact" [L] is consistent with the first part of B6 and is where it comes from.
- Equal density without hard cores is not a physical constraint for colloids (zinc blende wins by collapsing).
- No literature search. Coordination ordering of Madelung-type energies is textbook material; nothing is called new.

## Request for verification
Recompute the four comparisons with another code on another grid, including x below 0.2 by an Ewald or theta method;
say whether "for all x" can be certified for NaCl against ZnS and CsCl against CuAu with the method of article 4.

## Corrections after cross-family verification (27 Dec 2026)
Verifier: agy (Gemini family); report in `verify_agy/REPORT.md` (machine paths replaced by markers, nothing else changed;
the report also covers four bets of another repository). Verdicts: B6 accepted; B1, B2, B5 accepted with corrections.
The verifier recomputed everything by another method (theta functions and Ewald sums in ball arithmetic) at 219 values
of x from 0 to 60, **including x = 0 and 40 values below 0.2, which this run did not cover**: no wrong sign anywhere.
The text above is left as first written. What must be corrected in it:
1. B1 row: exp(x) times the difference is not monotone on [0, 60]; "goes from 0.0665 to 1.00000" gives its values at the
   two ends of the grid, not a monotone path.
2. B2: at p = 4 the printed E_NaCl = -1.931581 should read -1.931582 (truncation at R = 120; the order is unaffected).
3. B5: "the Coulomb case p = 1 is the one where the two are closest" holds for p >= 1 only; below 1 the gap keeps
   decreasing to 0 (verifier: D_0.5 = 0.002794). At p = 1.05, 87.8 % of our value came from the quadratic model on
   [0, 0.2], which the verifier's direct method confirms.
4. "What the bets add up to": the family statement applies only to inequalities proved for all x. At this date that is
   CsCl < NaCl only. The class is the one of track Y as corrected (non-zero measure, absolutely convergent sums). This
   run did not scan CsCl against NaCl on its grid; that inequality comes from article 4.
5. CuAu: "c/a = 1" means the four-ion tetragonal cell (c/a = sqrt 2 in the two-ion primitive cell).
Added by the verifier, not by us: the Madelung constant of this CuAu structure, 1.5943673628 (ball arithmetic); zinc
blende is also below CuAu at equal contact at the points it tested; all five inequalities look certifiable for all x
with the method of article 4, the equal-density CsCl/NaCl one being the hardest; a route to prove B5 for all p > 1
(D_p is the mean of exp(k) D(k) under a Gamma law, so it suffices that exp(k) D(k) be increasing). None of these is
checked by us yet. Tier: X for our grid; the verifier's points are in ball arithmetic. No tier is set by an AI.
