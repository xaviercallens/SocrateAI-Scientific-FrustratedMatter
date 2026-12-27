# Z preregistration: four quick bets on pair potentials (half of a series of eight), 27 Dec 2026

Author: Claude Code session (written with AI assistance). Frozen before any computation. No tier is set by an AI.
Method: eight short bets, each with a frozen prediction, a failure criterion and controls; then review by another model
family and choice of the three best. The four other bets (lattice sums in rank 24) are in the repository of the first
article, `experiments/L2_four_bets/PREREG.md`. Nothing will be called new without a literature search.

Notation: e_X(x) = one half of the sum over neighbours of q0*q*exp(-x r)/r for crystal X with nearest-neighbour
distance 1; x >= 0. Grid: x = 0.2 to 60 (step 0.05 up to 10, then 0.5), direct shell sums to R = 120. x = 0 is covered
only by the Madelung constants of NaCl, CsCl and zinc blende taken from the literature (1.747565, 1.762675, 1.638055).
Everything is floating point on a grid: at best tier X.

## B1 - equal contact: NaCl is below zinc blende at every screening
Prediction: e_NaCl(x) < e_ZnS(x) at every grid point, and exp(x) times the difference tends to 1 (6 against 4
neighbours). With track Y this gives CsCl < NaCl < ZnS for the whole family of positive mixtures. Fails: one grid point
with the wrong sign. Estimate: holds.

## B6 - equal contact: CsCl is below the CuAu (L1_0, c/a = 1) structure at every screening
Existing: [L] says CuAu is "un- or metastable" at contact, without numbers. Prediction: e_CsCl(x) < e_CuAu(x) at every grid
point; exp(x) times the difference tends to 2 (8 opposite against 8 opposite and 4 like). Also e_NaCl(x) versus
e_CuAu(x): I bet NaCl is below CuAu at large x (6 against a net 4) but ABOVE it somewhere at small x. Fails: wrong sign
for CsCl anywhere; the NaCl-CuAu part fails if there is no crossing on the grid. Estimate: first part holds; crossing 60 %.

## B2 - equal density: the order is exactly reversed, for the whole family
Existing: article 4, Section 5, floating point for x in [0.3, 20]: ZnS < NaCl < CsCl. So on that range this is a
counter-check, and it is said so. What is new in the bet: the extension to the whole grid and to inverse powers.
Prediction: with contact distances 1.0911 : 1 : 0.8660, ZnS < NaCl < CsCl at every grid point x in [0.2, 60], and for the
inverse powers p = 4, 6, 9, 12 computed directly. Fails: one wrong sign. Estimate: holds.

## B5 - the advantage of CsCl over NaCl grows with the exponent
Existing: track Y gives D_p for seven values of p > 3; the verifier gave D_1 = 0.0075551 (Madelung).
Prediction: p -> D_p is increasing on a grid p = 1.05 to 24 (41 points), from 0.0076 to 0.906, with D_p computed as the
integral of D(k) k^(p-2)/Gamma(p-1) (for p <= 3 this is the screened limit). Fails: one decrease. Estimate: holds.
Controls: D_3.5 and D_4 within 1e-6 of the verifier's ball-arithmetic values 0.0684934274 and 0.0883511909.

## Controls common to the four bets
Shell counts of each crystal (NaCl 6, 12, 8; CsCl 8, 6, 12; ZnS 4 opposite at 1, 12 like at sqrt(8/3); CuAu 8 opposite and
4 like at 1); D(x) of track Y reproduced at x = 0.2, 1, 2, 8 to 1e-7; a mutant (zinc blende with the sign of its second
shell flipped) must break B1 or the shell-count control.

## What positive results would NOT show
Grid only, no interval certificate; nothing at x in (0, 0.2); no hard cores, no temperature, equal and opposite charges
only; equal density without cores is not a physical constraint for colloids.
