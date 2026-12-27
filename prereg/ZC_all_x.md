# Preregistration — track ZC: zinc blende and CuAu above rock salt at every screening (27 Dec 2026)

Producer: Claude Code (written with AI assistance). Frozen before the computation. No tier is set by an AI.
Origin: bets B1 and B6 of track Z (grid only, x from 0.2 to 60) and the feasibility table of their verifier
(`experiments/Z_four_bets/verify_agy/REPORT.md`, section A4), which is not checked by us. Method: the three-piece
certificate of track W (`experiments/W_valency_followup/w1_certificate_v2.py`), adapted to two new pairs.
Prior work: Leunissen et al. 2005 and Hynninen et al. 2006 report CuAu and zinc-blende-type structures as not stable
in their phase diagrams (numerical, selected screenings); we know of no certificate for all screening lengths.

## Setting
Point charges +1 and -1, pair energy q q' exp(-x r)/r, nearest-neighbour distance 1, energy per ion e_X(x).
Zinc blende: two fcc lattices shifted by a quarter of the cube diagonal. CuAu: fcc sites, charge alternating from one
(001) layer to the next, four-ion cell with c/a = 1.

## Frozen predictions
- **ZC-1**: F1(x) = e_ZnS(x) - e_NaCl(x) > 0 for every x >= 0, certified in ball arithmetic on [0, 2] (Ewald sums,
  boxes of width 1/1000, at most 3 bisections), on [2, 8] (shell sums of exp(x) F1) and on [8, infinity) (first shell
  against all negative terms).
- **ZC-2**: the same for F2(x) = e_CuAu(x) - e_NaCl(x).
- Failure of either: one undecided box, or a non-positive bound on [8, infinity). Estimate: both hold (margins at
  x = 0 are about 0.055 and 0.077 against 0.0076 for the certificate of track W, which closed).
- Not attempted: CuAu against zinc blende (their first shells cancel, the method needs another normalisation), the
  equal-density comparisons, other c/a.

## Controls (all run before the certificate; exit code 1 if one fails)
- C1: F1(0) and F2(0) against the verifier's values 0.054754771 and 0.076598616 (9 digits), and first shells
  (ZnS: 4 opposite at 1, 12 like at sqrt(8/3); CuAu: 8 opposite and 4 like at 1, 6 like at sqrt 2).
- C2: Ewald splitting 1.0 against 1.3 at x = 0, 1, 2 (difference below 1e-12).
- C3: shell sums against Ewald sums at x = 2, 5, 8, within the stated tails (two independent routes).
- C4: each tail bound against an actual remainder.
- C5 mutant: without the reciprocal sums, C1 fails.
- C6 mutant: planted sign change (F - F(1)) is not certified on [0.9, 1.1].
- C7: the script run on the pair NaCl/CsCl reproduces D(0), D(1) of track W.
