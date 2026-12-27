# Track Y — result (27 Dec 2026)

Producer: Claude Code session (written with AI assistance). Protocol: `prereg/Y_mixture_family.md` (hash in
`PREREG.sha256`, committed before the run). **No tier is set by an AI. Not verified by another model family yet.**
Numbers copied from `y_output.txt`. The first run is the only run; nothing was re-fitted.

## Statement
Let phi(r) = integral of exp(-k r)/r dmu(k), mu a positive measure on k > 0 (equivalently, r phi(r) completely monotone),
with absolutely convergent lattice sums. With equal and opposite point charges and the same nearest-neighbour distance,
E_NaCl[phi] - E_CsCl[phi] = integral of D(k) dmu(k) > 0, where D is the screened-Coulomb difference certified positive
at every screening in article 4, Section 3. **So CsCl is below NaCl for the whole family, not for one screening length.**
Members: any positive mixture of screening lengths; exp(-k r)/r^p, p >= 1; the inverse powers r^(-p), p > 3.
Proof: Tonelli (all terms of the absolute sums are positive) and positivity of D. One line; an elementary corollary.

## Frozen predictions
| Prediction | Outcome | Verdict |
|---|---|---|
| Y1: direct sums of r^(-p) equal the integral of D(k) k^(p-2)/Gamma(p-1), relative 5e-6, p = 6, 9, 12 | relative differences 1.1e-10, 3.0e-16, 3.7e-15 | **held** |
| Y2: D_p > 0 for p = 3.5, 4, 5, 6, 9, 12, 24 | 0.0685, 0.0884, 0.1347, 0.1881, 0.3686, 0.5417, 0.9064 | **held** |
Producer's estimates made before computing: D_6 in [0.15, 0.25] (0.1881), D_12 in [0.50, 0.58] (0.5417), D_24 about 0.90
(0.9064): all three right.

| p | D_p, direct sum to R = 400 | D_p, integral | error bar of the piece [0, 0.2] |
|---|---|---|---|
| 3.5 | 0.06849503 | 0.06849336 | 4.1e-05 |
| 4 | 0.08835127 | 0.08835118 | 1.0e-05 |
| 5 | 0.13465404 | 0.13465404 | 5.1e-07 |
| 6 | 0.1880503998 | 0.1880503998 | 2.0e-08 |
| 9 | 0.3685505185 | 0.3685505185 | 4.8e-13 |
| 12 | 0.5417284589 | 0.5417284589 | 3.9e-18 |
| 24 | 0.90638378 | 0.90638378 | 2.5e-41 |
Unit: energy per ion, charges 1, contact distance 1; D_p tends to 1 as p grows (8 neighbours against 6).

## Controls (all passed on the first run)
C1 single-pair identity (relative 4.4e-16); C2 the three published bounds of the certificate, tested as 13 inequalities at 11 values of k (for example D(0.2) =
0.00752876, e^8 D(8) = 0.37461, e^40 D(40) = 0.99466); C3 shell counts of both crystals; C4 mutant with Gamma(p): Y1 fails
as it must; C5 D_60 = 0.999464.

## Limits
- Floating point, not a certificate. The positivity for the family rests on the certificate of article 4 (tier proposed
  there, reviewed by a second family) and on a one-line argument that nobody else has read.
- The direct sums at p = 3.5 and 4 have a truncation tail that is not bounded here; they agree with the integral within
  its error bar, which is all that is claimed.
- 1 < p <= 3: conditionally convergent sums; the integral defines a screened limit; not checked.
- Outside the family: hard cores, brush repulsion (the model of [S] has one), unequal charges, non-pairwise terms, finite
  temperature. **For the experiment of [S] this says only that changing the screening law, within pairwise potentials of
  this class, cannot by itself put NaCl below CsCl at equal contact.**
- Literature not searched for this statement. Lattice sums of inverse powers for ionic crystals are classical
  (Born, Madelung, Lennard-Jones and Ingham); the statement may well be known. Nothing is called new.

## Tier proposed and verification request
X for the producer's table (floating point) and C for the argument, as corrected below. **Request**: check the argument (is absolute convergence
needed where I say; is the class stated correctly), recompute D_p for three values of p with another code, and judge
whether the sentence about [S] is supported.

## Corrections after cross-family verification (27 Dec 2026)
Verifier: agy (Gemini family), report copied in `verify_agy/REPORT.md` (machine paths replaced by markers, nothing else
changed). Verdict: **accept with corrections**. Every number of the table was reproduced, and the verifier certified
D_p in ball arithmetic by an independent method (theta functions), e.g. D_4 = 0.0883511909, D_6 = 0.1880503998. I
checked each finding below by reasoning before accepting it. The text above is left as first written, except the two
sentences replaced in "Controls" and "Tier proposed".
1. **The class was stated too widely.** "Any positive mixture of screening lengths" is wrong: a mixture that puts too
   much weight on long screening lengths has divergent lattice sums (for example dmu = dk on (0, 1)). Correct statement:
   mu is a non-zero positive measure on k > 0 with integral over (0,1] of k^(-2) dmu + integral over (1,inf) of
   exp(-k) dmu finite. Every finite mixture qualifies. In exp(-kappa r)/r^p the screening kappa must be > 0.
2. **The argument is Tonelli then Fubini**, not Tonelli alone: Tonelli on the absolute values gives integrability,
   Fubini exchanges the signed sum and the integral.
3. "Equivalently, r phi(r) completely monotone" is inexact: complete monotonicity also allows a pure Coulomb part
   (an atom at k = 0), which the convergence condition excludes.
4. The count "twelve" was wrong (corrected above).
5. **Tiers**: the producer's table is floating point, so X, not B (the verifier's own table is in ball arithmetic);
   the argument is a hand proof, so C, not L. No tier is set by an AI.
6. The sentence about [S] was judged supported. On prior art the verifier says the statement is "very likely known or
   considered folklore" (classical lattice sums of inverse powers; no reference checked). Nothing is called new.
Not checked by the verifier: the upstream certificate of article 4 was not re-run; 1 < p <= 3 not examined.
