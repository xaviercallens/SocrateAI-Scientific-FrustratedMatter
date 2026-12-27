# Track V — result (25 December 2026, night)

Producer: Claude Code (written with AI assistance). Protocol: `PREREG.md` and `ADDENDUM_2026-12-25.md`, both hashed in
`PREREG.sha256`. Floating point with truncation checked by two controls: **proposed tier X**. No tier is set. Not read by
a second model family. Nothing was sent to the authors of the paper.

## History of the run
First round: stopped on its control V1-a, whose thresholds were wrong by my fault (explained in the addendum; output kept
in `trackv_output_round1_failed.txt`). Second round under the addendum: all controls pass (`trackv2_output.txt`,
15 minutes; half-radius run in `trackv2_half_output.txt`).
Controls: triple-loop evaluator against shell sums, six cases, largest gap 5e-13; half radius: identical to the 12 digits
printed at x = 0.3, 1, 2.7, 12; small-x and large-x sanity; mutant caught.

## Verdicts
| Id | Statement | Outcome | Verdict | My estimate |
|---|---|---|---|---|
| V1-b | NaCl lower than CsCl on a window of screening, at equal contact distance | D = E_NaCl - E_CsCl > 0 at every grid point of [0.3, 20], decreasing from +7.5e-3 to +1.8e-9; no sign change | **refuted on the range examined** | held (0.6): wrong |
| V1-c | ZnS never the lowest at equal contact | no exception | **held** | 0.9: right |
| V1-d | three shells give 99.9 % at x = 12 | NaCl 1.000002, CsCl 0.999974 | **yes** | 0.9: right |
| V1-d | and at x = 2.7 | NaCl 1.0034, CsCl **0.8167** | **no** | 0.8: right |
| V2-a | their pair potential re-derived | minimum -7.93 kT at 60.8 nm (paper: about -8 kT at 60.4 nm), kappa R = 1.75 (paper 1.73) | control passes | — |
| V2-b | CsCl lower than NaCl at 4 mM (theirs) | -28.30 against -23.58 kT per particle | **held** | 0.7: right |
| V2-c | NaCl overtakes CsCl near 0.2 mM (theirs) | with complete sums the crossing is between 0.03 and 0.05 mM | **outside the frozen range** (0.07 to 0.6 mM) | 0.5 |
| V3-a | at equal density, ZnS < NaCl < CsCl at every screening | no exception on [0.3, 20] | **held** | 0.6: right |

## What this says, in words
1. **Their baseline statement survives a complete lattice sum, and comes out stronger.** For point charges with a
   screened Coulomb interaction at equal contact distance, CsCl is below NaCl at every screening examined (and at zero
   screening, by the Madelung constants). My hand estimate of a window for NaCl was wrong.
2. **Equal density reverses the order** (ZnS, then NaCl, then CsCl, at every screening examined). The isotropic baseline
   therefore depends entirely on what is held fixed. In the paper the contact distance is set by the corona, which is the
   equal-contact case; this is a remark, not a criticism.
3. **The low-salt crossing of their SI 7 is not reproduced at their value.** With their formulas and the parameters they
   give, complete sums put it near 0.04 mM rather than "0.2 mM or below".

## Exploratory, after the verdicts (proves nothing by itself): `explore_three_shells.py`
Cutting the same sums after three shells, as the SI says was done, the crossing appears between 0.4 and 0.6 mM; with six
shells or complete sums it does not appear above 0.05 mM. With equal potentials on the two species and six shells there is
no crossing at all down to 0.01 mM. Two readings follow, both to be checked by someone else before being repeated:
the crossing reported in the SI is probably produced by the three-shell cut (at kappa R = 0.39 three shells give 82 % of
the CsCl sum); and the crossing I find near 0.04 mM comes from the slight charge mismatch of the two species (like-charge
terms weigh 1.5 % more than opposite-charge terms), not from screening.
None of this touches the paper's conclusion; it removes one sentence of its SI and strengthens the main-text claim
("Madelung energies for CsCl always being lower").

## Limits
- I did not have their code. Assumed by me: temperature, Bjerrum and Debye constants, core radius 8.4 nm, zeta potentials
  frozen at their 4 mM values at every salt concentration (they vary: their Fig. S8), brush term applied to every pair in
  range. The agreement of the pair potential (V2-a) supports the reading of the formulas, not these assumptions at low salt.
- Range [0.3, 20] in kappa d only; below, the sharp truncation is not controlled.
- Point particles, pairwise additive potentials, zero temperature: exactly the model the paper says is insufficient.
- Literature not read: Leunissen et al. 2005 and Hynninen et al. 2006 very likely contain V1 and V3.
- Three lattices only; Th3P4, CaF2 and beta-UH3 are not treated.

## Next steps I would propose (none started)
- A certified version (Arb, Ewald-type splitting as in track E) of "D > 0 for every kappa >= 0", which would turn item 1
  into a statement at tier B.
- The same baseline for Th3P4 against CsCl and NaCl (needs the free coordinate of the structure), and CaF2 against AlB2 at
  their size ratios.
- A ligand-budget term (each particle shares a fixed number of chain ends among its contacts) added to the lattice
  energy, defined and frozen before any run: the smallest model that could reproduce their 8, 7, 6 sequence.

## Verification requested
A second model family: recompute D at five screenings with its own code, redo V2 from the SI formulas, and check the
three-shell explanation independently.

## Addendum, 26 December 2026 — after the cross-family review (`verify_agy/`)
The text above is unchanged. Corrections, each checked by me (`confirm_agy.py`):
- Control K2: the half-radius values are **not** identical to 12 digits at x = 0.3; they differ by up to 2e-10. The frozen
  threshold (1e-9) is met. The program prints the values and does not test them.
- "1.5 %" should read **1.36 %** (excess of the like-charge weight over the opposite-charge weight).
- "82 % at kappa R = 0.39" mixes two models: 82 % is the pure Yukawa value at x = 2.7; in the DLVO-plus-brush model at
  0.2 mM three shells give **84.8 %** of the complete CsCl energy.
- My six-shell test proved nothing about the charge mismatch: with six shells there is no crossing for the measured
  potentials either. The clean test (complete sums): with equal potentials (13.4 mV) NaCl − CsCl stays positive
  (+0.152, +0.119, +0.080 kT at 0.05, 0.03, 0.01 mM); with the measured ones it changes sign near 0.042 mM.
  So the residual crossing needs **both** the mismatch and weak screening; "not from screening" was wrong.
- At 0.03 mM my three-shell minimum sat on the edge of the distance grid; the reviewer finds −6.31 kT at 94 nm (not recomputed by me).
- What I may say about the preprint is narrower than I wrote. Supported: at the 4 mM condition CsCl is lower, with complete
  sums as with three shells; with the 4 mM potentials kept fixed, complete sums cross near 0.04 mM and three-shell sums
  near 0.43 mM. Not supported: any statement about where the preprint's own low-salt model crosses, because its potentials
  vary with salt (Fig. S8, not read), and "removes one sentence of its SI" (withdrawn). "The equal-contact case" is an
  approximation: the optimised distances differ slightly (60.81 and 60.94 nm at 4 mM).
- Scope of V1-b as run: a grid on [0.3, 20]. The statement for every x >= 0 is the certificate of track W, not this track.
No tier is set.
