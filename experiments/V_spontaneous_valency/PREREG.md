# Track V — three leads next to Sbalbi et al., "Breaking symmetry in nanoparticle superlattices via spontaneous valency"
# PREREG, frozen 25 December 2026 (night), before any computation

Written with AI assistance (Claude Code). Opened on the owner's request ("three leads based on and close to their work").
Source read this time: the ChemRxiv preprint v2 (10.26434/chemrxiv.15000576), main text and SI section 7, from the PDF
supplied by the owner. Never edited after the freeze; dated addenda only. No tier is set by an AI. No contact with the authors.

## What the paper says that we use (quoted from the PDF)
- Equal-size pairs of oppositely charged polymer-grafted gold particles give CsCl-, Th3P4- and NaCl-type lattices as the
  particles get softer (coordination 8:8, 8:6, 6:6).
- SI 7: with a spherically symmetric pair potential V_T = V_E + V_AdG (screened Coulomb + brush repulsion), "calculated
  Madelung energies for CsCl [are] always lower" in their conditions (kappa R = 1.73 at 4 mM); "only when salt
  concentration is decreased to 0.2 mM or below (kappa R = 0.39) does the Madelung energy of NaCl eclipse that of CsCl".
  The sums are said to converge "within 99.9% ... for a small number of shells (three)".
- Parameters given for the 16.8 nm core, 10 kDa pair at 4 mM: psi+ = 12.3 mV, psi- = -14.5 mV, L = 23 nm,
  sigma = 0.7 chains/nm^2; brush contact at 62.4 nm; well of about -8 kT at 60.4 nm.
Their conclusion (isotropic potentials do not explain NaCl; ligand rearrangement does) is not questioned here. The three
leads only re-do, with complete lattice sums, the isotropic baseline they compare against.

## Definitions
Point particles of charge +1 and -1 on the two sublattices; pair energy q q' exp(-kappa r)/r; E_L(x) = energy per
particle of lattice L with nearest opposite-neighbour distance d = 1 and x = kappa d (half the sum over the other sites).
Lattices: CsCl, NaCl (rock salt), ZnS (zinc blende). D(x) = E_NaCl(x) - E_CsCl(x); D > 0 means CsCl is lower.

## Lead V1 — the isotropic baseline at equal contact distance
Known before computing: at x = 0 the Madelung constants (1.762675 CsCl, 1.747565 NaCl, 1.638055 ZnS) give D(0) = +0.0076
per particle (CsCl lower); for large x the first shell dominates (8 against 6 contacts) and D > 0. A rough hand sum at
x = 2.7 (six shells, not trusted) suggested D < 0 there.
- V1-a (control): at x = 0.05 the three energies are within 2 % of -M/2 (M the Madelung constants above), and at x = 12
  within 1 % of the first-shell value. Failure stops the track.
- V1-b (mine, 0.6): D(x) < 0 on a window [x1, x2] with 0 < x1 <= 1.5 and 2.5 <= x2 <= 6, and D > 0 outside. Held if both
  crossings exist in these ranges and there are exactly two sign changes on [0.05, 20]. If D > 0 everywhere: refuted, and
  the paper's "always lower" is then a statement that holds at all screenings in this model.
- V1-c (mine, 0.9): ZnS is never the lowest of the three on [0.05, 20] at equal contact distance.
- V1-d (their convergence sentence): three shells give the sum within 0.1 % at x = 12 for NaCl and CsCl (I expect yes,
  0.9), and not at x = 2.7 (I expect no, 0.8). Reported for both lattices.

## Lead V2 — their SI 7 with complete sums
V_E(r) = (psi_i psi_j e^2/(kT)^2) (a^2/l_B) exp(-kappa (r - 2a))/r in kT, a = R + L, which is their formula with
Q = 4 pi eps psi a (1 + kappa a); V_AdG as printed in SI 7 for 2R <= r <= 2(R + L), applied to every pair in range.
Assumed by me (not in the PDF): T = 298.15 K, kT/e = 25.69 mV, l_B = 0.7135 nm, Debye length 0.3040/sqrt(I [mol/L]) nm,
R = 8.4 nm; like-charge terms use psi+^2 and psi-^2 on their own sublattices and the energy is the average of the two
species, as they say; zeta potentials kept at their 4 mM values at every salt concentration (they vary in reality:
their Fig. S8, which I cannot read numerically).
- V2-a (control): the pair potential has its minimum between 58 and 62.4 nm with depth between -4 and -12 kT at 4 mM
  (they report -8 kT at 60.4 nm). Failure: the formula was misread; stop V2.
- V2-b (theirs): at 4 mM, min over distance of the lattice energy per particle is lower for CsCl than for NaCl.
  I expect it holds (0.7).
- V2-c (theirs): lowering salt, NaCl becomes lower than CsCl (each at its own best distance) at some concentration c*.
  Held if c* lies between 0.07 and 0.6 mM (a factor 3 around their 0.2 mM). I expect 0.5: the fixed zeta potentials are
  a strong assumption. If no crossing exists down to 0.01 mM: reported as "not reproduced under my assumptions", which is
  not a refutation of the paper.

## Lead V3 — the same baseline at equal density
Soft coronas let the spacing adjust, so equal contact distance is not the only fair comparison. At equal number density
the contact distances are in the ratios d_CsCl : d_NaCl : d_ZnS = 1.0911 : 1 : 0.8660 (from the site densities
1.2990, 1, 0.6495 per d^3).
- V3-a (mine, 0.6): at equal density the order of energies is ZnS < NaCl < CsCl for every x in [0.05, 20] (x measured
  with the NaCl contact distance). Refuted by any exception.
- Reading if held: for point charges at fixed density the open lattices win at every screening, the opposite of the
  equal-contact case; which constraint applies to a soft corona is then the whole question. No verdict attached.

## Method
Signed shell counts by exact enumeration (integer coordinates, radius 160 lattice units for NaCl, 280 for the doubled
coordinates of CsCl and 280 for the quadrupled coordinates of ZnS), sums in double precision with math.fsum, tail
estimated by the integral 4 pi rho int_R^inf r exp(-kappa r) dr and printed; x from 0.05 to 20. Roots of D by bisection.
Controls beyond V1-a: (i) the same sums with the radius divided by 2 agree to 1e-9 at x >= 0.3; (ii) mutant: the
second shell of CsCl counted with the wrong sign must change D(2.7) by more than 0.05. Floating point with an estimated
tail: tier X at best.

## What a positive result would not show
Anything about the real particles (finite size, deformable coronas, many-body ligand budget: the paper's point), about
Th3P4, CaF2 or beta-UH3, or about novelty: phase diagrams of oppositely charged colloids with Yukawa interactions exist
(Leunissen et al. 2005, Hynninen et al. 2006, cited by the paper; not read by me).
