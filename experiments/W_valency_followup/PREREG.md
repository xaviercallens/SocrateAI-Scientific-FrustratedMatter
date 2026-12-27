# Track W — follow-up of track V: certified baseline, Th3P4 and fluorite, a minimal ligand-budget model
# PREREG, frozen 25–26 December 2026 (night), before any computation of this track

Written with AI assistance (Claude Code). Requested by the owner after track V. Source: Sbalbi et al., ChemRxiv
10.26434/chemrxiv.15000576 v2 (read). Never edited after the freeze; dated addenda only. No tier is set by an AI.
Known before writing: every number of track V (`../V_spontaneous_valency/RESULT.md`), and the hand reasoning written
below under W3. Nothing of this track was computed.

Common definitions: point particles, pair energy q q' exp(-kappa r)/r, contact distance d = 1 (nearest opposite
neighbours), x = kappa d, E_L(x) = energy per particle.

## W1 — a certificate for "CsCl is below NaCl at every screening" (equal contact)
Claim to certify: D(x) = E_NaCl(x) - E_CsCl(x) > 0 for every x >= 0.
Method (ball arithmetic, python-flint Arb), three pieces:
- [0, 2]: Ewald splitting of exp(-kappa r)/r = pi^(-1/2) int_0^inf t^(-1/2) exp(-r^2 t - kappa^2/(4t)) dt at t = eta^2.
  Real-space terms F(r, kappa) = [exp(-kappa r) erfc(eta r - kappa/(2 eta)) + exp(kappa r) erfc(eta r + kappa/(2 eta))]/(2r);
  reciprocal terms 4 pi exp(-(k^2 + kappa^2)/(4 eta^2))/(k^2 + kappa^2) summed over the dual points given by Poisson
  summation (NaCl: k = 2 pi m + pi (1,1,1); CsCl with cube side a = 2/sqrt 3: (2/a^3) times the sum over k = 2 pi m/a with
  m1 + m2 + m3 odd). The self terms are equal for the two lattices and cancel in D. Every term is positive and decreasing
  in kappa (from the integral form), so on a box [x1, x2] a lower bound of D is obtained with terms entering positively
  taken at x2 and terms entering negatively at x1. Tails: |F| <= erfc(eta r)/r <= exp(-eta^2 r^2)/r and the Gaussian
  factor of the reciprocal terms, bounded by a lattice-point count (number of points of a lattice of cell volume v and
  cell diameter delta with |p| > R is at most the volume integral over |y| > R - delta divided by v, the summand being
  taken at |y| - delta); the bounds are added to the balls.
- [2, 8]: direct shell sums of g(x) = exp(x) D(x); each term c exp(-x (r - 1))/r is monotone in x; same end-point rule;
  shells up to r = 40 and the same lattice-point tail bound.
- [8, inf): g(x) >= 1 - [sum over the finitely many shells with r <= 40 of the absolute values of the terms that enter
  negatively, taken at x = 8] - tail(8), every one of these being decreasing in x.
Controls (failure stops W1): the Ewald values of D at x = 0.3, 1, 2 agree with track V (`trackv2_output.txt`) to 1e-6
relative; D(0) = (1.762675 - 1.747565)/2 to 1e-6; the result is unchanged to 1e-12 when eta goes from 1.0 to 1.3;
mutant: dropping the reciprocal sum must break the first control; mutant: a planted sign change (D minus its value at
x = 1) must NOT be certified on [0.9, 1.1].
- **W1-P (mine, 0.85): the certificate closes** (every box decided positive, box width at most 1e-3, at most 3 levels of
  bisection). If boxes stay undecided: reported as such, no claim.
Tier this could support if a verifier accepts it: B for the range certificates, with the three short arguments above
(monotonicity, tails, large-x bound) to be read by a human.

## W2 — the same baseline for Th3P4 and for fluorite
Colloid picture: every particle of one species carries +1, of the other -1, whatever the stoichiometry (the charge is
compensated by the salt; with screening the sums converge). Energies per particle at equal contact distance, for
x in {6, 8, 10, 12, 14, 16} (the paper's conditions are near kappa d = 11 to 13).
- Th3P4: space group I-43d; Th on 12a (3/8, 0, 1/4), P on 16c (u, u, u) with u = 1/12 (the value at which the eight
  Th-P distances are equal). Coordinates written from memory of the International Tables: **control** — every Th has
  exactly 8 P at the contact distance, every P exactly 6 Th, 12 Th and 16 P per cubic cell. Failure stops this part.
- Fluorite CaF2 (8:4) against AlB2 (12:6, with c/a = 1.08, and 0.9 and 1.0 as variants), the lattice the paper says
  hard spheres would choose at its size ratios. Controls: coordination numbers 8:4 and 12:6.
- W2-a (mine, 0.9): at every x of the list, E_CsCl < E_Th3P4 < E_NaCl at equal contact (the isotropic baseline orders
  them by coordination).
- W2-b (mine, 0.6): at every x of the list, E_CaF2 < E_AlB2 for point charges at equal contact, because of the three
  like neighbours of a B site closer than the contact distance. Said in advance: this ignores the size difference of
  the two species (the small particle repels less), so it says little about the paper's system.

## W3 — a minimal ligand-budget model
Model: every particle has a budget 1 of chain ends; a contact saturates when it receives a fraction f_eff = lambda f from
each side, f being the fraction measured in the paper's two-particle simulations (0.11, 0.17, 0.21 for the hard, medium,
soft particle) and lambda one free factor (the paper says the two-particle value is only a first estimate). A site with
Z contacts shares its budget equally. Energy per particle of a lattice:
   E = - eps * mean over sites of min(1, Z_site f_eff)  +  rho * (like-charge part of the screened sum of the lattice at x),
with eps = 1 and rho >= 0 the second free parameter. Lattices: CsCl (8:8), Th3P4 (8:6), NaCl (6:6), ZnS (4:4).
Observed sequence to reproduce: CsCl, Th3P4, NaCl for f = 0.11, 0.17, 0.21.
Hand reasoning made before freezing: the bonding term alone never prefers a lower coordination (it only ties once
6 f_eff >= 1), so the lower coordinations can only come from the repulsion term, and one pair (lambda, rho) has to
satisfy opposite inequalities for the hard and the medium particle.
- **W3-P (mine, 0.6): no pair (lambda, rho) reproduces the sequence** on the grid lambda in [0.5, 1.5] (step 0.01),
  rho in [0, 50] (step 0.01 on a log grid from 1e-3, plus 0), at x = 12, and the same at x = 8 and 16.
  Held if the grid search finds none at the three x; refuted if it finds one (the region is then reported).
- Variant frozen now, to be reported whatever W3-P gives: the same with the measured f replaced by the values that the
  paper's rule Z = 1/f would need (1/8, 1/7, 1/6).
What a positive W3 would not show: that the model is right (two free parameters, three data points).
