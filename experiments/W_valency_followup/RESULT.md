# Track W — result (25–26 December 2026, night)

Producer: Claude Code (written with AI assistance). Protocol `PREREG.md`, unchanged (hash in `PREREG.sha256`).
No tier is set. Not read by a second model family. Nothing was sent to the authors of the paper.

## W1 — "CsCl is below NaCl at every screening" (equal contact): the certificate closes
Outputs: `w1_output.txt` (4 minutes, python-flint Arb, 200 bits).
| piece | method | result |
|---|---|---|
| [0, 2] | Ewald splitting, 2000 boxes of width 1e-3 | all certified, no bisection; smallest lower bound of D: 5.10e-3 |
| [2, 8] | shell sums of exp(x) D(x) to r = 40, 6000 boxes | all certified, no bisection; smallest lower bound: 3.64e-2 |
| [8, inf) | first shell against everything else | exp(x) D(x) >= 1 - 0.784475 - 1e-120 >= 0.2155 |
**W1-P: held** (my estimate 0.85). Statement the run supports: for point charges with pair energy q q' exp(-kappa r)/r at
equal contact distance, E_CsCl(kappa) < E_NaCl(kappa) for every kappa >= 0.
Controls, all passed: Ewald against the shell sums of track V at x = 0.3, 1, 2.7 (relative gaps 3e-8, 2e-12, 1e-13);
D(0) = 0.00755509 against the Madelung constants; independence of the splitting parameter (differences below 2e-44);
the comparison fails without the reciprocal sums; a planted sign change is not certified (1005 boxes left undecided).
Declared deviation: the control at x = 2 was replaced by x = 2.7, because track V printed only four digits at 2.
What the certificate rests on, to be read by a human before any tier: (i) every Ewald term and every shell term is a
positive function decreasing in kappa, so end points bound a box; (ii) the lattice-point tail bound; (iii) the large-x
inequality. These three arguments are written in the PREREG and in the docstrings; none is formalised.
**Proposed tier: B for the three range statements, conditional on that reading.**

## W2 — Th3P4 and fluorite in the same isotropic baseline (floating point, proposed tier X): `w23_output.txt`
Controls passed: the generic code reproduces track V for NaCl, CsCl, ZnS at x = 12; Th3P4 has 12 + 16 sites per cell with
coordination 8 and 6; fluorite 8:4; AlB2 12:6; a wrong internal coordinate (u = 0.10) destroys the 8:6 coordination.
- **W2-a: refuted** (my estimate 0.9: wrong). E_CsCl < E_Th3P4 < E_NaCl holds at x = 10, 12, 14, 16, but at x = 6 and 8
  Th3P4 is **above** NaCl (-6.396e-3 against -6.628e-3 at x = 6; -9.461e-4 against -9.567e-4 at x = 8). CsCl is the
  lowest of the three at every x of the list. So in the paper's conditions (kappa d near 11 to 13) the isotropic baseline
  orders the three lattices by coordination, and at weaker screening it does not.
- **W2-b: held** for the three c/a (my estimate 0.6). For point charges at equal contact AlB2 has a positive energy at
  every x of the list (three like neighbours of each B site at 0.73 to 0.79 of the contact distance), fluorite a negative
  one. As said in advance, this ignores the size difference of the two species and says little about the paper's system.

## W3 — the minimal ligand-budget model does not reproduce 8, 7, 6
- **W3-P: held** (my estimate 0.6): no pair (lambda, rho) of the grid gives (CsCl, Th3P4, NaCl), at x = 12, 8 or 16, with
  the measured fractions or with the variant 1/8, 1/7, 1/6 (0 of 47 672 pairs each time).
- Weakness of my own grid, seen after the run: at x = 12 and 16 the like-charge sums are of order 1e-6 and 1e-8, so with
  rho <= 50 the repulsion term never competes with the bonding term; the grid was badly scaled there.
- Exploratory argument that does not depend on the grid (after the run; to be checked by someone else): in this model
  the bonding term of Th3P4 is exactly the 3:4 mean of those of CsCl and NaCl (three sites with 8 contacts, four with 6).
  Th3P4 can then beat both only if its like-charge sum is below the same 3:4 mean. It is above at the three x
  (x = 8: 2.066e-4 against 1.415e-4; x = 12: 2.248e-6 against 1.177e-6; x = 16: 2.783e-8 against 1.09e-8). So Th3P4 never
  wins for any rho >= 0 and any lambda: the failure is structural, not a matter of parameters.
Reading: a budget of chain ends shared equally among contacts, plus an isotropic repulsion, yields CsCl or NaCl (or ZnS),
never the intermediate Th3P4. The intermediate phase needs something this model lacks: unequal sharing of the budget
between the two kinds of site, a cost per interface, or the geometry of the corona. This agrees with the paper's own
remark that "more complete predictive models will require incorporating multi-body geometric constraints".

## Limits
Point charges, pairwise additive, zero temperature. W2 and W3 in floating point on six values of x. Th3P4 coordinates
written from memory and validated only by their coordination numbers. beta-UH3 not treated. Literature on Yukawa phase
diagrams of oppositely charged colloids not read.

## Verification requested
A second model family: read the three arguments of W1 and try to break the certificate (wrong tail, wrong dual lattice,
a box that should fail); recompute W2 with its own Th3P4 coordinates from a crystallographic source; check the exploratory
argument of W3.

## Addendum, 26 December 2026 — after the cross-family review (`verify_agy/`)
The text above is unchanged. The review covers W1, W2 and W3; it did not reach the Lean file or the wording.
- **W1.** The three pieces and the six arguments are confirmed. Two weaknesses of mine: a shell at exactly r = 10 was
  dropped by a ball comparison (harmless, covered by the tail), and my controls did not test pieces 2–3 or any tail, so two
  mutants survived. `w1_certificate_v2.py` fixes both: controls C6 and C7 pass, the two mutants fail, and the full run closes
  again (`w1_v2_output.txt`: [0, 2] and [2, 8] certified, [8, inf) bound 0.215525). Version 2 is not reviewed.
- **W2.** Confirmed with independently derived coordinates. The reviewer locates the Th3P4/NaCl crossing near x = 9.57.
- **W3.** 0 of 47 672 confirmed. A tolerance in my `winner()` mislabels 682 pairs at x = 16 (ZnS shown as NaCl): the
  breakdown printed for x = 16 is wrong by that amount. "Th3P4 never wins for any rho >= 0" must read: it is **never the
  unique minimum** for rho >= 0, and it is strictly above CsCl or NaCl for rho > 0; at rho = 0 the three can tie.
No tier is set.
