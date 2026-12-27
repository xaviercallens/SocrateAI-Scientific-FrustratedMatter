# Would Sbalbi et al. benefit from a Lean 4 bridge? — an assessment (25–26 December 2026)

Written with AI assistance (Claude Code). An opinion with its reasons, asked for by the owner; not a result.
Nothing was sent to the authors.

## Short answer
Marginally. The paper is experimental: its evidence is scattering data, microscopy and coarse-grained simulation. None of
that can be put in a proof assistant. What Lean can carry is the small mathematical skeleton around the experiment, and
there the gain is real but modest. The far better return for that paper is a *complete and certified lattice sum*
(interval arithmetic), not Lean: it is the tool that found the one fragile sentence of its SI (the low-salt crossing
obtained with three shells).

## What in the paper is mathematical, and what each tool can do
| Element of the paper | Lean 4 + Mathlib | Interval arithmetic (Arb) | Worth doing? |
|---|---|---|---|
| Valency cap, Z <= n_tot / n_int | one line (`contacts_le_inv`, done) | — | no content; only as a definition |
| Hard-sphere packing fractions (0.68, 0.52: pi sqrt 3 / 8, pi / 6) and coordination numbers of CsCl, NaCl, Th3P4, CaF2 | feasible, routine; coordination of Th3P4 needs a finite check of 28 sites (`decide`-style) | trivial | low: textbook facts |
| "Madelung energies for CsCl always being lower" (isotropic screened Coulomb) | the large-screening part (kappa d >= 8) is an elementary inequality: feasible in a few days with a lattice-point counting lemma; the range [0, 8] needs verified interval arithmetic of erfc and of 8000 boxes: not realistic today without a certificate checker | **done, track W1** | yes with Arb; Lean only for the large-screening lemma |
| Convergence "within 99.9 % for three shells" | — | done (true at 4 mM, false at low salt) | yes, cheap, and it changes one sentence |
| A model of the ligand budget | **done for the minimal model**: `lean/BudgetModel.lean` proves that Th3P4 is never selected as soon as its like-charge sum exceeds the 3:4 mean of CsCl and NaCl | the three sums | yes: this is where Lean is cheap and clarifies what a model cannot do |
| Coarse-grained MD, SAXS/WAXS indexing, the 4.8 / 6.1 / 9.1 estimates | no | no | — |

## What exists here
`lean/BudgetModel.lean` (compiles against Mathlib, Lean 4.34.0-rc2; `#print axioms`: propext, Classical.choice, Quot.sound
for the three theorems; output in `lean/build_output.txt`). Scope: an inequality about the model of W3. The three
like-charge sums are hypotheses of the theorem, not proved; they come from floating point. The statements have not been
read by a human for adequacy; no tier is claimed.

## What a real bridge would be, if the owner wants one (not started)
1. Lean: lattice-point counting lemma, then "for kappa d >= 8, the screened energy of CsCl is below that of NaCl" with
   explicit constants. Self-contained, publishable as a small formal note.
2. A certificate format for the range [0, 8] (boxes and bounds written to a file) and an independent checker; Lean could
   check the rational arithmetic of the boxes once exp and erfc are enclosed by verified rational bounds. This is the
   expensive part, and the same machinery our first article would need.
3. A richer budget model (unequal sharing between the two kinds of site), stated in Lean first so that what it can and
   cannot produce is known before any fit.

## Honest limits of this assessment
I have not asked the authors what they would find useful, and I am not a specialist of their field. The judgement
"marginal" is about formal proof; it is not a judgement on the paper.
