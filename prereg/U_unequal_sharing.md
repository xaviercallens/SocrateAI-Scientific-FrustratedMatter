# Track U — a ligand budget with unequal sharing: does it select Th3P4? (frozen 26 Dec 2026, before any run)

Written with AI assistance (Claude, Anthropic) at the owner's request. Tiers are proposed only; none is set by an AI.
Nothing here is a statement about the preprint's own model; no contact with its authors.

## Where this comes from
Track W (W3, Lean file `BudgetModel.lean`): with a budget shared **equally** among contacts, the bonding term of Th3P4 is the
3:4 mean of those of CsCl and NaCl, so Th3P4 is never the unique minimum. The preprint (Sbalbi et al., ChemRxiv
10.26434/chemrxiv.15000576 v2, main text and SI 3.4–3.5, read in full) states the rule "valency capped at n_tot/n_int",
reports Th3P4 for a system whose two species have the **same** design, and attributes the gap between simulated (4.8, 6.1,
9.1) and observed (6, 7, 8) coordination to competition between neighbours for ligands, "not currently captured".

## Literature read first (by a sub-agent on the open web; what it could open is listed in LOG.md)
- Xia, Lee, Santos, Horst, Macfarlane, Guo, Travesset, Soft Matter 18, 2176 (2022), full text: hydrogen-bonded tectons give
  CsCl then Th3P4; simulated free energies; stated reason: Th3P4 minimises the osmotic pressure of like neighbours.
  **So Th3P4 in this family of particles has a published explanation; ours, if any, is a different and cruder one.**
- Angioletti-Uberti, Varilly, Mognetti, Frenkel, PRL 113, 128303 (2014), full text: finite number of mobile strands per colloid,
  competition between contacts, mean-field cluster theory; no lattice enumeration. Closest budget model.
- Travesset's orbifold topological model: fixes coordination by ligand "vortices", does not give a free energy and leaves
  electrostatics out (review arXiv:2312.12421, part read); Th3P4 not found in the part read.
- Hynninen et al. PRL 96, 018303 and 138308; Bartlett–Campbell PRL 95, 128302: phase diagrams of oppositely charged
  colloids; Th3P4 in none. Leunissen et al. Nature 2005 not opened.
Not found (within what was opened): a lattice model with a per-particle chain budget and unequal contributions of the two
partners of a contact. This is a search result, not a proof of absence.

## Model (two parameters: phi and m)
Sites of a bipartite structure; every particle has a budget 1 of chain ends. Particle i gives a_ij >= 0 to its contact with
neighbour j, sum_j a_ij <= 1. A contact is **stable** when a_ij + a_ji >= 2 phi (phi = lambda f, f the two-particle fraction of
the preprint, lambda a free scale). Two rules for the split:
- equal sharing: a_ij >= phi and a_ji >= phi are both required;
- free sharing: only the sum counts.
Energy per particle, in units of the binding energy of a stable contact: E = -(stable contacts) + m (unstable contacts),
m > 0 the cost of a neighbour at contact distance without a stable interface (brush overlap without binding).
The empty state has E = 0. Structures: CsCl (8:8, 4 contacts per particle), Th3P4 (8:6, 24/7), NaCl (6:6, 3).
No screened-Coulomb term here: track W showed it favours CsCl at every screening and never Th3P4.

## Claims (derived by hand before freezing; the run is a check, not a discovery)
- **U1 (theorem, equal sharing).** For every phi and m, E_Th3P4 = (6/7) E_CsCl when both use the best equal-sharing
  assignment with the same integer cap k = floor(1/phi) <= 8 per particle; hence E_Th3P4 >= min(E_CsCl, 0): Th3P4 is never
  strictly lowest. To be proved in Lean (arithmetic core) and checked on the real contact graphs by exhaustive flow.
- **U2 (theorem, free sharing).** A bipartite structure with coordinations (Z_A, Z_B) can stabilise all its contacts iff
  2 phi <= 1/Z_A + 1/Z_B. Thresholds: CsCl 1/8, Th3P4 7/48, NaCl 1/6. In terms of 1/phi: 8, 48/7 = 6.857, 6.
  To be checked by exact max-flow (rational arithmetic) on periodic cells: feasible at the threshold, infeasible at threshold + 1e-6.
- **U3 (theorem, free sharing).** For every m > 0, Th3P4 is strictly lowest at phi = 7/48, and the order of the winners as
  phi grows is CsCl, Th3P4, NaCl. Sufficient window: phi in (phi_1(m), 7/48] with phi_1 = (1 + m)/(2 (24/7 + 4 m)).
  Uses only the budget bound (stable contacts per particle <= 1/(2 phi)) for the competitors. Lean for the arithmetic.
- **U4 (numerical check of U1–U3, kill criterion).** Exact flow computations on the contact graphs (CsCl 2x2x2 cells,
  Th3P4 cubic cell of 28 sites from the space group I-43d with u = 1/12, NaCl 4x4x4 sites). If any threshold or any
  winner disagrees with U1–U3, the claims are withdrawn and the disagreement reported.
- Control: coordination 8:6 and 12 + 16 sites for Th3P4; 8:8; 6:6. Negative control: with free sharing replaced by equal
  sharing the Th3P4 threshold must come back to 1/8. Mutant: a flow routine that ignores the budget must be caught by the
  infeasible case.

## What is NOT a frozen prediction (computed by hand while writing this text, so exploratory)
- The three symmetric systems: 1/f = 9.1, 5.9, 4.8 fit the sequence for lambda between about 0.74 and 0.98, for every m > 0.
  Two free parameters, three points: a fit, not a test.
- The asymmetric systems of SI 3.5 (valencies 3.5/4.3, 3.2/6.2, 3.7/11.5 for two CaF2 and one UH3) under the natural
  extension v_A/Z_A + v_B/Z_B >= 2/lambda. I looked at these numbers before freezing; whatever the run says is exploratory.

## What a positive result would and would not show
It would show that the single ingredient "the two partners may contribute unequally" turns the preprint's cap rule into a
rule that has an intermediate phase exactly at the harmonic mean of 8 and 6. It would not show that this is what happens
in the experiment: no chain statistics, no entropy, no electrostatics, zero temperature, three structures only (AGENTS
rules 5 and 6), and a published alternative explanation exists (Xia et al. 2022).
Budget: minutes of computing. Core 3. No tier set.
