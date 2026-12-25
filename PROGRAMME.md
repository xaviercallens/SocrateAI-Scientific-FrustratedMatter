# PROGRAMME - from the theorems to physics

Order of work: P0 and P2 first (they decide whether the rest is physics or only lattice geometry). Each track gets a
preregistration in prereg/ before any run. "Uses" names FOUNDATIONS ids; a claim inherits the weakest tier.

## P0. Make the bridge rigorous (mathematics)
Goal: independent verification of docs/DICTIONARY.md (u = 1 curve) and a proof of the weighted tropical limit
(conjecture D1's first step: the energy at large scales is governed by the weighted max-min of N(L), N(L*)).
Uses: T4, T5. Test: hand proof [C] + Arb check on random lattices [B]. Kill: the weighted max-min optimum is not on the
Bain arc for some weight (would contradict T5; check T5's hypotheses).

## P1. Zero-temperature phase diagram of real two-Gaussian potentials
Goal: lattice phase diagram in (density, A2/A1) for fixed width ratios s2/s1 in {3, 6, 10, 11, 16, 24, 40}.
Uses: T1-T3 on the self-dual curve (exact), X1 and C4 elsewhere, D1 for the density dependence.
Test: the FO Rust solver (frustopt) for global lattice minimisation on a grid, certified at selected points.
Metric: area of the plane where the minimiser is BCT with 1 < c/a < sqrt2 (not FCC, not BCC).
Kill: no BCT region outside the self-dual curve (then the physics reduces to a measure-zero line; report it).

## P2. Non-lattice competitors (prerequisite for all physics)
Goal: is m.c.c. (and the BCT family) also the ground state among periodic configurations with k = 2..8 points per cell,
and is it mechanically stable (positive phonon spectrum)? Includes cluster crystals (several particles per site), which
win for GEM-type potentials with negative Fourier parts; f_{a,u} has a positive Fourier transform, so cluster phases are
not expected (to be checked, not assumed).
Uses: T2, T7. Starts from FO F15 track N (running). Kill: a lower-energy periodic configuration, certified [B]: then
m.c.c. is not the ground state and T1-T2 are lattice-only results; report as a main result.

## P3. Finite temperature — suspended (order of magnitude), 2026-12-25
Suspended: the gain of m.c.c. is at most 4.0e-20 A1 (table P6-7), about 5e-16 K for A1 = 1 eV (P6-8). Text kept below.
Goal: does the BCT/m.c.c. phase survive thermal fluctuations, and at what temperature does it melt or transform?
Uses: P2 outcome; T6 (first-order transitions at T = 0).
Test: harmonic free energy from the phonon spectrum [X], then Monte Carlo / molecular dynamics with free-energy methods
(Einstein-crystal / Frenkel-Ladd integration, lattice-switch MC) [S], N >= 1000 particles, finite-size scaling.
Metric: the temperature range (in units of A1) where the BCT phase has the lowest free energy. Kill: the BCT phase is
never the lowest free-energy phase for any T > 0 at any studied point.

## P4. Bain-path transitions (structural transitions)
Goal: what our results say about FCC-BCC transitions along the Bain path: first order, no tricritical point (T6),
role of the conical maximum (C5', open).
Uses: T5, T6, C5'. Test: compare the Landau expansion along the Bain path for f_{a,u} with the Landau models used for
martensitic transformations (literature first). Kill: none; this track is interpretive.
Caution: real metals (iron, steels) have non-monotone, many-body potentials; no claim about them without a model in
which our hypotheses hold.

## P5. Duality principles (Torquato-Stillinger)
Goal: turn T7 into a full statement. Compare m.c.c. with every FCC/BCC coexistence AND with non-lattice competitors
(from P2) at a = 16 and along the self-dual curve; decide whether the TS 2008 conjecture fails for this completely
monotone potential.
Uses: T7, P2. Kill: a non-lattice competitor beats m.c.c. (then no counterexample from this family).

## P6. Which real systems land in the window?
Goal: literature and fitting study. Find soft-matter systems whose effective pair potential is close to a sum of two
repulsive Gaussians with width ratio >= 10 and the self-dual amplitude rule: core-corona microgels, star polymers with
long arms, coated colloids, ultrasoft micelles; Rydberg-dressed atoms as a tunable platform.
Uses: DICTIONARY. Metric: number of systems with published effective potentials that fit within 5% in the relevant
range of r. Kill: none fits; then propose a designed system (simulation only) and say so.

## P7. Quantisation and coding (later)
Goal: compare normalised second moments and covering radii of m.c.c. and the Bain family with FCC/BCC
(Conway-Sloane 2007: m.c.c. is the optimal isodual quantiser in 3D [L]). Uses: T4, T5. Low priority.

## Higher dimensions (mathematics only, kept in FO)
C6 for d = 5, 6, 7 stays in the FO repository; no physics track here.
