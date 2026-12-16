# Dictionary: from a physical two-Gaussian potential to the family (a, u)

Status: hand derivation [C], checked in floating point [X] by tools/check_dictionary.py (5 random potentials and
lattices, relative difference 3.2e-15). To be verified independently before use in a paper.

Physical pair potential (purely repulsive, two Gaussians, widths s2 > s1, amplitudes A1, A2 > 0):
    v(r) = A1 exp(-r^2 / s1^2) + A2 exp(-r^2 / s2^2).
Put the lattice at number density rho and rescale lengths by rho^{1/3} (covolume one). The two Gaussians become
exp(-pi alpha r^2) and exp(-pi beta r^2) with alpha = rho^{-2/3} / (pi s1^2), beta = rho^{-2/3} / (pi s2^2).
The family f_{a,u} needs alpha * beta = 1. This fixes the density:
    rho* = (pi s1 s2)^{-3/2},   i.e. mean spacing rho*^{-1/3} = sqrt(pi s1 s2)  (between s1 and s2),
and then
    a = s2 / s1,        u = (A2 / A1) (s2 / s1)^{3/2},        v = A1 f_{a,u} (in rescaled units).

Consequences (each inherits the tier of the theorem it uses; lattice ground states at T = 0 only):
- Self-dual case u = 1 means A2 / A1 = (s1 / s2)^{3/2}.
- T2 then reads: a narrow strong core plus a wide weak corona, with width ratio s2/s1 > a_c = 10.7445... and amplitude
  ratio A2/A1 = (s1/s2)^{3/2} (< 0.029), has m.c.c. as its unique lattice ground state at density rho*.
- T3: with width ratio below 10.7445 (same amplitude rule, same density), m.c.c. loses to FCC/BCC.
- The theorems cover ONE curve in the (density, amplitude-ratio) plane of each width ratio. Away from it (u != 1) only
  X1 (numerics) and conjecture C4 speak. Away from rho* the map changes alpha * beta and leaves the family: this is the
  first physics question (P1).

## Other densities: the weighted tropical limit (conjecture, to be preregistered)
At a general density, v = A1 [exp(-pi alpha r^2) + w exp(-pi beta r^2)] with alpha * beta != 1. Poisson summation on the
second term gives theta_L(beta) = beta^{-3/2} theta_{L*}(1/beta), so the energy compares the primal sum at scale alpha
with the dual sum at scale 1/beta. When both scales are large, the leading behaviour is governed by
    min( alpha N(L), N(L*) / beta  + correction from log of the amplitudes ),
i.e. by a WEIGHTED max-min problem with weight lambda = 1/(alpha beta) = pi^2 s1^2 s2^2 rho^{4/3}.
By T5 (Pareto front = Bain arc), every weighted max-min optimum lies on the Bain arc. Hence:
**Conjecture D1 (density slide).** For a two-Gaussian potential with s2/s1 large, as the density increases the lattice
ground state slides continuously along the Bain arc from FCC to BCC, passing through m.c.c. at rho* (if u = 1).
This is the two-scale analogue of the FCC -> BCC sequence of the Gaussian core model (Stillinger 1976; Cohn-Kumar-
Schurmann 2009), with an intermediate BCT family instead of a direct jump. Tier: conjecture [C-heuristic]; the
tropical-limit step must be made rigorous (as in FO F12-H1) before any claim.

### Correction to D1 (2026-12-17)
The text of D1 above is kept as it was written. **Its direction is wrong.** The verified direction is **BCC to FCC with
increasing density**, through BCT lattices, i.e. the opposite of the one-Gaussian sequence and not its two-scale analogue.
- Limit s2/s1 -> infinity, lattices only, T = 0: BCC for rho <= 0.9584 rho*, FCC for rho >= 1.0434 rho*, a BCT lattice of the
  Bain arc in between (experiments/P0_bridge RESULT.md and VERIFY.md, claims P0-W, P0-G, P0-P and section V1.5: [C] on [B]
  and [L] inputs). The continuous slide is a property of this limit, not of a finite s2/s1.
- Finite s2/s1 = 11, 16, 24, 40: the same direction, with jumps of c/a at both edges of the strip
  (experiments/P1_phase_diagram RESULT.md and VERIFY.md: [X]); for s2/s1 = 3, 6, 10, BCC to FCC directly [X].
- See also section 5 of the article (paper/frustrated_matter.tex).
The dictionary itself was verified independently (P0_bridge/VERIFY.md, claim P0-D: accept with notes; [C], [B] at sample
points), so the last sentence of the Status line at the top is out of date. Tiers remain proposals awaiting human review.
