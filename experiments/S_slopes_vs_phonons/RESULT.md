# Track S — result (25 Dec 2026)

Tier proposed by the producer: **X** (double precision, finite grid), as the brief says. A stroll, not a theorem.
Not verified by another model family: see `VERIFY.md`.

Question of the brief: along the body-centred tetragonal family of covolume one (r = c/a; r = 1 is b.c.c., r = sqrt 2 is
f.c.c.), is the range of r where the dynamical matrix is positive on the whole Brillouin zone the same as the range
[1/sqrt 2 ; 2] called semi-stable in the sense of slopes?

| Potential | Range of r with all eigenvalues positive (step 0.01, 4095 wave vectors) |
|---|---|
| |x|^(-6) | [0.99 ; 1.56] |
| |x|^(-12) | [1.16 ; 1.59] |
| exp(-pi |x|^2) | [0.94 ; 1.51] |

| Prediction | Verdict under the prereg |
|---|---|
| S1 (the bounds depend on the potential, by more than 5 %) | **held**: the three lower bounds are 0.94, 0.99, 1.16 (23 % apart); the three upper bounds are 1.51, 1.56, 1.59 (5.3 % apart) |
| S2 (both bounds within 1 % of 1/sqrt 2 = 0.707 and of 2, for the three potentials) | **refuted**: no bound is within 20 % of either value |
| inconclusive if a range is empty or not connected | does not apply: each range is one interval |

So the answer is no. The range where the lattice "stands" is much narrower than [0.707 ; 2] and moves with the potential.
The f.c.c. point is inside the three ranges. The b.c.c. point is inside two of them and outside for |x|^(-12)
(smallest eigenvalue -5.4 at r = 1), which is the known instability of b.c.c. under steep repulsion.

## Limits, as the brief requires

- **Only the positivity of D(q) is tested.** Forces under homogeneous strain are ignored: away from r = 1 and r = sqrt 2 the
  lattice is not an equilibrium of the energy at fixed covolume, so "stable" here means "no unstable phonon", nothing more.
- Purely repulsive pair potentials at fixed covolume; no claim about a material.
- The bounds are read on a grid of step 0.01 in r and on 4095 wave vectors. An instability confined between grid points would
  be missed, so each range could be narrower than printed. Near r = 1 for |x|^(-6) the smallest eigenvalue is small (0.039
  at r = 1, negative at r = 0.98): that lower bound is the least robust of the six.
- Real-space sum cut at distance 16. For |x|^(-6) the cut changes the smallest eigenvalue at r = 1 in the third digit
  (`out/trial.txt`); the other two potentials decay faster.
- Smallest eigenvalues scale like |q|^2 near the origin; the grid's smallest |q| sets the smallest value seen.

## Is it known?

`docs/LITERATURE_2026-12-23.md`: nothing precise was found in the time given for stability along the Bain path for these
three laws. That b.c.c. is unstable for steep inverse powers and f.c.c. stable is textbook material; no novelty is claimed.

Reproduce: `cd rust && cargo build --release`, then `./target/release/bct_phonons <0|1|2> 16 16`.
