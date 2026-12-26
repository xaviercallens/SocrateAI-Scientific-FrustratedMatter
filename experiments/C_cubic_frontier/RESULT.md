# Track C — zero frontier of the unsigned cubic lattice sums: result of the first round (26 Dec 2026)

All tiers are **proposed**; none is set. Producer: Claude (Anthropic), with AI assistance declared. **Not reviewed by a
second model family.** Preregistration: `../../prereg/C_cubic_frontier.md` (sha256 in `PREREG.sha256`). Log: `LOG.md`.

Z_sc(s) = sum r_3(n) n^(-s) (simple cubic), Z_fcc(s) = sum r_3(2n) n^(-s) (fcc). sigma* = supremum of real parts of zeros.

| Id | Frozen prediction | Measured | Outcome | Tier proposed |
|---|---|---|---|---|
| C1 sc | float optimum in [1.85, 2.10] | 1.88958 (N = 1e4, 27 starts, spread 1e-3), 1.89183 (N = 1e5) | held | X |
| C1 fcc | float optimum in [1.62, 1.88] | 1.67946 (N = 1e4, 27 starts identical to 6 digits), 1.68866 (N = 1e5) | held, **but not converged in N** (see limits) | X |
| C1b | sc optimum below 2.00 | 1.892 | held (float only) | X |
| C2 sc | Rouché disc, left edge >= optimum - 0.03 | exactly one zero in \|s - 1.8918\| < 0.03: **real part > 1.8618** (N = 1e5, 256 samples, margin 0.0206) | held | B (pure Arb) |
| C2 fcc | same | **failed**: at 1.66 the tail beyond N = 1e5 is bounded by 9.06, far above what the circle can carry | **missed** | — |

## What is claimed
- The simple cubic sum has zeros of real part above **1.8618** (certificate + Bohr's equivalence theorem, as in track B).
  Trivial upper bound: 2.2895 (first shell dominates). So 1.8618 < sigma*_sc <= 2.2895.
- For fcc nothing is certified. Trivial upper bound 2.0426.

## Reading for lattice inversion (not reviewed; rests on our reading of Hewitt–Williamson)
The Dirichlet inverse of Z_sc cannot converge absolutely for Re s < 1.8618, i.e. for a pair interaction with a tail
r^(-m), m < 3.7236, on the simple cubic lattice; it does for m > 4.579. Between the two nothing is proved; the float
optimum would put the threshold near m = 3.78, below the exponent 4. For fcc the float optimum (m about 3.38 at
N = 1e5) is still moving with N and proves nothing.

## Controls
K1 (coefficients against brute force, sc and fcc), K2 (rock salt reproduced by the generalised code: 1.93992 against
1.93986), K3 (no zero found at the dominance abscissa + 0.02), K4 (the generalised checker reproduces the rock-salt disc
of track B with the same margin 2.356955e-2, and refuses 8 samples): all pass (`out/`).

## Limits
- One round, floats for C1, one basin per lattice as far as the 27 starts show. An optimum is a lower estimate only.
- fcc: the series converges like N^(1.5 - sigma); at sigma = 1.69 the truncation at 1e5 leaves a tail of order 4 to 9.
  The float value is an optimum of the truncated sum, not of the series. A certificate needs another idea.
- No upper bound better than dominance: the grouped bound of track B was not adapted (its Rust routine has the rock-salt
  sign built in).
- Literature (LOG.md): no earlier value found for cubic lattices and no convergence criterion for the inversion method,
  but Chen's primary texts and Ninham et al. (1992) were NOT opened. No novelty is claimed.
- Real materials: nothing. Lattice inversion is used with short-range (exponential) potentials, where convergence is
  not in question.

## Verification requested
Cross-family review of: the generalised checker `rouche_lattice.py` (fcc tail formula with cells of volume 2 and covering
radius 1; signs), the sc certificate, and the reading for lattice inversion. No tier is set by me.

## Addendum after the cross-family review (26 Dec 2026, `../H_first_zero_height/verify_agy/`)
- The simple cubic certificate (real part > 1.8618) is reproduced and its six sampled values recomputed independently.
- Correction: the dominance abscissa is 2.289517; read "sigma*_sc <= 2.28952" and "m >= 4.57904" wherever 2.2895 and
  4.579 appear above (rounded in the wrong direction by 1.7e-5).
- A mutant (L and tail taken at the right edge of the disc) survived all controls. New control K5: the disc of radius
  0.025 with 64 samples must be refused; it is (`out/k5_planted_r0.025_M64.txt`), and the mutant certifies it.
- Track D (exact control): the float optima are lower estimates; see `../D_exact_control/RESULT.md`.
