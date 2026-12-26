# Track H — at what height do the zeros near the frontier of the rock-salt sum appear? (26 Dec 2026)

All of this is floating point and Monte Carlo: tier **X proposed**, nothing more. Producer: Claude (Anthropic), AI
assistance declared. **Not reviewed by a second model family.** Preregistrations: `../../prereg/H_first_zero_height.md`
(round 1) and `..._round2.md` (round 2, written after round 1 and saying so). Errors: `LOG.md`.
Every number below is copied from `out/analysis.txt` or `out2/analysis.txt`.

## Answer in one table
Truncated sum (n <= 1e4), uniform random phases of the primes, density of zeros by the Kac–Rice formula, probability of
|F| < r by subset simulation. H(sigma_0) = mean height between two zeros of real part above sigma_0.

| real part above | log10 rho at that abscissa | zeros per unit height | H (mean spacing in height) | status |
|---|---|---|---|---|
| 1.55 | -0.523 | 0.0483 | 21 | control: 0.0514 in our earlier round F35 |
| 1.75 | -0.907 | 4.6e-3 | 10^2.34, about 220 | round 1 |
| 1.80 | -1.346 | 7.9e-4 | 10^3.10, about 1 300 | rounds 1 and 2 agree |
| 1.85 | -2.497 | 2.2e-5 | 10^4.67, about 46 000 | round 2 |
| 1.88 | -4.408 | 9.1e-8 | 10^7.04, about 1.1e7 | round 2 |
| 1.90 | -8.153 | 5.0e-12 | 10^11.30, about 2e11 | round 2 |
| 1.92 | -20.33 | 3.4e-24 | at least 10^23.5 | one-sided (control K3' fails for one seed: slope 2.33) |

The script prints "one-sided" on every line because the integral from sigma_0 runs through the point 1.92; that point
contributes less than 1e-12 of the integral for sigma_0 <= 1.90, so only the last line is one-sided in substance.
I state this here rather than change the script after seeing its output.

## Frozen predictions and their outcomes
Round 1: H1 (total within 20 % of F35) **held** (0.0484 against 0.0514). H2 (one zero above 1.75 every 15 to 1500)
**held** (213). H3, half "10^3 to 10^8 at 1.80" **held** (10^3.06). H3, half "above 10^12 at 1.90": **no verdict** in
round 1 (control K3 failed there). H4 (concavity): **no verdict** (same reason).
Round 2: R2-a (r^2 law holds at 1.85 and 1.88, fails at 1.92) **held**; R2-b (10^10 to 10^16 at 1.90) **held**
(10^11.30); R2-c (10^4.4 to 10^6 at 1.85) **held** (10^4.67).
For the record: with the valid round-2 value, my round-1 guess "above 10^12 at 1.90" would have been **missed** by a
factor 5. It keeps its frozen status (no verdict), and I do not count it as a success.

## Reading
- The zero at 1.7521 found at height 9.4 (article 1) came early but is ordinary: such zeros occur every 220 or so.
- Each hundredth gained on the real part costs more and more: a factor 35 in height from 1.80 to 1.85, 240 from 1.85
  to 1.88, 18 000 from 1.88 to 1.90, at least 10^12 from 1.90 to 1.92.
- The zeros proved to exist in track B (real part above 1.9369) are out of reach of any direct search. No height can be
  given for them from this computation: the truncated sum has its frontier at 1.9399, so 1.92 is already at its edge.

## Controls
K1 planted toy with an exact answer: pass (gaps at most 0.10 on log10 P). K2 direct Monte Carlo at 1.60 (2e6 samples):
pass (3.755e-4 against 3.595e-4). K3 (r^2 law): pass up to 1.80, **fails from 1.85 on in round 1**; K3' in round 2:
holds at 1.80 to 1.90, fails at 1.92. K4 truncation (N = 3e4 against 1e4 at 1.85, round 1 radius): pass (0.8 %).
K5 seeds: pass everywhere (spread at most 5.4 %). K6 negative control at sigma = 2.00: pass (no configuration below
|F| = 0.578 down to probability 1e-40). K7 continuity of the two rounds at 1.80: pass.

## Limits
- Monte Carlo with Markov chains in 1229 dimensions: three seeds agree, which does not prove that the chains explore
  everything. A first sampler of mine did not (LOG.md) and passed the toy control all the same.
- "Mean spacing" assumes the asymptotic density applies; it is not a bound on the first zero, which can come much
  earlier or later (the F35 window count was 7 against 7.55 predicted, on 147 units of height).
- Truncation at 1e4 terms. K4 was done at 1.85 only and with the round-1 radius.
- The Kac–Rice formula is used as in the physics literature; its hypotheses were not checked for this series.
- Literature: such a profile was computed for the Fibonacci zeta function (arXiv:2609.04993, read in part by a
  sub-agent); nothing found for a lattice sum. No novelty is claimed before a second reading.

## Verification requested
A second model family: re-derive the Kac–Rice density for an almost periodic function and its link with the Jessen
function; recompute P(|F| < r) at 1.85 by an independent method (e.g. plain Monte Carlo with 1e9 samples in Rust, or
importance sampling); attack the sampler with mutants. The owner decides the tier.

## Addendum after the cross-family review (26 Dec 2026, `verify_agy/`)
- Corrected numbers (the script did not follow the frozen rule at 1.80): H(1.75) = 10^2.33, H(1.80) = 10^3.09, total
  0.0484. The table above keeps its original text; these values replace the first three rows' heights.
- Independent values of the reviewer: total density 0.0522 +- 0.0004 (Jessen route); log10 rho = -0.875 at 1.75 and
  -1.328 at 1.80 by plain Monte Carlo (ours: -0.907 and -1.346).
- Wording corrected: the sentence "out of reach of any direct search" should read "expected to be out of reach of a
  direct search: the mean spacing exceeds 10^11 above 1.90, which does not exclude an early zero".
- Still unreviewed: everything at 1.85 and beyond (no independent computation is feasible by plain sampling), sampler
  mutants, truncation beyond 1.85. The heights above 1.85 rest on the producer's sampler alone.
