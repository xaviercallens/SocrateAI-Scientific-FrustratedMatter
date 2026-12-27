# PREREG — V2b: rock salt and simple cubic with the optimiser setting validated in V2

Frozen on 26 December 2026 before any run. Producer: Claude (Anthropic), AI assistance declared. Float only: these
are lower estimates of the frontier of the truncated sums, tier X at most; no tier is set by the producer.

## What is run
`refine` at N = 1e4 with BOHR_SWEEPMUL=10, BOHR_STALL=0, 16 bisection steps, from the best phases of the old runs:
rock salt (old value 1.939923), bracket [1.935, 1.955]; simple cubic (old value 1.889581), bracket [1.885, 1.905].
Cap: 60 minutes each; a capped run gives no value.

## Coarse estimate
On the exact control the same change of setting moved the value up by 3.0e-3 at N = 1e4 (2.379065 to 2.3821091).

## Frozen predictions
- Q1: rock salt moves up by between 5e-4 and 6e-3: new value in [1.94042, 1.94592].
- Q2: simple cubic moves up by between 5e-4 and 6e-3: new value in [1.89008, 1.89558].
- Q3: both stay below the certified or trivial upper bounds (1.966875 for rock salt; 2.28952 for simple cubic).
  A value above 1.966875 for rock salt would contradict a certified statement up to the truncation, and would be
  investigated before anything else.

## Controls
K1: at the new optimum, a certificate-free sanity check: the Arb evaluation of the truncated sum at
(sigma_opt, t = 0) with the new phases has modulus below 1e-6.
K2: the new phases are written to a file, so that the Rouché checker can use them in a later round.

## Not claimed
No certificate. The certified brackets of tracks B and C do not change in this round.
