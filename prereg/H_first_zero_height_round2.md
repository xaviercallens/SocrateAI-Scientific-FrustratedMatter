# PREREG — track H, round 2: smaller radius near the frontier

Frozen on 26 December 2026 after round 1 and before any run of round 2. Producer: Claude (Anthropic), AI assistance
declared. The text of round 1 is not modified. This round is informed by round 1 and says so.

## Why
Round 1 failed its control K3 for sigma >= 1.85: at r about 0.12 the probability P(|F| < r) falls faster than r^2
(local slopes 2.6 to 15.7), so the density at the origin was overestimated and the heights underestimated.

## What is run
Same code, same N = 1e4, M = 2000, thinning 5, three seeds, sigma = 1.80, 1.85, 1.88, 1.90, 1.92, with r = 0.002.
Each run prints P at every level threshold, so the whole curve P(r) is read from one run.

## Reading rule (frozen)
- Local slope of log10 P against log10 r between the last level threshold above r and r itself.
- K3': the slope lies in [1.7, 2.3]. Where it holds, rho = P/(pi r^2) x mean|F'|^2 is accepted (tier X) and the heights
  are computed as in round 1, with round-1 values kept for sigma <= 1.75.
- Where K3' fails, only a one-sided statement is made: the height is at least the value computed from r = 0.002.
- K5': the three seeds agree within 10 % on log10 P. K7 (continuity): at sigma = 1.80, log10 rho agrees with round 1
  within 0.15.
- Run-time cap: 400 levels per run (BOHR_MAXLEVEL); a capped run gives "P below 10^-400 at this r", reported as such.

## Predictions (made knowing round 1)
- R2-a: K3' holds at 1.85 and 1.88, fails at 1.92.
- R2-b: log10 H(1.90) lies between 10 and 16 if K3' holds there; if not, the one-sided value exceeds 10.
- R2-c: log10 H(1.85) lies between 4.4 and 6.

## Not claimed
As in round 1. In addition: the truncation N = 1e4 puts the frontier at 1.9399 instead of at least 1.9422 (N = 1e7);
at 1.92 the result describes the truncated sum.
