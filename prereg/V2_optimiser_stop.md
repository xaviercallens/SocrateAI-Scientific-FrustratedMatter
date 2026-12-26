# PREREG — V2: why does the float optimiser stop short of the exact frontier?

Frozen on 26 December 2026 before any run with the new settings. Producer: Claude (Anthropic), AI assistance declared.
Follows track D (`D_exact_control.md`, not modified). No tier is set by the producer.

## Facts before this round
On the second Davenport–Heilbronn function (exact frontier 2.38228611) the optimiser gives 2.379065 at N = 1e4
(gap 3.2e-3) and 2.3814423 after refinement at N = 1e5 (gap 8.4e-4). The truncation cannot explain the gap.
Reading of the code (`minimise`): a descent stops when (i) |F| < 1e-9, (ii) the sweep cap is reached (400 in `opt`,
600 in `refine`), or (iii) |F| decreased by less than 1e-11 over one sweep (stall rule). The bisection in sigma calls
a failure "no zero at this sigma".

## Hypothesis
The stop is caused by rules (ii) and (iii), not by a local minimum: near the frontier the descent is slow.

## What is run (N = 1e4, mode `refine` from out/dh_1e4_best_phases.txt of track D, bracket [2.37, 2.39], 16 steps)
Two new environment variables, default = old behaviour: BOHR_SWEEPMUL (multiplies the sweep cap), BOHR_STALL
(the stall threshold; 0 disables the rule). Runs: (mul, stall) = (1, 1e-11), (10, 1e-11), (10, 0), (100, 0),
each capped at 30 minutes of wall time (a capped run is reported as capped).

## Frozen predictions
- P1: (1, 1e-11) leaves a gap above 1e-3.
- P2: (10, 0) brings the gap below 1e-3.
- P3: (100, 0) brings the gap below 2e-4.
- P4: (10, 1e-11) is no better than (1, 1e-11) by more than 20 % of the gap: the stall rule is the binding one.
If P2 and P3 both fail, the hypothesis is refuted: the cause is elsewhere (local minima of the coordinate descent),
and it is written so. Nothing is re-run on rock salt or the simple cubic sum in this round.

## Controls
K1: with both variables unset, `opt` on this function reproduces 2.379065 (27 starts) and on rock salt 1.939923.
K2: no run may return a value above the exact frontier + 1e-5 (tail 4e-6 at N = 1e4 divided by a slope near 0.85);
a value above it would mean that the threshold 1e-9 accepts false zeros.
