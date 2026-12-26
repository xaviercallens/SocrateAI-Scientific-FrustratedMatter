# V2 — why the float optimiser stops short (26 Dec 2026)

Producer: Claude (Anthropic), AI assistance declared. Float only. **Not reviewed.** No tier is set here.
PREREG: `../../prereg/V2_optimiser_stop.md`. Numbers copied from `out/`. Exact frontier: 2.38228611.

| sweep cap | stall rule | sigma_opt (N = 1e4, refine) | gap to exact |
|---|---|---|---|
| x1 (600) | 1e-11 | 2.3799997 | 2.29e-3 |
| x10 | 1e-11 | 2.3812534 | 1.03e-3 |
| x10 | off | 2.3821091 | 1.77e-4 |
| x100 | off | no value: stopped by the 30-minute cap | — |

Predictions: P1 **held** (gap above 1e-3 with the old settings). P2 **held** (below 1e-3 with x10 and no stall rule).
P3 **no verdict** (run capped). P4 **missed**: raising the cap alone halves the gap (2.29e-3 to 1.03e-3), so the sweep
cap binds as much as the stall rule; I had predicted that the stall rule alone was binding.
Controls: K1 pass (2.379065 and 1.939923 reproduced with the variables unset). K2 pass (no value above the exact
frontier).

Reading: the hypothesis is supported. The optimiser stopped early because the descent is slow near the frontier,
not because of a local minimum; with ten times more sweeps and no stall rule the gap falls from 2.3e-3 to 1.8e-4.
It is still a lower estimate. Not tested: whether the remaining gap closes further (capped run), other functions.

## Round V2b — rock salt and simple cubic with x10 sweeps and no stall rule (PREREG `../../prereg/V2b_rerun_lattices.md`)
| sum (N = 1e4) | old setting | new setting | change |
|---|---|---|---|
| rock salt | 1.939923 | 1.9401120 | +1.9e-4 |
| simple cubic | 1.889581 | 1.8897531 | +1.7e-4 |
| exact control (for comparison) | 2.379065 | 2.3821091 | +3.0e-3 |

Q1 **missed** and Q2 **missed**: I predicted a rise of 5e-4 to 6e-3; both sums rise by less than 2e-4.
Q3 **held** (both below their upper bounds). K1 pass (`out/v2b_k1.txt`: |Z_N| = 4.5e-9 and 1.4e-7 at the printed
abscissa). K2: phase files written.

Reading. The lattice sums react fifteen times less than the control to the same change of setting. Two readings are
possible and this round does not separate them: (a) on the lattice sums the old optimiser was already close to its
limit, so the old values were better than the control suggested; (b) the descent is stuck for another reason on the
lattice sums and ten times more sweeps do not help. Without an exact value for a lattice sum, (a) cannot be asserted.
The values remain lower estimates of the frontier of the truncated sum; at N = 1e4 that frontier itself differs from
the true one (the old runs gave 1.93986 at N = 1e4 and 1.94216 at N = 1e7).
What does not change: the certified brackets.
