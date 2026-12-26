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
