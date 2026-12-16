# P1_phase_diagram: independent verification

Verifier: Claude Code session (workflow track P1, verifier role; did not produce P1). Date 2026-12-16.
Inputs read: AGENTS.md, prereg/P1_phase_diagram.md (commit 427d4ca), LOG.md, RESULT.md, p1scan/src/main.rs, analyze.py,
robust.py, cert.py. Producer files were not edited. Verifier code: `verify/` (own scripts). Verifier outputs:
`scratch/verify/` (git-ignored).

**Verdict: accept_with_notes.** Every decisive computation reproduces bit for bit. The independent re-implementations
(float energy, global search and Bain-arc solver in numpy/scipy; a Poisson-free Arb certificate) agree with every
claim. Planted faults are detected. The hand proof of P1-D is correct. Proposed tiers are confirmed as proposed:
[X] for P1-S/A/N/T/K, [B] for P1-B at the 5 points, [C] for P1-D. **No tier is promoted here (human gate).**
The notes below are wording corrections (N1-N4) and two small numerical slips (N5, N6). None changes a conclusion.

Compute: one process at a time, `ulimit -v 4000000; taskset -c 2,3 nice -n 19`, OMP/OPENBLAS threads = 1, Python -I.
Total about 31 min CPU (build 17 s, grids 915 s, probes 119 s, own search 467 s plus 40 s for one aborted attempt,
own arc 155 s, the rest < 2 min). Two foreground runs (grids, own search) passed the 10-min foreground limit of the
tool and were moved to the background by the harness. No other compute ran while they did, and both finished
(< 30 min each).

## 1. Re-runs of the producer's decisive computations

| step | command (from RESULT section 7; output redirected to scratch/verify/) | result |
|---|---|---|
| build | fresh `cargo build --release -j1` into scratch/verify/target (FO frustopt at e9ca685, FO tree clean) | ok (17 s) |
| c3 | `p1scan classtest` | `classtest_failures 0`; output identical to runs/classtest_output.txt |
| grids | `p1scan rows scratch/verify/grid_a$a.jsonl $a 81 41 40 $((a*100000))`, a = 16 11 40 10 24 6 3 | 30 625 records. After the `secs` timing field is removed, all 7 files are **identical** to the producer's scratch/grid_a*.jsonl |
| metric | `analyze.py scratch/verify/grid_a{3,...,40}.jsonl` | output **identical** to runs/it02_analysis.txt (only the paths differ): A_BCT = 0, 0, 0, 0.00123, 0.02639, 0.05400, 0.08237; c1, c2, c2' pass |
| c4 | `robust.py select` then 14 `p1scan probe` runs, then `robust.py compare` | same 208 points; 416 reruns, 0 class changes; probe files identical to the producer's (except `secs`) |
| [B] | `cert.py` | output identical to cert_output.txt, `VERDICT PASS` |

## 2. Independent re-implementations (verifier code, no frustopt / p1scan / cert.py / arblat)

**2a. Poisson-free Arb certificate, `verify/indep_cert.py`** (900 bits; output scratch/verify/indep_cert.txt).
Own BCT theta: completing the square gives |x|^2/sc = (x0 + x2/2)^2 + (x1 + x2/2)^2 + (tau/4) x2^2. So theta is a
sum over x2 of 1-D theta squares, with explicit geometric tail bounds (derivation in the file header). The energy comes
straight from the dictionary, W = (theta_L(alpha) - 1) + (A2/A1)(theta_L(beta) - 1). The wide term is summed directly
at small beta: no Poisson step, no dual lattice, no rational tau_lo (m.c.c. uses tau = sqrt2 as a ball).
- Self-check: theta_L(t) = t^{-3/2} theta_{BCT(2/tau)}(1/t) holds (balls overlap) for tau = 7/5, 1, 2. So the
  duality BCT(tau)* = BCT(2/tau), used by cert.py and by P1-D, is confirmed by an independent route.
- **All 25 intended signs are certified negative** at P1-P5. The rational tau0 values are the producer's (rebuilt with
  limit_denominator(1e6), asserted equal). After dividing by the constant-free energy, the relative gaps equal
  cert_output.txt in every printed digit (for example P5: -2.596e-3, -1.076e-2, -1.479e-4, -2.556e-5, -2.621e-5).
  Ball radii are at most 2e-253 against gaps of at least 2e-67.
- Planted faults: f1 (the P1 lattice at (16, 103/100, u = 1), FCC side) certifies `+` vs FCC. f2 (P5's lattice at
  a = 10) certifies `+` vs FCC and BCC. f3 (dictionary fault: A2/A1 = u, missing a^{-3/2}, at P4) flips the BCC and
  m.c.c. comparisons to `+`. All three are detected.

**2b. Float energy, search and arc, `verify/indep_float.py`** (own LLL, theta box from lambda_min, BFGS on a
5-parameter det-one triangular basis, Bain-arc scan and refinement):
- `realspace`: the dictionary against a direct real-space lattice sum of v(r) (s1 = 1, A1 = 1, no Poisson) at 4
  (a, x, y, lattice): worst relative difference 8.4e-16. The Poisson form of the wide term: <= 2.5e-16.
- `energy`: 1120 energies (best Gram, FCC, BCC, m.c.c.) of 280 random producer records: max relative difference
  1.1e-8. **This comes from x being stored with 10 decimals in the JSON**: dV/V = pi alpha N (2/3) ln10 dx, about
  1e-8 at a = 40 for dx = 5e-11. All differences > 1e-12 are at a = 24 and 40, as that formula predicts.
- `search`: 84 hard points, chosen as the last step of each of the two bisections and the gap midpoint, in rows
  iy = 5, 15, 25, 35. **These rows were not used by the producer's c4.** All 7 a values, 12 random starts + 3 seeds.
  **Class agreement 84/84.** Own minimum / own energy of the producer's best Gram at the same x - 1 lies in
  [-5.0e-11, +1.8e-11] (print precision; scratch/verify/float_search_samex.txt). No lower lattice was found.
- `arc` (assumes the minimiser is on the Bain arc, which 2b-search and the producer's search support at every point
  tested). Per row, it brackets the x where the best open-arc BCT beats both BCC and FCC, with brentq to 2e-8 in x:

| a | A_BCT own (41 rows, trapezoid) | producer | width at y = 0 own / producer | c/a just inside the edges at y = 0 |
|---|---|---|---|---|
| 11 | 0.00124 | 0.00123 | 0.00030 / 0.00029 | 1.1724, 1.2063 |
| 16 | 0.02638 | 0.02639 | 0.00659 / 0.00658 | 1.0765, 1.3137 |
| 24 | 0.05400 | 0.05400 | 0.01350 / 0.01350 | 1.0421, 1.3570 |
| 40 | 0.08237 | 0.08237 | 0.02059 / 0.02061 | 1.0223, 1.3834 |

  The small differences are the producer's 2e-5 bisection resolution. The edge c/a values stay strictly inside
  (1, sqrt2), so the strip edges are discontinuous in c/a (first order among lattices), as claimed.
  For a = 3, 6, 10 the check runs on **81 rows** of y, including the 40 rows between the producer's rows. At the
  exact BCC/FCC crossing x_b(y) of each row: a = 3 and 6 have **no interior local minimum** on the arc; at a = 10 the
  best open-arc lattice is above BCC = FCC by a relative margin of at least +1.70e-2 (min over 81 rows). So no BCT
  strip of any width crosses the BCC/FCC line at a <= 10 on these rows.
- `plant`: p1 (dual scale off by 1%: energy changes by 15%, far above the 1e-8 agreement) detected. p2 (strained
  m.c.c. offered as the minimiser) flagged by the norm-list test. p3 (sign of the margin at y = 0: a = 10 +1.72e-2,
  a = 11 -6.49e-3) discriminates.

**2c. Fixed-density versus coexistence, `verify/maxwell.py`.** P1 maps the minimiser at fixed density, so its
first-order edges could in principle be replaced by two-phase (common-tangent) regions. With the dropped constant
restored, f(r) = r e(r) has f'' = 2u from the wide-Gaussian mean-field term. The lattice-dependent slope jumps at the
edges are exponentially small. Common-tangent widths at y = 0 are 1e-16 (a = 11), 3e-25 (16), 1e-38 (24) and 3e-65
(40) in r, that is <= 2e-13 of the strip width. Within lattices, coexistence does not change the maps.

## 3. Planted faults in the producer's pipeline (`verify/plant_pipeline.py`, mutated copies only)

| fault | outcome |
|---|---|
| M1: one a = 10 grid point relabelled BCT | analyze.py stops (KeyError: no bisection record for the class change): detected |
| M2: hidden BCT gap of width 1e-3 inserted in one a = 10 row | A_BCT = 1.0e-4 dec^2 (expected 1e-4): detected |
| M3: self-dual point of a = 16 relabelled FCC | c1 prints FCC (detected by c1). **c2 and c2' stay 41/41 and 3321/3321** (note N7) |
| M4: one probe class flipped | robust.py compare reports 1 change: detected |

classtest (c3) has 18 planted inputs with 0 failures. Its non-vacuity was checked by reading class_of: FCC/BCC by
classify at 1e-6, aut != 16 gives "other", a norm fit over 40 norms with tolerance 1e-6, and the interval
1 < c/a < sqrt2.

## 4. Hand proofs re-derived

- **P0-D in P1 coordinates.** A covolume-1/rho lattice rho^{-1/3} L gives e^{-r^2/s1^2} = e^{-pi alpha |y|^2} with
  alpha = rho^{-2/3}/(pi s1^2). With rho = r rho* and rho*^{-2/3} = pi s1 s2: alpha = a r^{-2/3} = a lam^{-1/2} and
  beta = r^{-2/3}/a. Correct (and checked numerically in real space, section 2b).
- **P1-D [C].** Poisson at covolume one: theta_L(beta) - 1 = beta^{-3/2}(theta_{L*}(q) - 1) + beta^{-3/2} - 1, with
  q = 1/beta = a r^{2/3} and beta^{-3/2} = a^{3/2} r. So E/A1 = (theta_L(alpha) - 1) + u r (theta_{L*}(q) - 1) + C(r, u).
  At (1/r, 1/u): alpha' = q, q' = alpha, u'_eff = 1/(u r). Hence E'(L*)/A1 = (u r)^{-1} E(L)/A1 + C'. The map L -> L*
  is a bijection of covolume-one lattices, so minimisers correspond. BCT(tau)* = BCT(2/tau) (FCC <-> BCC, c/a ->
  sqrt2/(c/a)) is checked in 2a. **Correct.** The window W is symmetric under (x, y) -> (-x, -y), so the map is
  point-symmetric within W.
- P1-B carries no hand proof beyond the dictionary; the tail bound of cert.py (6 e^{-cK1^2}/(1 - e^{-cK1})
  (1 + sqrt(pi/c))^2 over |x|_inf >= K+1, with Q >= mu |x|^2) was re-derived and is valid. The transfer of mu from
  tau_lo to tau holds because G(tau) - G(tau_lo) = diag(0, 0, (tau - tau_lo)/4) >= 0. Correct.

## 5. Claim-by-claim

| id | proposed tier | verifier finding | status |
|---|---|---|---|
| P1-D | [C] (+[X] 7 x 3321 points) | hand proof re-derived; duality identity confirmed in Arb by a Poisson-free route | confirmed [C] |
| P1-S | [X] | grids bit-identical; independent search 84/84 at new hard points; independent arc edges and first-order c/a jumps reproduced on all 41 rows | confirmed [X], wording N1-N2 |
| P1-A | [X] | reproduced exactly; independent arc areas agree to 1e-5 dec^2 | confirmed [X] |
| P1-N | [X] | reproduced; independent 81-row check finds no BCT at the BCC/FCC line for a = 3, 6, 10 (a = 10 margin +1.7%) | confirmed [X], **wording N3** |
| P1-B | [B] at 5 points | 25/25 signs certified independently (own theta, no Poisson, no arblat); gaps equal to all printed digits; planted reversals detected | confirmed [B] (as stated: not a global-minimiser certificate) |
| P1-T | [X] | reproduced (same code path, not independently recomputed) | confirmed [X] (reproduction only) |
| P1-K | [X] | kill not triggered: BCT grid points off (0,0) for a >= 11, and [B] points P1-P5 off the self-dual point show that FCC, BCC and m.c.c. are not minimal there | confirmed [X] |

## 6. Notes (overclaims and slips)

- **N1 (sampled vs continuum).** "one strip ... crossing the whole window in y (every row of the grid)": shown on the
  41 sampled rows (dy = 0.1). Continuity between rows is plausible (widths are constant to 1e-5) but not shown. Say
  "on each of the 41 rows".
- **N2 (first order).** "both edges are first-order lines" is a statement about the T = 0 lattice minimiser at fixed
  density (a jump of c/a along the Bain arc). Section 2c shows that lattice two-phase coexistence is negligible
  (<= 2e-13 of the width). Non-lattice states and T > 0 are untouched (AGENTS rules 5, 6). Suggest "first-order among
  lattices at T = 0".
- **N3 (P1-N resolution, an overclaim as worded).** "no intermediate BCT anywhere in W at the resolution used ...
  strips narrower than about 4e-5 in x are not excluded". The 2e-5 bisection resolution applies only across grid
  cells where the class changes (the BCC/FCC line). Elsewhere the resolution is the grid itself (dx = 0.005,
  dy = 0.1): a BCT island inside a uniform BCC or FCC block, or between rows, would not be bisected. The verifier's
  81-row arc check strengthens the claim along the line. Suggested wording: "no intermediate BCT at any of the 3321
  grid points, and none across the BCC/FCC line to 4e-5 in x on the 41 rows (81 rows in the verifier's arc check);
  islands narrower than the grid step away from the line are not excluded."
- **N4 (lattices only / global).** Correctly scoped in RESULT section 6. P1-S/A/N/T rely on a float multistart
  (not exhaustive); the verifier's search is also float and multistart. This is consistent with [X]; no change needed.
- **N5 (slip).** "relative density width about 0.07%, 1.5%, 3.1%, 4.7%" are ln10 * dx (log widths). The relative
  widths 10^dx - 1 are 0.067%, 1.53%, 3.16%, 4.86%. Say "log-density width" or use the second set.
- **N6 (slip).** Strip tilt at a = 40: runs/boundaries.csv gives 0.0049-0.0050 in x per decade of u (linear fit,
  endpoints, or near y = 0), not 0.0052. a = 16: 0.0126-0.0127 (as stated).
- **N7 (control design, no effect on results).** c2 and c2' accept an FCC/BCC pair whenever V_FCC/V_BCC is within
  1e-12 of 1. At (0,0) this holds exactly for every a (self-duality), so both checks are blind there to an FCC/BCC
  mislabel of the self-dual point (planted M3). Only c1 catches it, and c1 is printed, not asserted. The real run
  prints m.c.c. for a >= 11, so the results stand. Suggest an assertion for c1.
- **N8 (minor).** The tie exemption for the a <= 10 self-dual points (BCC at a = 3, 6; FCC at a = 10, relative tie
  <= 6e-15) is correct (T3, and planted C5 in cert.py). The analysis summary prints "BCC"/"FCC" for (0,0), whereas
  RESULT says "FCC/BCC tie", which is the right reading.

## 7. Files

- verify/indep_cert.py: Poisson-free Arb certificate (25 signs + 3 planted faults). Run: venv-arb python -I.
- verify/indep_float.py: own energy, real-space dictionary check, global search, Bain-arc edges, planted faults
  (modes energy / realspace / search / arc / plant). Run from experiments/P1_phase_diagram with venv-jax-uv python -I.
- verify/search_vs_prodgram.py: same-x comparison of the own minima with the producer's best Grams.
- verify/maxwell.py: common-tangent widths at the strip edges.
- verify/plant_pipeline.py: planted faults in analyze.py / robust.py on mutated copies.
- Outputs (git-ignored): scratch/verify/{classtest.txt, grid_a*.jsonl, analysis.txt, probe_*.jsonl, cert_rerun.txt,
  indep_cert.txt, float_*.txt, maxwell.txt, plant_pipeline.txt}.
