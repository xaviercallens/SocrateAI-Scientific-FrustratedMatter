# P1_phase_diagram result: T = 0 LATTICE phase diagram of two-Gaussian potentials in (density, A2/A1)

Producer report, 2026-12-16. NOT verified (producer != verifier; needs an independent VERIFY.md). Every tier below is
PROPOSED. Preregistration: ../../prereg/P1_phase_diagram.md (commit 427d4ca, unchanged; one extra control c2' added,
see section 4). Log: LOG.md (4 iterations of 12, about 19 min CPU of 120, plus about 1 min of builds).

**Scope. Lattices only (one particle per primitive cell), zero temperature, inside the window W below.** Nothing here
says anything about non-lattice configurations (C8 open). P2 established only the local stability of m.c.c. at a = 16
and rho = rho* (u = 1); it does not cover any other point of these diagrams.

Setting (prereg): v(r) = A1 e^{-r^2/s1^2} + A2 e^{-r^2/s2^2}, a = s2/s1, rho* = (pi s1 s2)^{-3/2},
u = (A2/A1) a^{3/2}. Coordinates x = log10(rho/rho*), y = log10 u; window W = [-0.2, 0.2] x [-2, 2] (1.6 decades^2).
For a given a, A2/A1 = u a^{-3/2}, so y is log10(A2/A1) shifted by (3/2) log10 a. Energy by the exact dictionary P0-D:
E/A1 = (theta_L(alpha) - 1) + (A2/A1)(theta_L(beta) - 1), lam = (rho/rho*)^{4/3}, alpha = a lam^{-1/2},
beta = 1/(a lam^{1/2}). Self-dual point of each a: (x, y) = (0, 0).
Direction convention: P0's corrected direction (BCC at lower density, FCC at higher density) is used throughout;
docs/DICTIONARY.md (D1) was NOT edited (human gate).

## 1. Statements and proposed tiers

| id | statement | proposed tier |
|---|---|---|
| P1-D | Exact duality of the plane: (x, y) -> (-x, -y) maps the energy of L to a positive multiple of the energy of L* plus a constant, so the lattice phase diagram is point-symmetric about the self-dual point with FCC <-> BCC and BCT(c/a) <-> BCT(sqrt2/(c/a)) | [C] (section 3); checked [X] on 7 x 3321 grid points, 0 exceptions |
| P1-S | For a in {11, 16, 24, 40}: in W the numerical global lattice minimiser is BCC on the low-density side, FCC on the high-density side, and an intermediate BCT (1 < c/a < sqrt2, on the Bain arc) in ONE strip through (0, 0) crossing the window in y on every one of the 41 sampled rows (between rows: not checked). The c/a of the BCT minimisers never reaches 1 or sqrt2 at the strip edges (jumps to BCC/FCC), so both edges are first order among lattices, at T = 0 and fixed density (as in T6 for u = 1) | [X] |
| P1-A | Metric: A_BCT(a) (decades^2 of W) = 0, 0, 0, 0.00123, 0.02639, 0.05400, 0.08237 for a = 3, 6, 10, 11, 16, 24, 40 (0, 0, 0, 0.077%, 1.65%, 3.37%, 5.15% of W) | [X] |
| P1-N | For a in {3, 6, 10} (< a_c): no intermediate BCT anywhere in W at the resolution used; the diagram is BCC / FCC separated by one first-order line through (0, 0) (where T3 gives the FCC/BCC tie). The resolution of about 4e-5 in x holds only across the BCC/FCC class change; elsewhere it is the grid itself (dx = 0.005, dy = 0.1), so BCT islands inside uniform BCC or FCC regions, or between rows, are not excluded | [X] |
| P1-B | Certified [B] at five points: a BCT lattice with exact rational (c/a)^2 strictly between 1 and 2 has strictly lower energy than FCC, BCC, m.c.c. and its two arc neighbours (tau0 +- 0.01) at (a, rho/rho*, u) = (16, 103/100, 10), (16, 1, 6/5), (40, 49/50, 1/10), (24, 101/100, 1), (11, 5001/5000, 1). This does NOT certify that this BCT lattice is the global lattice minimiser there | [B] (+ dictionary P0-D [C]) |
| P1-T | The finite-a strip approaches the tropical strip of P0 (Theorem W with s_a = log(u lam^{3/4})/(pi alpha)) slowly: Jaccard overlap on the grid 0, 0, 0, 0.016, 0.167, 0.384, 0.554 (a = 3 ... 40); strip width at y = 0: 0.00029, 0.00658, 0.01350, 0.02061 (a = 11, 16, 24, 40) vs the limit 0.03689 | [X] |
| P1-K | Kill criterion NOT triggered: for a >= 11 the BCT region has positive area and contains grid points with u != 1 and rho != rho* | [X] (with P1-B [B] points off the self-dual point) |

Combined physical reading (lattices only, T = 0, [X] except where marked): for a narrow strong core plus a wide weak
corona with width ratio 11 <= s2/s1 <= 40, the m.c.c. state of T1-T2 is not an isolated point: it sits on a strip of
intermediate BCT lattices (c/a sliding along the Bain arc) that runs across every amplitude ratio tested
(10^-2 <= u <= 10^2) at a density within a few per cent of a u-dependent value; the strip widens with s2/s1
(relative density width about 0.067% at a = 11, 1.53% at a = 16, 3.16% at a = 24, 4.86% at a = 40, from the x-widths at y = 0).
For s2/s1 <= 10 no BCT phase was found in W.

## 2. Metric, baseline, kill
Metric A_BCT(a), target > 0 for at least one a with the region not reduced to (0, 0): met for a = 11, 16, 24, 40.
Baseline 0 (T1-T3 speak only at (0, 0); P0-P gives a strip only in the limit a -> infinity).

| a | A_BCT (dec^2) | fraction of W | BCT grid points (off (0,0)) | strip x-width at y = 0 | Jaccard vs tropical | (0,0) minimiser | c/a range of BCT minimisers |
|---|---|---|---|---|---|---|---|
| 3 | 0 | 0 | 0 | - | 0 | FCC/BCC tie | - |
| 6 | 0 | 0 | 0 | - | 0 | FCC/BCC tie | - |
| 10 | 0 | 0 | 0 | - | 0 | FCC/BCC tie | - |
| 11 | 0.00123 | 0.077% | 5 (4); 36 more rows through the gap step | 0.00029 | 0.016 | m.c.c. | [1.1647, 1.2142] |
| 16 | 0.02639 | 1.649% | 51 (50) | 0.00658 | 0.167 | m.c.c. | [1.0738, 1.3171] |
| 24 | 0.05400 | 3.375% | 117 (116) | 0.01350 | 0.384 | m.c.c. | [1.0412, 1.3582] |
| 40 | 0.08237 | 5.148% | 169 (168) | 0.02061 | 0.554 | m.c.c. | [1.0220, 1.3837] |

The x-width of the strip is nearly constant in y (a = 16: 0.00658 at y = 0, 0.00662 at y = +-2) and the strip is
tilted: its centre moves by about +0.0127 (a = 16), +0.0049 to +0.0050 (a = 40) in x per decade of u, i.e. a larger corona
amplitude needs a higher density, with a tilt that decreases with a (as s_a = log(u_eff)/(pi alpha) predicts). The
BCC/FCC line for a <= 10 is tilted the same way and more steeply (a = 3: x from about -0.17 to +0.17 across W).
Full maps (ASCII), per-row widths and search diagnostics: runs/it02_analysis.txt; every bisected boundary:
runs/boundaries.csv.

## 3. Duality of the plane, P1-D [C]
With r = rho/rho*, lam = r^{4/3}: alpha = a r^{-2/3}, q := 1/beta = a r^{2/3}. Poisson on the wide term (covolume one):
theta_L(beta) - 1 = beta^{-3/2}(theta_{L*}(q) - 1) + beta^{-3/2} - 1, with beta^{-3/2} = a^{3/2} r. Hence, up to an
L-independent constant, E/A1 = (theta_L(alpha) - 1) + u_eff (theta_{L*}(q) - 1), u_eff = (A2/A1) a^{3/2} r = u r.
At the mirrored point (r', u') = (1/r, 1/u): alpha' = a r^{2/3} = q, q' = a r^{-2/3} = alpha, u'_eff = 1/(u r) = 1/u_eff.
So E'(L*)/A1 = (theta_{L*}(q) - 1) + u_eff^{-1} (theta_L(alpha) - 1) + const = u_eff^{-1} E(L)/A1 + const', a positive
multiple of E(L) plus a constant. Minimisers correspond by L <-> L*. Since BCT(c/a)* = BCT(sqrt2/(c/a)) up to rotation
(also checked in Arb against the explicit dual Gram, cert.py cross-check), FCC <-> BCC and the BCT strip maps to itself.
At u = 1 this is the self-duality of f_a. QED. Numerical check: 3321/3321 grid points consistent for each a (the code is
not symmetric: the narrow term is summed on L, the wide one on L*).

## 4. Controls
- c1 (self-dual point, uses T1-T3): (0, 0) gives m.c.c. (c/a = 1.189207115 = 2^{1/4}) for a = 11, 16, 24, 40 and an
  FCC/BCC tie (relative difference <= 6e-15) for a = 3, 6, 10. Pass.
- c2 / c2' (duality on x = 0 and on the whole plane): 0 exceptions for every a. c2' was added after the prereg (an
  extra check, it does not replace any preregistered one).
- c3 (planted classifier inputs, `p1scan classtest`, runs/classtest_output.txt): 18 inputs (exact FCC/BCC/m.c.c.,
  BCT c/a = 1.2, 1.0001, 1.6, 0.8, cubic-axis Bain strains of FCC by +-1e-3, generic shears of FCC/BCC, an
  orthorhombic, a simple tetragonal and the simple cubic lattice, bct(1), bct(sqrt2), bct(2^{1/4})): 0 failures. The
  near-endpoint cases (c/a = 1.0001; FCC Bain-strained by 1e-3) are classified BCT, not FCC/BCC, so the metric cannot be
  inflated or deflated by the endpoint tolerance; simple tetragonal (also 16 automorphisms) is rejected by the norm fit.
- c4 (search robustness, runs/it03_robust.txt): the 208 hardest points (last two steps of every bisection and every gap
  midpoint, rows y = -2, -1, 0, 1, 2, all a) rerun with 400 starts under two start distributions: 416 reruns, 0 changes
  of the best class. Non-vacuity: the random starts alone reach the best minimum (fewer than 5 random hits at only 2 of
  about 30 000 solved points), not only the four seeds.
- Gap detection (non-vacuity of P1-N): at a = 11 the strip lies between grid points in 36 of 41 rows and is found
  there by the gap step (width about 3e-4), so a strip of that width at a <= 10 would have been found.
- Search health: 0 non-converged starts except a = 24 (7) and a = 40 (46) of about 200 000 starts each; best
  minimiser never above the Bain-arc minimum; smallest Hessian eigenvalue of the best positive at every solved point;
  no minimiser classified "other" or "BCTx" anywhere.
- [B] planted controls (cert.py): the BCT lattice of P1 certified ABOVE FCC at (16, 103/100, u = 1) and above BCC at
  the dual point (16, 97/100, 1); BCT(7/5) certified above FCC and BCC at a = 10, (0, 0) (T3 side); W(FCC) - W(BCC)
  at a = 10, (0, 0) is a ball containing 0 of radius 2e-90 (exact duality tie). All as intended.

## 5. Certified points, P1-B [B] (cert_output.txt)
Own BCT theta routine in Arb (256 bits), grouped by (n1, m) with 4Q = n1 + tau m, rigorous tail from P0 arblat
(certified lower bound of lambda_min of G(tau_lo), tau_lo <= tau), cross-checked against arblat on 4 rational lattices
(direct and explicit-dual Gram: all overlap). Relative energy gaps d/W(BCT(tau0)):

| point | a | rho/rho* | u | A2/A1 | tau0 = (c/a)^2 (c/a) | vs FCC | vs BCC | vs m.c.c. | vs tau0 +- 0.01 |
|---|---|---|---|---|---|---|---|---|---|
| P1 | 16 | 103/100 | 10 | 0.15625 | 1032129/725863 (1.192449) | -0.191 | -0.213 | -1.33e-4 | -2.2e-4, -2.2e-4 |
| P2 | 16 | 1 | 6/5 | 0.01875 | 1134767/843825 (1.159651) | -0.316 | -0.115 | -1.12e-2 | -2.4e-4, -2.4e-4 |
| P3 | 40 | 49/50 | 1/10 | 3.95e-4 | 855489/665399 (1.133878) | -9.55 | -0.917 | -0.587 | -3.1e-3, -3.0e-3 |
| P4 | 24 | 101/100 | 1 | 8.51e-3 | 1558045/954106 (1.277885) | -0.122 | -2.57 | -0.341 | -4.1e-4, -4.4e-4 |
| P5 | 11 | 5001/5000 | 1 | 2.74e-2 | 229655/159727 (1.199082) | -2.60e-3 | -1.08e-2 | -1.48e-4 | -2.6e-5, -2.6e-5 |

All 25 signs certified negative. P1-P3 have u != 1; P1, P3, P4, P5 have rho != rho*. Tier: [B] for each inequality
as stated, using the dictionary P0-D ([C], verified in P0 with notes) to read it as a statement about v(r).

## 6. What is NOT shown
- Lattices only. No statement about non-lattice periodic or general configurations (C8 open); P2's local stability
  result is for m.c.c. at a = 16, rho = rho*, u = 1 only. Cluster or multi-particle-per-cell phases are not considered.
- The phase diagram, areas, widths and boundaries are [X] (multistart, not exhaustive). C4 is NOT proved; the [B]
  points show only that one BCT lattice beats FCC, BCC, m.c.c. and two arc neighbours, not all lattices.
- Nothing outside W (|log10(rho/rho*)| <= 0.2, |log10 u| <= 2), nothing at width ratios other than the seven computed,
  no location of the threshold in a at which the strip appears (between 10 and 11 here; whether it is a_c for every
  u is not shown), no strip narrower than about 4e-5 in x at a <= 10 (this resolution holds only along the BCC/FCC line; see P1-N).
- No T > 0 statement, no real material.
- Not verified by a second agent. No novelty claim (no literature review recorded for these diagrams; AGENTS rule 7).

## 7. Commands a verifier must re-run (cores 2,3; one process at a time)
    cd experiments/P1_phase_diagram
    ulimit -v 4000000; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    (cd p1scan && CARGO_TARGET_DIR=../scratch/target taskset -c 2,3 nice -n 19 cargo build --release -j1)
    B="taskset -c 2,3 nice -n 19 scratch/target/release/p1scan"
    PYN="taskset -c 2,3 nice -n 19 /mnt/data/xdev-cache/venv-jax-uv/bin/python -I"
    PYA="taskset -c 2,3 nice -n 19 /mnt/data/xdev-cache/venv-arb/bin/python -I"
    $B classtest                                                  # expect classtest_failures 0
    for a in 16 11 40 10 24 6 3; do $B rows scratch/grid_a$a.jsonl $a 81 41 40 $((a*100000)); done   # ~15 min total
    $PYN analyze.py scratch/grid_a{3,6,10,11,16,24,40}.jsonl      # expect the table of section 2 (runs/it02_analysis.txt)
    $PYN robust.py select 3,6,10,11,16,24,40 > scratch/probe_points.txt
    while read a pts; do for s in gauss reduced; do $B probe scratch/probe_${s}_a$a.jsonl $a 400 $((a*1000+77)) $s $pts; done; done < scratch/probe_points.txt
    $PYN robust.py compare scratch/probe_*_a*.jsonl               # expect 416 reruns, 0 class changes (~2 min)
    $PYA cert.py                                                  # expect VERDICT PASS (< 1 s)
Deterministic seeds: the grid files must reproduce bit for bit on the same build. The verifier should also re-derive
P1-D by hand (section 3), check the classifier logic (p1scan/src/main.rs, class_of) and the metric code
(analyze.py: run edges from the two-edge bisection, hidden strips from the gap records), and ideally recompute a few
grid points with an independent minimiser (the producer used the FO frustopt library for both search and energies).

Wording corrected on 16 December 2026 after VERIFY.md (no number recomputed by the producer; the corrected values are the verifier's).
