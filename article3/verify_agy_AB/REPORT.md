# Independent Verification Report — Article 3 (PREREG A+B)

**Scope:** `<repo>/article3/PREREG_AB.md`, `<repo>/article3/PREREG_AB.sha256`, `<repo>/article3/RESULT_AB.md`, `<repo>/article3/ab_analyse.py`, `<repo>/article3/ab_output.txt`, `<repo>/article3/zeroscan/src/main.rs`, `<repo>/article3/scans/`
**Worktree commit:** `e54c178` (PREREG commit: `04db93e`)
**Verification directory:** `<repo>/article3/verify_agy_AB/`
**Status:** Final (all verification steps completed). No tier is set or proposed.

---

## 1. Summary Table of Claims and Verdicts

Verdict vocabulary: `{confirmed, partly confirmed, discrepancy, not run}`.

| Claim | Producer value | Verifier value | Verdict |
|---|---|---|---|
| **Frozen SHA-256 hashes** (`<repo>/article3/PREREG_AB.sha256` for 3 files) | `PREREG_AB.md`: `0465d8fe...`; `ab_analyse.py`: `9bba9535...`; `zeroscan/src/main.rs`: `f181eb92...` | All 3 SHA-256 digests match byte-for-byte (`<repo>/article3/verify_agy_AB/recompute_stats_and_mutant_out.txt`) | confirmed |
| **Git history order** (`PREREG_AB.md` commit precedes scan commit) | Frozen before scans | `04db93e` (`2026-12-25 19:58:26 +0100`) is a strict ancestor of `e54c178` (`2026-12-25 20:07:09 +0100`, `523s` earlier), with 0-byte diff on all frozen files | confirmed |
| **First 3 shells from crystal definitions** (2 controls + 5 new cases) | `zns`: `(3,-4),(8,12),(11,-12)`; `cscl`: `(3,-8),(4,6),(8,12)`; `cuprite_O`: `(3,-4),(11,-12),(12,16)`; `perov_A`: `(2,-24),(3,32),(4,12)`; `perov_B`: `(1,-12),(3,16),(4,24)`; `perov_O`: `(1,8),(2,-8),(4,-12)`; `wurtzite`: `(27,-4),(72,12),(75,-1)` | Exact match across both independent evaluators (`completeness_ap` and `ewald_arb_verify.py`); Madelung constants at `s = 1/2` match literature to 14–15 digits | confirmed |
| **Frozen `T2`, expected phase, `rho`, and Rouché constant `0.467`** | Table in `<repo>/article3/PREREG_AB.md` | 80-digit `mpmath` recomputation matches every `T2` to `< 5e-11`, every `rho` to `< 5e-5`, and `1 - exp(-0.2*pi) = 0.466512` (`0.467`) | confirmed |
| **All 41 reported zeros of the 5 new cases are genuine simple zeros** | 41 zeros in `<repo>/article3/ab_output.txt` (`4N` filter `< 1e-3`, 0 dropped) | All 41 evaluated in certified >42-digit Arb Ewald (`max |Z(ab_6dec)| = 6.73e-5`, `max |Z(scan_10dec)| = 7.24e-5`, `max root shift = 3.10e-5`), and all 41 have small-square winding `= 1` on `[sigma +/- 1e-3] x [t +/- 1e-3]` (`completeness_ap` + 15 Arb-certified squares) | confirmed |
| **Controls `zns` and `cscl` completeness, zero counts, and `x`** | `zns`: `n=11, x=11`; `cscl`: `n=9, x=6` | Continuous Argument Principle & fine grid: `zns` `n=11, x=11` (`P = 1/48828125 = 2.05e-8`); `cscl` `n=9, x=6` (`P = 5989/1953125 = 3.07e-3`) | confirmed |
| **`cuprite_O` completeness, offsets, binomial tail, verdict** (`[1.55, 2.10] x [10, 300]`) | `n=9, x=4, P=8.56e-2 -> H refuted` | Argument Principle winding `= 9` (0 missed); `x=4`, exact `P = 167269/1953125 = 0.085642 -> H refuted` | confirmed |
| **`perov_A` completeness, offsets, binomial tail, verdict** (`[1.55, 2.25] x [10, 300]`) | `n=16, x=13, P=2.48e-7 -> H supported` | Argument Principle winding `= 16` (0 missed); `x=13`, exact `P = 1513/6103515625 = 2.4789e-7 -> H supported` | confirmed |
| **`perov_B` completeness, offsets, binomial tail, verdict** (`[1.55, 1.97] x [10, 300]`) | `n=2, x=2, P=4.00e-2 -> inconclusive (n < 8)` | Argument Principle winding `= 2` (0 missed); both roots 45-digit Arb-certified; `x=2`, exact `P = 1/25 = 0.04 -> inconclusive (n < 8)` | confirmed |
| **`perov_O` completeness, offsets, binomial tail, verdict** (`[1.55, 1.96] x [10, 300]`) | `n=3, x=3, P=8.00e-3 -> inconclusive (n < 8)` | Argument Principle winding `= 3` (0 missed); all 3 roots 45-digit Arb-certified; `x=3`, exact `P = 1/125 = 0.008 -> inconclusive (n < 8)` | confirmed |
| **`wurtzite` window completeness & zero count** (`[1.55, 2.15] x [10, 300]`) | `n=11, x=11, P=2.05e-8 -> H supported` | **1 missed zero found**: Argument Principle winding `= 12` and fine grid `= 12`; missed zero `1.5537439062... + 83.4402555163...i` certified in 42-digit Arb Ewald (Arb sq wind `= 1`, offset `+0.025`, in band), changing count to **`n=12, x=12, P = 1/244140625 = 4.10e-9`** (verdict still `H supported`) | discrepancy |
| **Prediction A (Spearman `rho` vs `x/n` for new crystals with `n >= 8`)** | `inconclusive: 3 crystals with n >= 8 (4 needed)` | Confirmed (`cuprite_O`, `perov_A`, `wurtzite` — still 3 crystals after including missed `wurtzite` zero) | confirmed |
| **Negative control (golden-ratio period `phi * T2`)** | `P` between `0.40` and `1` everywhere (`P > 0.01`) | Confirmed as coded in `ab_analyse.py` (`P` in `[0.4019, 1.0000]`; `0.9313` for 12-zero `wurtzite`). `ab_analyse.py` omits `- ph` (`0.5` on `cuprite_O`); with `ph = 0.5`, `cuprite_O` gives `5/9`, `P = 0.0196 > 0.01` (still passes, though `< 0.40`) | partly confirmed |
| **Truncation adequacy at `sigma = 1.55`** (`zeroscan` sharp cutoff `N` and `4N`) | Heuristic `|s| N^(1/2 - sigma)` (`3.5e-4..2.8e-3`); `4N` filter `< 1e-3` | Confirmed across all 7 cases (`max |Z - Z_N| <= 2.17e-4`, `max |Z - Z_{4N}| <= 4.61e-6`, `13x–250x` below heuristic and `>200x` below `1e-3` filter) | confirmed |
| **Wording & claims of `<repo>/article3/RESULT_AB.md` vs `<repo>/article3/ab_output.txt`** | Consistent summary | (1) Line 26 falsely claims controls `zns` (`0.70: 1.00`) and `cscl` (`4.00: 0.67`) "fit the same order" of decreasing `x/n` with `rho` as the 3 new cases (`0.08: 1.00`, `0.31: 0.81`, `1.24: 0.44`) — 2 inversions when pooled; (2) Line 29 "both give 11 of 11" fails on true `wurtzite` count (`12 of 12`) | discrepancy |
| **Crystal mutant tests** (wrong charge changes first shells and destroys zeros) | Required sensitivity check | Both Mutant A (flipped Cu charge `-1 -> +1` in `cuprite_O`) and Mutant B (neutral A/B charge swap `+2 <-> +4` in `perov_A`) change the first shells and raise `|Z|` at true zeros from `< 1.1e-4` to `0.80` and `2.65` | confirmed |

---

## 2. Task 1 & Task 2 — Independent Evaluators, Precision Reached, Zero Validity, and Completeness

We implemented two distinct summation methods independent of `<repo>/article3/zeroscan/src/main.rs`:
1. **Smooth `erfc`-tapered Dirichlet evaluator & continuous Argument Principle scanner** (`<repo>/article3/verify_agy_AB/completeness_ap/src/main.rs`, outputs `<repo>/article3/verify_agy_AB/completeness_ap_out.txt` and `<repo>/article3/verify_agy_AB/completeness_ap_wurtzite_out.txt`):
   - Builds shell coefficients independently from the integer lattice definitions in `<repo>/article3/zeroscan/src/main.rs` comments and asserts agreement with brute-force 3D enumeration up to `n = 2000` (cubic) and `5000` (`wurtzite`).
   - Sums $Z_{\text{taper}}(s) = \sum_{n \le N_{\text{taper}}} a(n)\,\tfrac{1}{2}\operatorname{erfc}(10.5(\sqrt{n/N_{\text{taper}}} - 0.63))\,n^{-s}$ up to $N_{\text{taper}} = 480{,}000\text{--}500{,}000$ (cubic) and $2{,}200{,}000$ (`wurtzite`), reaching **$\sim 10^{-11}\text{--}10^{-13}$ precision** at $\sigma \ge 1.535$.
   - Computes the continuous Argument Principle winding $\frac{1}{2\pi}\Delta_{\partial R}\arg Z(s)$ (exact multiplicity count of zeros in $R$ since neutral-crystal $Z(s)$ is entire and has no poles) across $\Delta t = 5.0$ strips with recursive adaptive boundary refinement (`max_step_darg <= 0.15 rad`), backed by a padded $0.015 \times 0.015$ 2D grid scan and small-square winding ($d = 10^{-3}$).
2. **Certified Arb complex ball-arithmetic 3D Theta-Mellin / Ewald evaluator** (`<repo>/article3/verify_agy_AB/ewald_arb_verify.py`, output `<repo>/article3/verify_agy_AB/ewald_arb_verify_out.txt`):
   - Evaluates the 3D Poisson-summation Theta-Mellin split at $u = \lambda$ using incomplete gamma functions $\Gamma(s, \pi\lambda n)$ and $\Gamma(\tfrac{3}{2}-s, \pi |k|^2/\lambda)$ with explicit complex-strip direct and reciprocal tail bounds added directly to `flint.acb` balls at adaptive precision `max(300, ceil(pi |t| / (2 ln 2)) + 220)` bits (`300..900` bits).
   - **Precision reached**: Worst ball radius across all refined roots is **`2.30e-43` (`> 42` certified decimal digits)** (`<= 9.82e-45` on cubic crystals). Ewald $\lambda$-invariance $|Z_\lambda(1.62+140i) - Z_{1.25\lambda}(1.62+140i)| \le 2.23 \times 10^{-43}$ holds on all 7 crystals, and $Z(1/2)$ reproduces the literature Madelung constants of `ZnS` (`1.638055053388789`), `CsCl` (`1.762674773070988`), and ideal `wurtzite` (`1.641321627371949`).

### Findings on Zero Validity and Window Completeness
- **All 41 reported zeros of the 5 new cases confirmed**:
  - In Arb ball arithmetic across all 41 producer zeros, $\max |Z(s_{\text{ab,6dec}})| = 6.725 \times 10^{-5}$ (`perov_B` `#1`), $\max |Z(s_{\text{scan,10dec}})| = 7.244 \times 10^{-5}$ (`perov_B` `#2`), and the maximum root displacement between `zeroscan`'s $N$-truncated root and the 42-digit Arb true root is $3.101 \times 10^{-5}$ (`wurtzite` `#1` at $t = 281.64$).
  - Every single one of the 41 zeros has small-square winding number `= 1` on $[\sigma \pm 10^{-3}] \times [t \pm 10^{-3}]$ (38/38 in `completeness_ap` across `cuprite_O`, `perov_A`, `perov_B`, `wurtzite`, plus 15 producer roots — including all 2 of `perov_B`, all 3 of `perov_O`, and boundary/close-pair roots of `cuprite_O`, `perov_A`, `wurtzite` — certified via rigorous Arb ball-arithmetic contour winding `= 1` with $|Z(s_{\text{true}})| \le 2.28 \times 10^{-39}$).
- **1 missed zero discovered in `wurtzite` (`[1.55, 2.15] x [10.0, 300.0]`)**:
  - Continuous Argument Principle on `[1.55, 2.15] x [10.0, 300.0]` gives **`total_winding = 12`** (`min |Z| = 1.1909e-4` on boundary), whereas `<repo>/article3/ab_output.txt` and `<repo>/article3/RESULT_AB.md` report `n = 11`.
  - Both our padded fine grid (`1.5537439062 + 83.4402555163i`, `|Z_taper| = 1.03e-16`) and our Arb Ewald solver isolate and certify the 12th zero in strip `[80, 85]`:
    $$s_{\text{missed}} = 1.553743906237930634873588837 + 83.44025551626851622048606223\,i$$
    with $|Z(s_{\text{missed}})| \le 5.55 \times 10^{-41}$ (ball radius $\le 1.22 \times 10^{-43}$) and certified Arb winding `= 1` on the square $[1.552744, 1.554744] \times [83.439256, 83.441256] \subset (1.55, 2.15) \times (10, 300)$ ($\min_{\partial\square}|Z| = 3.12 \times 10^{-5}$).
  - **Cause**: `<repo>/article3/scans/wurtzite.txt` invoked `zeroscan` on unpadded `[1.55, 2.15]` with step `ds = 0.025`; because $\sigma_{\text{missed}} \approx 1.553744$ lies $0.00374$ from boundary row `i = 0` (`1.550`) vs. $0.02126$ from row `i = 1` (`1.575`), $|Z|$ had its discrete grid minimum on row `i = 0`, which `<repo>/article3/zeroscan/src/main.rs` line 197 (`if ok && i > 0 && i < ns - 1`) discards.
  - **Effect on verdict**: Since $83.4402555163 / T_2 = 13.025343$, its beat offset is $+0.025 \in [-0.1, 0.1]$ (in band near $13\,T_2$). Thus `wurtzite` changes from `(n = 11, x = 11, P = 2.05e-8)` to **`(n = 12, x = 12, P = 4.10e-9)`**; its verdict remains `H supported`, and Prediction A remains `inconclusive` (still 3 crystals with `n >= 8`).
- **Zero missed zeros in the other 6 windows**: Continuous Argument Principle windings match the reported counts on `zns` (`11`), `cscl` (`9`), `cuprite_O` (`9`), `perov_A` (`16`), `perov_B` (`2`), and `perov_O` (`3`). Left-collar checks on `[1.535, 1.550] x [t0, t1]` found 7 nearby zeros across the crystals, all at $\sigma \le 1.547603 < 1.55$.

---

## 3. Task 3 & Task 4 — Statistical Recomputations, Protocol & Truncation Judgment, and Text Audit

Output: `<repo>/article3/verify_agy_AB/recompute_stats_and_mutant_out.txt`.
1. **SHA-256 & git chronology**: All 3 frozen file hashes in `<repo>/article3/PREREG_AB.sha256` match; commit `04db93e` (`19:58:26 +0100`) strictly precedes `e54c178` (`20:07:09 +0100`) by `523s` with an empty diff on the frozen files.
2. **Frozen definitions & criteria**: 80-digit `mpmath` and exact rational `fractions.Fraction` binomial tails confirm every `T2`, phase, `rho`, Rouché constant (`1 - exp(-0.2*pi) = 0.466512`, printed `0.467`), 3-decimal offset, `x`, binomial tail `P`, per-crystal verdict, and Prediction A (`inconclusive`) on the reported zeros. The closest offset to $\pm 0.1$ is `perov_A` `#5` (`94.5412421830i`), whose 45-digit Arb height gives $+0.1009143 > 0.1$. Criteria were applied strictly as frozen.
3. **Truncation adequacy of `zeroscan` at $\sigma = 1.55$**:
   - `zns` ($N=100\text{k}$): $\max |Z - Z_N| = 8.03\times 10^{-6}$, $\max |Z - Z_{4N}| = 4.61\times 10^{-6}$ (heuristic $|s|N^{-1.05} = 2.02\times 10^{-3}$).
   - `cscl` ($N=100\text{k}$): $\max |Z - Z_N| = 2.17\times 10^{-4}$, $\max |Z - Z_{4N}| = 4.36\times 10^{-6}$ (heuristic $2.81\times 10^{-3}$).
   - `cuprite_O` ($N=100\text{k}$): $\max |Z - Z_N| = 3.38\times 10^{-5}$, $\max |Z - Z_{4N}| = 5.33\times 10^{-7}$ (heuristic $1.69\times 10^{-3}$).
   - `perov_A` ($N=100\text{k}$): $\max |Z - Z_N| = 7.93\times 10^{-5}$, $\max |Z - Z_{4N}| = 2.91\times 10^{-6}$ (heuristic $1.69\times 10^{-3}$).
   - `perov_B` ($N=100\text{k}$): $\max |Z - Z_N| = 1.29\times 10^{-4}$, $\max |Z - Z_{4N}| = 3.07\times 10^{-6}$ (heuristic $1.69\times 10^{-3}$).
   - `perov_O` ($N=100\text{k}$, vs Arb): $\max |Z - Z_N| = 1.09\times 10^{-4}$, $\max |Z - Z_{4N}| = 1.96\times 10^{-6}$ (heuristic $1.69\times 10^{-3}$).
   - `wurtzite` ($N=450\text{k}$): $\max |Z - Z_N| = 2.50\times 10^{-6}$, $\max |Z - Z_{4N}| = 2.57\times 10^{-7}$ (heuristic $3.48\times 10^{-4}$).
   Sharp truncation at $N$ and $4N$ is adequate across all 7 cases (`13x–250x` smaller than the heuristic and `>200x` below the `1e-3` `4N` filter; root shifts $\le 3.1 \times 10^{-5}$).
4. **Line-by-line comparison of `<repo>/article3/RESULT_AB.md` with `<repo>/article3/ab_output.txt`**:
   - **Lines 25–26 (factual ordering error / overclaim)**: *"On the three cases that count, the in-band fraction decreases as rho increases (1.00, 0.81, 0.44 for rho = 0.08, 0.31, 1.24), and the two in-sample crystals fit the same order (zinc blende 0.70: 1.00; CsCl 4.00: 0.67)."* When sorted together by $\rho = (0.080, 0.306, 0.700, 1.239, 4.000)$, the fractions are $(1.000, 0.813, \mathbf{1.000}, 0.444, \mathbf{0.667})$, exhibiting **two inversions** (`perov_A -> zns` and `cuprite_O -> cscl`). The two controls decrease only relative to each other, not in the combined 5-crystal ordering.
   - **Lines 14 & 29 (affected by missed `wurtzite` zero)**: `ideal wurtzite` has `n = 12, x = 12, P = 4.1e-9` in `[1.55, 2.15] x [10, 300]`, so wurtzite (`12 of 12`) and zinc blende (`11 of 11`) do not both give `11 of 11`.
   - **Line 22 (wording imprecision)**: *"Cuprite is the only case with equal signs ...: it is the one that fails."* Holds only among the 3 decisive *new* cases (`n >= 8`); `perov_B` and `perov_O` are `inconclusive`, and in `<repo>/article3/ab_output.txt` opposite-sign control `cscl` also receives `H refuted`.
   - **Line 9 & `<repo>/article3/ab_analyse.py` line 55**: The golden-ratio negative control omits `- ph` (`0.5` for `cuprite_O`); subtracting `0.5` on `cuprite_O` gives `5 of 9` ($P = 0.0196 > 0.01$, still passing the preregistered $P > 0.01$ check, though below the stated `0.40` lower bound).
   - **Lines 17–18**: `RESULT_AB.md` substitutes `—` for $P$ on the two `n < 8` inconclusive rows where `ab_output.txt` prints `4.00e-02` and `8.00e-03`.

---

## 4. Task 5 — Crystal Mutant Sensitivity Tests

Executed in `<repo>/article3/verify_agy_AB/recompute_stats_and_mutant.py`:
- **Mutant A (flipped Cu charge `-1 -> +1` in `cuprite_O`)**: Changes first 3 shells from `[(3,-4),(11,-12),(12,16)]` to `[(3,4),(11,12),(12,16)]` and raises $|Z(1.697420+172.244034i)|$ ($N=25{,}000$) from $1.05 \times 10^{-4}$ to $0.796$.
- **Mutant B (charge-neutral cation swap `A:+2 <-> B:+4` in `perov_A`)**: Changes first 3 shells from `[(2,-24),(3,32),(4,12)]` to `[(2,-24),(3,16),(4,24)]` and raises $|Z(1.984104+294.801195i)|$ ($N=40{,}000$) from $7.74 \times 10^{-7}$ to $2.651$.

---

## 5. What Was NOT Checked

1. Rigorous Arb ball-arithmetic contour integration along the *full* macro-window perimeters (macro-window completeness was verified via the continuous Argument Principle in `f64` using smooth `erfc`-tapered Dirichlet sums at $N_{\text{taper}} = 480\text{k}\text{--}2.2\text{M}$, while rigorous Arb contour winding was run on small squares around 16 priority/missed roots and Arb point evaluation was run on all 42 roots).
2. External derivations in the other repository of the certified zero-free right-hand abscissas F46–F48 (`2.10, 2.25, 1.97, 1.96, 2.15`) and the historical F45 baseline runs.
3. Behavior of $Z(s)$ outside the preregistered windows ($t < 10$, $t > 300$, or $\sigma < 1.535$).

---

## 6. AI Declaration

This independent verification, its scripts (`<repo>/article3/verify_agy_AB/completeness_ap/src/main.rs`, `<repo>/article3/verify_agy_AB/recompute_stats_and_mutant.py`, `<repo>/article3/verify_agy_AB/ewald_arb_verify.py`), raw outputs (`<repo>/article3/verify_agy_AB/completeness_ap_out.txt`, `<repo>/article3/verify_agy_AB/completeness_ap_wurtzite_out.txt`, `<repo>/article3/verify_agy_AB/recompute_stats_and_mutant_out.txt`, `<repo>/article3/verify_agy_AB/ewald_arb_verify_out.txt`), and `<repo>/article3/verify_agy_AB/REPORT.md` were produced by **Google Gemini** (Gemini Carbon, High reasoning configuration, running in Antigravity CLI), an AI model family independent from the producer (Anthropic Claude Code). No files outside `<repo>/article3/verify_agy_AB/` were created or modified, no git commits/pushes/PRs/comments or network requests were made, and no tier is set or proposed.
