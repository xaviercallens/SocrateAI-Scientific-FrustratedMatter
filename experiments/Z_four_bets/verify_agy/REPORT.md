# Independent Cross-Family Verification Report — Eight Preregistered Bets (Track Z & Track L2)

- **Verifier**: Antigravity (`agy`, Google Gemini model family — independent of the Claude Code producer)
- **Date**: 2026-12-27
- **Checkouts Audited (Read-Only)**:
  - **Part A (`fm`)**: `$FM` at commit `b841af6` (`git status --short` empty before and after)
  - **Part B (`fo`)**: `$FO` at commit `e781d6f` (`git status --short` empty before and after)
- **Execution Discipline**: Strictly sequential (one compute job at a time), pinned with `taskset -c 3 nice -n 19`, zero network access, zero git mutations/commits/branches/comments, and all verifier code and raw outputs written exclusively inside `$OUT`.

---

## Summary Table of Verdicts

| Bet | Checkout / Track | Producer Verdict | Independent Verifier Verdict | Current Best Tier (Producer -> Verifier) |
|---|---|---|---|---|
| **B1** | `fm` / Track Z | **held** | **ACCEPT WITH CORRECTIONS** (minor prose caveat in `RESULT.md` summary) | `[X]` grid -> `[B]` at 219 pts on `[0, 60]` |
| **B6** | `fm` / Track Z | Part 1 **held**, Part 2 **failed** | **ACCEPT** (both Part 1 success and Part 2 failure confirmed down to $x = 0$) | `[X]` grid -> `[B]` at 219 pts incl. $M_{\mathrm{CuAu}}$ |
| **B2** | `fm` / Track Z | **held** | **ACCEPT WITH CORRECTIONS** (1-ULP $R=120$ truncation at $p=4$ in `z_output.txt`) | `[X]` grid -> `[B]` at 219 pts + exact $p=4,6,9,12$ |
| **B5** | `fm` / Track Z | **held** | **ACCEPT WITH CORRECTIONS** ($p=1$ "closest" claim needs $p \ge 1$ domain qualifier; 87.8% of $D_{1.05}$ came from uncertified quadratic head, though exact theta-Mellin confirms all 41 values) | `[X]` grid -> `[X]`/`[B]` pointwise |
| **B3** | `fo` / Track L2 | **tenue** | **ACCEPT** (all 12 targets hit to $\le 6.37 \times 10^{-10}$, purely 9-dec JSON rounding; `[8, 12]` connectedness upgraded to Tier `[B]` via 32 Rouché parameter tubes) | `[X]` float -> `[B]` on $h \in [8, 12]$ |
| **B4** | `fo` / Track L2 | **tenue** (argument à relire) | **ACCEPT WITH CORRECTIONS** (deductive proof via Bohr 1913 is mathematically sound; `b4.py` script missing from repo; scope is `twoShell_zeros_on_beat_lattice` on first 6 shells) | `[C]` hand proof + `[B]` exact $\sigma_0$ |
| **B7** | `fo` / Track L2 | **tenue** | **ACCEPT WITH CORRECTIONS** (exact counts confirmed up to $10^6$ and missing $10^5$ PREREG snapshot recovered; Landau's theorem proves $h=9$ **must** eventually have infinitely many sign changes!) | `[B]` exact integer up to $10^6$ |
| **B8** | `fo` / Track L2 | **tenue** | **ACCEPT WITH CORRECTIONS** (Spearman $-0.9670$ and 4 recertified zeros confirmed; minor bugs found in `n3_arb.py` `seg_arg` branch cut & `main.rs` `sigma_dom` rounding comment, neither changing any result) | `[X]` completeness + `[B]` root enclosures |

---

## Inventory of Verifier Scripts and Raw Outputs in `$OUT`

| File | Purpose |
|---|---|
| `verify_part_a.py` & `verify_part_a_output.txt` | Part A (`A1`, `A2`, `A4`): crystallographic cell/symmetry audit, 1D Jacobi-theta Poisson-split + 180-bit Arb 3D Ewald + 3D explicit enumeration, Madelung constants (including $M_{\mathrm{CuAu}}$), `[0, 0.2)` & `[0, 60]` scans, theta-Mellin inverse powers ($p \in [0.1, 24]$), and Piece-3 crossover thresholds (`EXIT=0`) |
| `z_rerun_output.txt` | Deterministic reproduction of producer's `z_bets.py` (`diff -u` vs `z_output.txt` empty) |
| `verify_b3.py` & `verify_b3_output.txt` | Bet `B3`: independent Euler-pentagonal $\tau(n)$ + 160-bit FLINT `acb` continuation from $h = 8 \to 46$ ($\Delta h = 0.025$ on $[8,12]$, $0.1$ on $[12,46]$) and backward continuation $h = 8 \to 2$ |
| `verify_b3_rouche.py` & `verify_b3_rouche_output.txt` | Bet `B3` Tier-`[B]` upgrade: 32 overlapping Arb Rouché parameter-interval tubes certifying a unique, smooth ($G'(s(h)) \neq 0$) zero branch across every real $h \in [8.0, 12.0]$ (`EXIT=0`) |
| `verify_b4_b7.py` & `verify_b4_b7_output.txt` | Bets `B4` & `B7`: exact rational/Arb verification of all 15 charged rock-salt balance heights and 315-pair L1 audit; independent exact-integer sign-change counter for $M_L(x)$ up to $10^6$ ($h = 8, 9, 10$) with $10^5$ snapshot; Arb IVT computation of $\sigma_{\mathrm{real}}(h)$ for Landau's theorem (`EXIT=0`) |
| `verify_b8.py` & `verify_b8_output.txt` | Bet `B8` (Parts 1 & 2): exact rational Spearman recomputation, `RESULT.md` audit, F21 control check, and independent 160-bit recertification of 4 zeros ($h = 2, 4, 5, 46$) via both Pure-Arb winding (`acb.arg()`) and Complex Krawczyk contraction (`K_rad < 1e-8`) |
| `verify_b8_part3.py` & `verify_b8_part3_output.txt` | Bet `B8` (Part 3a–b): exact Arb dominance check exposing `main.rs` nearest-vs-ceiling rounding of $\sigma_{\mathrm{dom}}$, plus continuation of $h = 5$'s winner ($t \approx 1267.66$) down to $h = 4$ |
| `verify_b8_subwindow_numpy.py` & `verify_b8_subwindow_numpy_output.txt` | Bet `B8` (Part 3c): independent $4\times$-finer (`step = 0.0025`, $16\times$ cell density) vectorized NumPy zero search for $h = 4$ and $h = 5$ on height-100 sub-window $t \in [1220, 1320]$ (`EXIT=0`) |

---

# PART A — Checkout `fm` (Commit `b841af6`, Track Z)

## Cross-Cutting Part A Tasks (`A2`, `A1` Method & Madelung Constants, `A3`, `A4`)

### Commands Run (Part A)

```bash
# Integrity & preregistration check
git -C $FM rev-parse --short HEAD
sha256sum $FM/prereg/Z_four_bets.md

# Verifier's independent Part A suite (Jacobi-theta/Mellin + 180-bit Arb Ewald + 3D crystallographic audit)
taskset -c 3 nice -n 19 $VENV_ARB/bin/python3 -I -u \
  $OUT/verify_part_a.py \
  > $OUT/verify_part_a_output.txt 2>&1

# Deterministic reproduction check of producer's z_bets.py
taskset -c 3 nice -n 19 $VENV_NUMPY/bin/python3 -I \
  $FM/experiments/Z_four_bets/z_bets.py \
  > $OUT/z_rerun_output.txt
diff -u $FM/experiments/Z_four_bets/z_output.txt \
        $OUT/z_rerun_output.txt
```

### A2. Audit of Coded Crystal Geometries (Site Sets, Charges, Symmetry, Contact & Equal-Density Factors)

In `verify_part_a.py`, we generated all four crystals independently from their standard crystallographic unit cells and basis vectors and compared them site-by-site on $[-6\sqrt{c_2}, 6\sqrt{c_2}]^3$ against `z_bets.py`, while also verifying **cation-anion environment equivalence** (shifting the origin from a $+1$ cation to a $-1$ anion and flipping charges, so $e_X(x) = \frac{1}{2}\sum_{\mathbf{r}\neq\mathbf{0}} q_0 q(\mathbf{r}) \frac{e^{-xr}}{r}$ around a single origin site is genuinely the energy per ion):

1. **NaCl (B1, $Fm\bar{3}m$, `c2 = 1`)**:
   - **Coded site set**: $\mathbb{Z}^3$ with $q_0 q(x,y,z) = (-1)^{x+y+z}$, $r = \sqrt{x^2+y^2+z^2}$. Matches conventional FCC cell of edge $a = 2$ with $+1$ at $(0,0,0)$ and $-1$ at $(1,0,0)$ (`0` mismatches on 925 sites).
   - **Contact & density**: Nearest opposite-charge distance $d = 1$ (6 opposite at $r=1$, 12 like at $\sqrt{2}$, 8 opposite at $\sqrt{3}$). Number density $\rho_{\mathrm{NaCl}}(d=1) = 1$ ion per unit volume.
2. **CsCl (B2, $Pm\bar{3}m$, `c2 = 3`)**:
   - **Coded site set**: $(2i, 2j, 2k)$ ($+1$) and $(2i+1, 2j+1, 2k+1)$ ($-1$), $r = \sqrt{(x^2+y^2+z^2)/3}$. Note Python/NumPy `% 2` returns `+1` for negative odd integers, so `(-1) % 2 == 1` works properly across all octants. Matches simple-cubic cell of edge $a = 2/\sqrt{3}$ with basis $(0,0,0)$ ($+1$) and $(a/2,a/2,a/2)$ ($-1$) (`0` mismatches on 4,729 sites).
   - **Contact & equal-density scale**: $d = 1$ (8 opposite at $1$, 6 like at $2/\sqrt{3} \approx 1.154701$, 12 like at $\sqrt{8/3} \approx 1.632993$). Cell volume $a^3 = 8/(3\sqrt{3})$ holds 2 ions $\implies \rho_{\mathrm{CsCl}}(d=1) = \frac{3\sqrt{3}}{4}$, so matching $\rho = 1$ requires scaling lengths by $d_{\mathrm{CsCl}} = \left(\frac{3\sqrt{3}}{4}\right)^{1/3} = \frac{\sqrt{3}}{2} 2^{1/3} \approx 1.09112363597$, exactly `dC` in `z_bets.py`.
3. **Zinc blende / sphalerite ZnS (B3, $F\bar{4}3m$, `c2 = 3`)**:
   - **Coded site set**: `ev` requires $x, y, z$ all even and $(x+y+z) \bmod 4 = 0$; writing $(x,y,z) = (2i,2j,2k)$, $2(i+j+k) \equiv 0 \pmod 4 \iff i+j+k$ even, which is an FCC sublattice of conventional cubic side $4$ (physical side $a = 4/\sqrt{3}$). `od` requires $x, y, z$ all odd and $(x+y+z) \bmod 4 = 3$; writing $(x,y,z) = (2i+1,2j+1,2k+1) = (2i,2j,2k) + (1,1,1)$, $2(i+j+k)+3 \equiv 3 \pmod 4 \iff i+j+k$ even, which is **precisely** the shifted FCC sublattice $L_{\mathrm{FCC}} + (\frac{a}{4}, \frac{a}{4}, \frac{a}{4})$ (`0` mismatches on 4,729 sites).
   - **Cation-anion equivalence without site inversion**: Although sphalerite lacks inversion symmetry about an atomic site (translating `od` by $(1,1,1)$ gives $(2,2,2) \notin L_{\mathrm{FCC}}$), Euclidean inversion $\mathbf{r} \mapsto (1,1,1) - \mathbf{r}$ swaps `ev` and `od` isometrically while flipping charges. Verified explicitly across all 15 shells up to $r = 4.5$: first 5 shells `(r, like, opp, net)` are `(1.0, 0, 4, -4)`, `(1.632993, 12, 0, +12)`, `(1.914854, 0, 12, -12)`, `(2.309401, 6, 0, +6)`, `(2.516611, 0, 12, -12)`.
   - **Exact sublattice-superposition identity**: Because negation $\mathbf{v} \mapsto -\mathbf{v}$ bijects $\{x+y+z \equiv 3 \pmod 4\}$ onto $\{x+y+z \equiv 1 \pmod 4\}$ on every odd integer sphere $x^2+y^2+z^2 = n$, ZnS's signed Gaussian theta series satisfies $1 + \Theta_{\mathrm{ZnS}}(u) = \frac{1}{2}[\vartheta_3(4u/3)^3 + \vartheta_4(4u/3)^3 - \vartheta_2(4u/3)^3]$, yielding the exact identity for all $x \ge 0$:
     $$e_{\mathrm{ZnS}}(x) = \frac{1}{2} e_{\mathrm{CsCl}}(x) + \frac{\sqrt{3}}{4} e_{\mathrm{NaCl}}\!\left(\frac{2}{\sqrt{3}} x\right)$$
     (verified to `< 1.4e-51` in `verify_part_a.py`).
   - **Equal-density scale**: 8 ions in conventional cube $(4/\sqrt{3})^3 = 64/(3\sqrt{3}) \implies \rho_{\mathrm{ZnS}}(d=1) = \frac{3\sqrt{3}}{8}$, so $d_{\mathrm{ZnS}} = \left(\frac{3\sqrt{3}}{8}\right)^{1/3} = \frac{\sqrt{3}}{2} \approx 0.86602540378$, exactly `dZ` in `z_bets.py`.
4. **CuAu ($L1_0$, $P4/mmm$, `c2 = 2`)**:
   - **Coded site set**: FCC lattice $(x+y+z) \bmod 2 = 0$ with alternating `(001)` charge planes $q = (-1)^z$ and $r = \sqrt{(x^2+y^2+z^2)/2}$ (`0` mismatches on 2,553 sites). Translation by the FCC vector $(1, 0, 1)$ shifts $z \mapsto z + 1$, swapping cation and anion planes isometrically (`cation == anion` across all 19 shells up to $r = 4.5$).
   - **Crystallographic $c/a$ convention note**: `c/a = 1` in `prereg/Z_four_bets.md` and `RESULT.md` refers to the **4-ion face-centered tetragonal (FCT) cell** ($a_{\mathrm{FCT}} = c_{\mathrm{FCT}} = \sqrt{2}$), which is the standard convention in the cited colloid literature (Hynninen *et al.*, *PRL* 96, 018303, 2006) where undistorted FCC layering has both **8 opposite-charge neighbours** ($(\pm 1, 0, \pm 1), (0, \pm 1, \pm 1)$) and **4 in-plane like-charge neighbours** ($(\pm 1, \pm 1, 0)$) at the **exact same contact distance $r = 1$** (net first-shell weight $+4 - 8 = -4$; second shell: 6 like at $\sqrt{2}$; third shell: 8 like and 16 opposite, net $-8$, at $\sqrt{3}$). In the 2-ion primitive $P4/mmm$ BCT cell ($a_{\mathrm{prim}} = 1, c_{\mathrm{prim}} = \sqrt{2}$), this structure has $c_{\mathrm{prim}}/a_{\mathrm{prim}} = \sqrt{2}$ (whereas $c_{\mathrm{prim}}/a_{\mathrm{prim}} = 1$ is CsCl). Because `z_bets.py` bins shells by squared distance `n`, cancelling opposite and like pairs at the same `r` (`acc[2] = +4 - 8 = -4`), its energies are exact for any radial pair potential.

### Independent Method (1D Jacobi-Theta / Mellin + 180-bit Arb 3D Ewald) & Madelung Constants ($x = 0$)

We derived closed-form 1D Jacobi theta factorizations $1 + \Theta_X(u) = 1 + \sum_{\mathbf{r} \neq \mathbf{0}} q_0 q(\mathbf{r}) e^{-u |\mathbf{r}|^2}$ and their Poisson duals for all four structures, including **CuAu ($L1_0$, $c_{\mathrm{FCT}}/a_{\mathrm{FCT}} = 1$)**:
- **NaCl**: $1 + \Theta_{\mathrm{NaCl}}(u) = \vartheta_4(u)^3 = (\pi/u)^{3/2} \vartheta_2(\pi^2/u)^3$
- **CsCl**: $1 + \Theta_{\mathrm{CsCl}}(u) = \vartheta_3(4u/3)^3 - \vartheta_2(4u/3)^3 = (\frac{3\pi}{4u})^{3/2}[\vartheta_3(\frac{3\pi^2}{4u})^3 - \vartheta_4(\frac{3\pi^2}{4u})^3]$
- **ZnS**: $1 + \Theta_{\mathrm{ZnS}}(u) = \frac{1}{2}[\vartheta_3(4u/3)^3 + \vartheta_4(4u/3)^3 - \vartheta_2(4u/3)^3]$
- **CuAu ($L1_0$)**: $1 + \Theta_{\mathrm{CuAu}}(u) = \vartheta_4(u)^2 \vartheta_3(2u) = \frac{1}{\sqrt{2}}(\frac{\pi}{u})^{3/2} \vartheta_2(\frac{\pi^2}{u})^2 \vartheta_3(\frac{\pi^2}{2u})$

Cross-checked at $x = 0, 0.05, 3.0, 6.5$ against 180-bit `python-flint` Arb 3D Ewald sums (with rigorous real and reciprocal spherical lattice tails) and 3D explicit enumeration: all methods agree to $< 3 \times 10^{-51}$ (theta vs Arb) and $< 2 \times 10^{-15}$ (vs float64 3D enumeration at $x = 3.0$).

**Certified Madelung constants $M_X = -2 e_X(0)$ at nearest-neighbour contact distance $d = 1$ (Arb ball radius $< 10^{-52}$)**:

| Crystal ($d = 1$) | $e_X(0)$ (energy per ion at $x = 0$) | Certified Madelung Constant $M_X = -2 e_X(0)$ (35 sig. digits) | Literature Value in `PREREG` |
|---|---:|---:|---:|
| **CsCl** ($B2$) | `-0.8813373865354941989678367` | `1.7626747730709883979356733206386443` | `1.762675` |
| **NaCl** ($B1$) | `-0.8737822973165910953181060` | `1.7475645946331821906362120355443974` | `1.747565` |
| **ZnS** ($B3$) | `-0.8190275266943947118750174` | `1.6380550533887894237500347763586195` | `1.638055` |
| **CuAu** ($L1_0, c_{\mathrm{FCT}}/a_{\mathrm{FCT}}=1$) | `-0.7971836814210154081640556` | **`1.5943673628420308163281111653529611`** | *(not computed by producer)* |

**Certified behavior across the unexamined small-screening region $x \in [0, 0.2]$**:

| $x$ | B1: $e_{\mathrm{ZnS}} - e_{\mathrm{NaCl}}$ | B6a: $e_{\mathrm{CuAu}} - e_{\mathrm{CsCl}}$ | B6b: $e_{\mathrm{CuAu}} - e_{\mathrm{NaCl}}$ | $e_{\mathrm{CuAu}} - e_{\mathrm{ZnS}}$ | B2a: $E_{\mathrm{NaCl}} - E_{\mathrm{ZnS}}$ (eq. dens.) | B2b: $E_{\mathrm{CsCl}} - E_{\mathrm{NaCl}}$ (eq. dens.) |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `+0.054754771` | `+0.084153705` | `+0.076598616` | `+0.02184385` | `+0.071949229` | `+0.066048547` |
| `0.001` | `+0.054754764` | `+0.084153694` | `+0.076598605` | `+0.02184384` | `+0.071949222` | `+0.066048539` |
| `0.01` | `+0.054754064` | `+0.084152544` | `+0.076597521` | `+0.02184346` | `+0.071948560` | `+0.066047748` |
| `0.05` | `+0.054737111` | `+0.084124686` | `+0.076571246` | `+0.02183413` | `+0.071932507` | `+0.066028571` |
| `0.10` | `+0.054684175` | `+0.084037704` | `+0.076489208` | `+0.02180503` | `+0.071882369` | `+0.065968686` |
| `0.15` | `+0.054596085` | `+0.083892980` | `+0.076352716` | `+0.02175663` | `+0.071798900` | `+0.065869025` |
| `0.20` | `+0.054473048` | `+0.083690882` | `+0.076162124` | `+0.02168908` | `+0.071682244` | `+0.065729806` |

**Zero wrong signs occur anywhere** across all 219 Arb-certified points on $[0, 60]$ (including 41 points in $[0, 0.2]$ and shifted off-grid points across $(0.2, 60]$). In fact, at equal contact even $e_{\mathrm{ZnS}}(x) < e_{\mathrm{CuAu}}(x)$ holds at small $x$ ($+0.02184$ at $x=0$) and large $x$ (CuAu has $+6$ like neighbours at $\sqrt{2} < \sqrt{8/3}$).

---

## Bet-by-Bet Audit (Part A)

### Bet B1 — Equal contact: NaCl below zinc blende at every screening
- **Commands & Verifier Numbers**: `verify_part_a.py` (`e_arb_certified("ZnS", x) - e_arb_certified("NaCl", x)`). At $x = 0$: $+0.0547547706$; at $x = 0.2$: $+0.0544730481$ ($e^{0.2}\Delta = 0.0665335311$, matching `z_output.txt` `0.054473` and `0.06653`); at $x = 60$: $e^{60}\Delta = 0.99999999993$ (matching `1.00000`); `0` wrong signs on 219 Arb points on $[0, 60]$.
- **Findings**:
  - `[CONFIRMED | Severity: Info]` All B1 numbers in `z_output.txt` and `RESULT.md` match infinite-lattice certified Arb values to every printed digit, and the inequality extends smoothly down to $x = 0$ with a $7.2\times$ larger margin than CsCl vs NaCl.
  - `[CONFIRMED | Severity: Info]` Mutant control (`z_bets.py mutant`, flipping ZnS's second shell $+12 \to -12$ at $r = \sqrt{8/3}$) properly fails the shell-count control and flips B1 negative on $x \in [0.2, 4.1]$ (`z_mutant_output.txt`).
  - `[REFUTED (minor summary wording) | Severity: Minor]` In `RESULT.md` table row B1 (`exp(x) times the difference goes from 0.0665 (x = 0.2) to 1.00000`), $e^x(e_{\mathrm{ZnS}}(x) - e_{\mathrm{NaCl}}(x))$ is not globally monotone on $[0, 60]$ (`monotone_exp['B1'] = False`), though its minimum on $[0.2, 60]$ is indeed $0.06653$ at $x = 0.2$ (and $0.05475$ at $x = 0$) and its limit is $1$.
- **Verdict for B1**: **ACCEPT WITH CORRECTIONS**

### Bet B6 — Equal contact: CsCl below CuAu ($L1_0, c/a = 1$); NaCl against CuAu
- **Commands & Verifier Numbers**: `verify_part_a.py` (`CuAu` via 1D theta $\vartheta_4(u)^2\vartheta_3(2u)$ and 3D Arb Ewald).
  - Madelung constant of CuAu ($L1_0, c_{\mathrm{FCT}}/a_{\mathrm{FCT}} = 1$): $M_{\mathrm{CuAu}} = 1.5943673628420308163281111653529611 \pm 8.2 \times 10^{-53}$ ($e_{\mathrm{CuAu}}(0) = -0.797183681421...$).
  - Part 1 ($e_{\mathrm{CuAu}} - e_{\mathrm{CsCl}}$): $+0.084153705$ at $x = 0$; $+0.083690882$ at $x = 0.2$ ($e^{0.2}\Delta = 0.102220$, matching `0.083691` and `0.10222`); $e^{60}\Delta = 1.99975817$ at $x = 60$ (matching `1.99976`; deviation from $2$ is due to CsCl's second shell $+6$ at $r = 2/\sqrt{3} \approx 1.1547$, giving $-\frac{3\sqrt{3}}{2} e^{-60(2/\sqrt{3}-1)} = -0.0002418$). `0` wrong signs on $[0, 60]$.
  - Part 2 ($e_{\mathrm{CuAu}} - e_{\mathrm{NaCl}}$): $+0.076598616$ at $x = 0$; $+0.076162124$ at $x = 0.2$ ($e^{0.2}\Delta = 0.093025$, matching `0.076162` and `0.09302`); $e^{60}\Delta = 1.00000$ at $x = 60$. Strictly positive across $[0, 60]$ including $[0, 0.2)$ — **no crossing exists anywhere**, even down to the unscreened Coulomb limit $x = 0$.
- **Findings**:
  - `[CONFIRMED | Severity: Info]` Part 1 holds across all $[0, 60]$, and Part 2 genuinely fails (NaCl is strictly below ideal $c_{\mathrm{FCT}}/a_{\mathrm{FCT}} = 1$ CuAu at all $x \in [0, 60]$, including $x \in [0, 0.2)$). The producer honestly reported Part 2 as `FAILED`.
  - `[CONFIRMED (clarification recommended) | Severity: Info]` Specify in prose that `c/a = 1` is the 4-ion FCT cell ratio ($c_{\mathrm{FCT}}/a_{\mathrm{FCT}} = 1$, i.e. $c_{\mathrm{prim}}/a_{\mathrm{prim}} = \sqrt{2}$ in the 2-ion $P4/mmm$ primitive cell).
- **Verdict for B6**: **ACCEPT**

### Bet B2 — Equal density: ZnS < NaCl < CsCl for Yukawa and inverse powers $p = 4, 6, 9, 12$
- **Commands & Verifier Numbers**: `verify_part_a.py` (`dC = sqrt(3)/2 * 2^(1/3)`, `dZ = sqrt(3)/2`).
  - Yukawa on $[0, 60]$ (219 Arb points): $E_{\mathrm{NaCl}}(x) - E_{\mathrm{ZnS}}(x) > 0$ (`+0.0719492` at $x=0$, `+0.0716822` at $x=0.2$, $e^{60}\Delta = 7151.26520$ at $x=60$) and $E_{\mathrm{CsCl}}(x) - E_{\mathrm{NaCl}}(x) > 0$ (`+0.0660485` at $x=0$, `+0.0657298` at $x=0.2$, $e^{60}\Delta = 2.98452$ at $x=60$), `0` wrong signs anywhere.
  - Infinite-lattice inverse powers via Jacobi-theta Mellin transform vs producer's $R = 120$ direct sum (`z_output.txt`):
    - $p = 4$: ZnS `-2.76128703583` (prod `-2.761287`, err `-3.6e-8`), NaCl **`-1.93158190360`** (prod **`-1.931581`**, err **`-9.04e-7`**), CsCl `-1.42508618629` (prod `-1.425086`, err `-1.9e-7`).
    - $p = 6$: ZnS `-4.25758175131` (prod `-4.257582`), NaCl `-2.39422185695` (prod `-2.394222`), CsCl `-1.53023541142` (prod `-1.530235`).
    - $p = 9$: ZnS `-7.09412436196` (prod `-7.094124`), NaCl `-2.76233181898` (prod `-2.762332`), CsCl `-1.42823961312` (prod `-1.428240`).
    - $p = 12$: ZnS `-11.1570468506` (prod `-11.157047`), NaCl `-2.91151389445` (prod `-2.911514`), CsCl `-1.21266123793` (prod `-1.212661`).
- **Findings**:
  - `[CONFIRMED | Severity: Info]` Strict ordering $E_{\mathrm{ZnS}} < E_{\mathrm{NaCl}} < E_{\mathrm{CsCl}}$ at equal number density holds across $[0, 60]$ (including $[0, 0.2)$ and $x = 0$, where $-M_X/(2 d_X)$ equals $-0.945732 < -0.873782 < -0.807734$) and at all four exponents $p = 4, 6, 9, 12$.
  - `[REFUTED (1-ULP truncation error in z_output.txt) | Severity: Minor]` At $p = 4$, spherical truncation at $R = 120$ leaves a $-9.04 \times 10^{-7}$ tail on $E_{\mathrm{NaCl}}(4)$, causing `z_output.txt` line 20 to print `-1.931581` instead of the true 6-decimal value `-1.931582` (at 4 decimal places in `RESULT.md` line 22, `-1.9316` is unaffected). Also note mathematically that once equal-density Yukawa ordering holds for all $x > 0$, ordering for all $p > 3$ is an automatic linear corollary of $r^{-p} = \int_0^\infty \frac{e^{-xr}}{r} \frac{x^{p-2}}{\Gamma(p-1)} dx$.
- **Verdict for B2**: **ACCEPT WITH CORRECTIONS**

### Bet B5 — $D_p = E_{\mathrm{NaCl}}(p) - E_{\mathrm{CsCl}}(p)$ increasing in $p$ from $1.05$ to $24$
- **Commands & Verifier Numbers**: `verify_part_a.py` (`e_power_mp("NaCl", p) - e_power_mp("CsCl", p)` via direct analytic-continuation theta-Mellin integral, requiring **zero** Yukawa $k$-quadrature and **zero** quadratic model on $[0, 0.2]$).
  - Exact agreement (`0.00e+00` max 5-decimal difference!) across **all 41 values** of $p \in [1.05, 24]$ printed in `z_output.txt`, with `0` decreases (`D_1.0 = 0.0075550892`, `D_1.01 = 0.0076726623`, `D_1.02 = 0.0077911524`, `D_1.05 = 0.0081521456`, `D_2 = 0.0241332335`, `D_3 = 0.0510969638`, `D_3.5 = 0.0684934274`, `D_4 = 0.0883511909`, `D_24 = 0.9063837844`).
  - Sub-Coulomb analytic continuation ($0 < p < 1$): `D_0.75 = 0.0049072693` (rel. gap `0.627%`), `D_0.5 = 0.0027943393` (`0.408%`), `D_0.25 = 0.0011742933` (`0.199%`), `D_0.1 = 0.0004194380` (`0.078%`), approaching $0$ as $p \to 0^+$ (where both $E_{\mathrm{NaCl}}(p)$ and $E_{\mathrm{CsCl}}(p)$ approach $-1/2$).
- **Findings**:
  - `[CONFIRMED | Severity: Info]` Strict increase across all 41 preregistered points $p \in [1.05, 24]$ is confirmed to 40-digit precision by an independent analytic-continuation method. Even though **87.8% of $D_{1.05}$** (`0.007160` out of `0.008152`) and **77.1% of $D_{1.1}$** in `z_bets.py` came from the producer's unverified quadratic interpolation $D(k) \approx D_0 - c_q k^2$ on $[0, 0.2]$ rather than computed Yukawa sums, because $D(k)$ is an even analytic function $D(0) - c_2 k^2 + O(k^4)$ near $k = 0$ (the $+\frac{k}{2}$ self-energy terms cancel identically), that quadratic model happened to be accurate to $< 10^{-7}$.
  - `[REFUTED (unqualified prose claim in RESULT.md) | Severity: Minor-Medium]` `RESULT.md` line 20 writes: *"the Coulomb case p = 1 is the one where the two are closest (0.0076 against 1 at large p)."* Without restricting the domain to **$p \ge 1$** (potentials with $r\phi(r)$ completely monotone / super-Coulomb decay), this is false: for $0 < p < 1$ (e.g. $p = 0.5$, $D_{0.5} = 0.002794 < D_1 = 0.007555$), $D_p$ continues decreasing monotonically to $0$ as $p \to 0^+$ (both in absolute gap and relative gap $D_p / |E_{\mathrm{CsCl}}(p)|$). Within $p \ge 1$, $p = 1$ is indeed the minimum.
- **Verdict for B5**: **ACCEPT WITH CORRECTIONS**

---

## A3 & A4 Specific Assessments

### A3. Sentence-by-Sentence Audit of `experiments/Z_four_bets/RESULT.md` & Overstatement Judgment
Every number in `RESULT.md` (table of 5 rows, 12 equal-density inverse-power values, controls `D_3.5 = 0.0684934275` and `D_4 = 0.0883511909` within `1e-9` of Track Y's ball-arithmetic values, and mutant failure on 79 grid points `[0.2, 4.1]`) matches `z_output.txt` and `z_mutant_output.txt`.

**Is *"What the bets add up to, if they survive review"* overstated?**
Overall it is **fairly restrained** (hedged by *"if they survive review"*, *"the grid gives ... at every screening tested"*, explicit reporting of B6 Part 2's failure, and a candid `Limits` section), **but contains three mild overstatements / imprecise transitions that should be tightened before entering any paper**:
1. **Premature juxtaposition with Track Y's family extension + dropped `"absolutely"`**: Following *"At equal contact the grid gives CsCl < NaCl < CuAu and NaCl < ZnS at every screening tested"* immediately with *"By the linearity argument of track Y, each inequality that holds for all x extends to every positive mixture of screened Coulomb potentials with convergent sums"* invites reading the family theorem as applicable to the new Track Z inequalities, whereas none of `NaCl < ZnS`, `CsCl < CuAu`, `NaCl < CuAu`, or B2 is certified "for all $x$" yet (as `Limits` line 32 later admits). Moreover, `"positive mixture ... with convergent sums"` omits **`non-zero`** and **`absolutely`** convergent lattice sums ($\int_{(0,1]} \kappa^{-2} d\mu + \int_{(1,\infty)} e^{-\kappa} d\mu < \infty$), which was the key mathematical correction in Track Y.
2. **Unqualified `"p = 1 is the one where the two are closest"`**: True only for **$p \ge 1$**; as shown above, $D_p \to 0$ for $0 < p < 1$. Also, for $1 < p \le 3$, $D_p$ is an analytic continuation / screened limit rather than a convergent direct lattice sum, and `z_bets.py` relied on the $[0, 0.2]$ quadratic head for up to $87.8\%$ of the value near $p = 1.05$.
3. **Attribution of `CsCl < NaCl` to the Track Z grid**: `z_bets.py` did not scan `D(x) = e_NaCl(x) - e_CsCl(x)` on the 297-point grid (only at 4 control points and Gauss nodes), though `CsCl < NaCl` is already established more strongly for all $x \ge 0$ by Article 4 Section 3.

### A4. Feasibility of `"for all x >= 0"` Proofs via Article 4 Section 3's Method, and Which Is Hardest

Article 4 Section 3 (`w1_certificate_v2.py`) certifies $F(x) > 0$ on $[0, \infty)$ in three pieces:
- **Piece 1 ($[0, x_1]$, Ewald splitting)**: Requires canceling the $r = 0$ Ewald self-terms and bounding $F(x) = \frac{1}{2}(P(x) - N(x)) \ge \frac{1}{2}(P(x_{\mathrm{R}}) - N(x_{\mathrm{L}})) - \text{tail} > 0$ on interval boxes using monotonicity of every real-space $F_r(x)$ and reciprocal $G_k(x)$.
- **Piece 2 ($[x_1, x_2]$, direct shell interval boxes of $e^{x d_{\min}} F(x)$)** + **Piece 3 ($[x_2, \infty)$, analytic first-shell vs all higher negative shells)**.

Using `verify_part_a.py`, we computed the exact quantitative feasibility metrics for all five Yukawa `"for all x >= 0"` inequalities (compared against Article 4's `NaCl - CsCl` baseline):

| Inequality ($F(x) > 0 \ \forall x \ge 0$) | Margin $F(0)$ at $x = 0$ | Ewald Self-Term Cancellation | Leading $e^{x d_{\min}} F(x)$ Constant | Nearest Competing Gap $\Delta R$ | Exact Piece-3 Closure $x_2$ | Bound at $x = 8$ | Feasibility Verdict |
|---|---:|---|---:|---:|---:|---:|---|
| *Ref (Art. 4): $e_{\mathrm{NaCl}} - e_{\mathrm{CsCl}}$ (eq. contact)* | `+0.007555` | Automatic ($\eta$ same) | `+1.000` | `0.1547` ($2/\sqrt{3}-1$) | `6.678` | `+0.2155` | *Already certified (2000+6000 boxes)* |
| **B6a**: $e_{\mathrm{CuAu}} - e_{\mathrm{CsCl}}$ (eq. contact) | `+0.084154` | Automatic (net shells at $r=1$) | `+2.000` | `0.1547` ($2/\sqrt{3}-1$) | **`3.818`** | `+1.2157` | **Very easy** (or free by transitivity from Art. 4 + B6b!) |
| **B1**: $e_{\mathrm{ZnS}} - e_{\mathrm{NaCl}}$ (eq. contact) | `+0.054755` | Automatic (or superposition id.) | `+1.000` | `0.4142` ($\sqrt{2}-1$) | **`3.880`** | `+0.8430` | **Very easy** ($7.2\times$ larger $F(0)$, closes by $x=4$) |
| **B6b**: $e_{\mathrm{CuAu}} - e_{\mathrm{NaCl}}$ (eq. contact) | `+0.076599` | Automatic (net shells at $r=1$) | `+1.000` | `0.4142` ($\sqrt{2}-1$) | **`3.991`** | `+0.8384` | **Very easy** ($10.1\times$ larger $F(0)$, closes by $x=4$) |
| **B2a**: $E_{\mathrm{NaCl}} - E_{\mathrm{ZnS}}$ (eq. density) | `+0.071949` | **Needs common physical $\eta$** | `+2.309` ($2/d_Z$) | `0.1340` ($1 - d_Z$) | **`4.068`** | `+1.2268` | **Feasible** (requires rescaled-lattice Ewald) |
| **B2b**: $E_{\mathrm{CsCl}} - E_{\mathrm{NaCl}}$ (eq. density) | `+0.066049` | **Needs common physical $\eta$** | `+3.000` | **`0.0911`** ($d_C - 1$) | **`4.795`** | `+1.0757` | **Feasible, HARDEST of the 5 Yukawa inequalities** |

- **All five `"for all x >= 0"` Yukawa inequalities ARE feasible** with Article 4 Section 3's method (in fact, all five have $8.7\times$ to $11.1\times$ larger margins at $x = 0$ and close Piece 3 earlier than Article 4's own `CsCl < NaCl` certificate!). Note two clean implementation points: (i) for CuAu, pre-cancel the $4$ like and $8$ opposite neighbours at the identical radius $r = 1$ into net weight $-4$ before building $P(x), N(x)$; (ii) for equal density (`B2a`, `B2b`), perform Ewald splitting in **physical rescaled coordinates $\mathbf{R} = d_X \mathbf{r}$ with a common splitting parameter $\eta$** (i.e. $\eta_{\mathrm{unit}, X} = \eta d_X$), so the self-integrals $-\frac{1}{2\sqrt{\pi}}\int_0^{\eta^2} t^{-1/2} e^{-x^2/(4t)} dt$ are identical and cancel!
- **Which is the hardest?**
  1. **Among the five `"for all x"` Yukawa inequalities**: **B2b ($E_{\mathrm{CsCl}}(x) - E_{\mathrm{NaCl}}(x) > 0$ at equal density)** is the hardest: it requires the rescaled-Ewald common-$\eta$ modification in Piece 1, has the smallest $x = 0$ gap (`0.06605`) of the five, and in Piece 3 its leading negative term is CsCl's *first* shell ($8$ opposite neighbours at $R = d_C \approx 1.091124$), whose prefactor $\frac{4}{d_C} \approx 3.666$ *exceeds* NaCl's $+3$ at $R = 1$ across a tiny exponential gap $\Delta R = d_C - 1 \approx 0.091124$, pushing Piece-3 closure furthest right ($x_2 = 4.795$).
  2. **If B5 ($\frac{d}{dp} D_p > 0$ for all real $p > 1$) is also included**: B5 is **harder than all five Yukawa inequalities** because positivity $D(k) > 0$ does not imply $\frac{d}{dp} D_p > 0$ ($\frac{\partial}{\partial p}[k^{p-2}/\Gamma(p-1)]$ changes sign). *However*, we found a direct bridge to Article 4's method: since $\int_0^\infty e^{-k} \frac{k^{p-2}}{\Gamma(p-1)} dk \equiv 1$, we can write $D_p = \mathbb{E}_{K \sim \mathrm{Gamma}(p-1, 1)}[g(K)]$ where $g(k) := e^k D(k)$. Because $\mathrm{Gamma}(p-1, 1)$ has strict monotone likelihood ratio in $p$, **certifying $g'(k) = e^k(D(k) + D'(k)) > 0$ for all $k \ge 0$** by differentiating the Ewald/shell blocks of Article 4 Section 3 would immediately prove $\frac{d}{dp} D_p > 0$ for **all real $p > 1$**!

---

# PART B — Checkout `fo` (Commit `e781d6f`, Track L2)

## Bet B3 — Continuation of the $h = 8 \dots 46$ Rightmost-Zero Curve ($t \approx 899$)

### Commands Run (B3)

```bash
# Verifier's independent Euler-pentagonal tau(n) + 160-bit FLINT acb continuation (h = 8 -> 46 and backward 8 -> 2)
taskset -c 3 nice -n 19 $VENV_ARB/bin/python3 -I -u \
  $OUT/verify_b3.py \
  > $OUT/verify_b3_output.txt 2>&1

# Verifier's Tier-B Arb Rouche parameter-interval tube proof of branch connectedness on h in [8.0, 12.0]
taskset -c 3 nice -n 19 $VENV_ARB/bin/python3 -I -u \
  $OUT/verify_b3_rouche.py \
  > $OUT/verify_b3_rouche_output.txt 2>&1
```

### Verifier's Own Numbers (B3)

Using our own evaluator of $G(s) = \zeta(s)\zeta(s-11)/L(\Delta, s)$ in 160-bit `flint.acb` (with $\tau(n)$ generated up to $N = 3200$ via Euler's pentagonal theorem $(\sum_{k \in \mathbb{Z}} (-1)^k q^{k(3k-1)/2})^{24}$ and rigorous Deligne tail $\frac{\sqrt{3} N^{7-\sigma}}{\sigma - 7}$), continuing with $\Delta h = 0.025$ on $[8, 12]$ and $\Delta h = 0.1$ on $[12, 46]$:

| $h$ | Verifier 15-dec Zero $s(h)$ along Continued Branch | Gap to `scan_full.txt.cert.json` | 9-dec JSON ULP Diff $(\Delta\sigma, \Delta t)$ | Certified Arb Residual $|G(s)-w_h|$ | $|G'(s(h))|$ |
|---:|---|---:|---|---:|---:|
| `8` | `11.49065953884127 + 899.0232997871801 i` | `2.401e-10` | `(+0, +0)` | `<= 1.04e-16` | `7.1299` |
| `9` | `11.4762757570892 + 898.993377212675 i` | `3.374e-10` | `(+0, +0)` | `<= 1.46e-16` | `8.1378` |
| `10` | `11.4616371910047 + 898.967993362527 i` | `4.733e-10` | `(+0, +0)` | `<= 1.98e-16` | `9.1565` |
| `12` | `11.4331548982717 + 898.927071940135 i` | `3.035e-10` | `(+0, +0)` | `<= 3.34e-16` | `11.2150` |
| `13` | `11.4196194677129 + 898.910257703052 i` | `2.919e-10` | `(+0, +0)` | `<= 4.20e-16` | `12.2518` |
| `14` | `11.4066198840176 + 898.895285716837 i` | `1.643e-10` | `(+0, +0)` | `<= 5.19e-16` | `13.2926` |
| `16` | `11.3822178585173 + 898.869686527659 i` | `5.909e-10` | `(+0, +0)` | `<= 7.63e-16` | `15.3840` |
| `18` | `11.3598079004827 + 898.848496144115 i` | `4.963e-10` | `(+0, +0)` | `<= 1.07e-15` | `17.4865` |
| `22` | `11.3201003344703 + 898.815156787705 i` | `5.553e-10` | `(+0, +0)` | `<= 1.91e-15` | `21.7182` |
| `25` | `11.2940011416243 + 898.795589471642 i` | `5.192e-10` | `(+0, +0)` | `<= 2.77e-15` | `24.9112` |
| `30` | `11.2559370216756 + 898.769725065548 i` | `6.370e-10` | `(+0, +1)` | `<= 4.71e-15` | `30.2624` |
| `46` | `11.1639899603571 + 898.717300218875 i` | `3.784e-10` | `(+0, +0)` | `<= 1.64e-14` | `47.5704` |

- **Worst gap on $h = 8 \to 12$**: `4.733e-10` (at $h = 10$). **Worst gap on $h = 8 \to 46$**: `6.370e-10` (at $h = 30$), matching `out/b3.txt` (`6.37e-10`) identically. In fact, because `scan_full.txt.cert.json` rounded coordinates to 9 decimals, our 15-digit roots match `cert.json` to **0 ULP** in 9 decimals for 11 of 12 targets and **1 ULP** at $h = 30$ (`.769725065548` near the half-ULP boundary).
- **Backward continuation for $h < 8$**: The $t \approx 899$ curve does **not** disappear for $h < 8$; it continues smoothly down to $h = 2$ (`h=7: 11.503850 + 899.059i`, `h=6: 11.513835 + 899.103i`, **peaking in $\sigma$ near $h \approx 5$ at `11.516142 + 899.156i`** before curving **left** to `h=4: 11.501395 + 899.218i`, `h=3: 11.459869 + 899.274i`, `h=2: 11.405990 + 899.304i`), where other branches ($t \approx 650.8, 822.2, 946.9$) overtake it on $t \le 1000$.

### Does the Curve Claim Follow? & Findings (B3)
- `[CONFIRMED (numerically at Tier X; upgraded to Tier B on [8, 12] by verifier) | Severity: Info]`
  1. **From the producer's script alone**: Discrete float64 Newton stepping ($\Delta h = 0.05$) gives very strong numerical evidence (`Tier [X]`) because $|G'(s)|$ increases smoothly from $7.13$ to $47.57$ (far from $0$), **but discrete float stepping does not by itself rigorously prove topological connectedness** (it cannot formally exclude jumping across a double-point saddle between steps, as `RESULT.md` line 18 properly concedes: *"Limite : continuation en flottant, pas une preuve de connexité"*).
  2. **Verifier's Tier-`[B]` upgrade**: In `verify_b3_rouche.py`, we covered the continuous parameter interval $h \in [8.0, 12.0]$ with **32 overlapping squares $B_\infty(s_{\mathrm{mid}}, 0.012)$** ($\Delta h = 0.125$) and certified in 96-bit Arb ball arithmetic that $F_{\mathrm{mid}}(z) = G(z) - w_{\mathrm{mid}}$ has winding $+1$ and $|F_{\mathrm{mid}}(z)| > w_{\mathrm{rad}}$ everywhere on $\partial B$ (`32/32` tubes certified!). By Rouché's theorem and the Implicit Function Theorem, **the curve claim DOES rigorously follow**: $s(h)$ is a unique, smooth ($G'(s(h)) \neq 0$) analytic curve connecting the certified zeros.
  3. **Important contextual caveat**: These 12 zeros are only the rightmost zeros *within N3's height window $0 < t \le 1000$* (properly signaled by quotes `« les plus à droite » de N3` in `RESULT.md`). As `B8` shows on $1000 < t \le 2000$, every $h \ge 8$ has zeros strictly further right, and window winners do **not** stay on a single curve in general (jumping across $t \approx 1379.4 \to 1920.2 \to 1968.1$ in `B8`).
- **Verdict for B3**: **ACCEPT**

---

## Bet B4 — Exclusion of the 11 Out-of-Domain Pairs of Charged Rock-Salt via Bohr's Theorem (1913)

### Commands Run (B4)

```bash
taskset -c 3 nice -n 19 $VENV_ARB/bin/python3 -I -u \
  $OUT/verify_b4_b7.py \
  > $OUT/verify_b4_b7_output.txt 2>&1
```

### Line-by-Line Audit of the Mathematical Argument in `RESULT.md` Section B4

1. **Is $f(s) = \sum_{n=1}^\infty (-1)^n r_3(n) n^{-s}$ entire and convergent somewhere, and is $\sigma_a = 3/2$ exact?**
   - **CONFIRMED.** Since $R(X) = \sum_{1 \le n \le X} r_3(n) = \frac{4}{3}\pi X^{3/2} + O(X)$, summation by parts gives $\sum_{n=1}^\infty r_3(n) n^{-\sigma} < \infty$ for all $\sigma > 3/2$ (so $\sigma_a \le 3/2$ and the Dirichlet series converges on $\operatorname{Re} s > 3/2$) and $\sum_{n=1}^N r_3(n) n^{-3/2} \ge c \ln N \to \infty$ at $\sigma = 3/2$ (so $\sigma_a \ge 3/2$). Hence **$\sigma_a = 3/2$ exactly** *(minor completeness note: `RESULT.md` states divergence at $\sigma = 3/2$, which gives $\sigma_a \ge 3/2$ — the half needed for $3/2 \le \theta + 1/2$ — while convergence for $\sigma > 3/2$ gives $\sigma_a \le 3/2$ and "convergent somewhere")*.
   - Furthermore, via Mellin transform $\Gamma(s) f(s) = \int_1^\infty u^{s-1}(\vartheta_4(u)^3 - 1) du + \int_0^1 u^{s-1} \vartheta_4(u)^3 du - \frac{1}{s}$, since $\vartheta_4(u)^3 = (\pi/u)^{3/2}\vartheta_2(\pi^2/u)^3 = O(u^{-3/2} e^{-3\pi^2/(4u)})$ decays exponentially as $u \to 0^+$ and $\frac{1}{s\Gamma(s)} = \frac{1}{\Gamma(s+1)}$ is entire, **$f(s)$ extends to an entire function on $\mathbb{C}$**.
2. **Is the step *"$f - P$ bounded on $\operatorname{Re} s \ge \theta \implies f$ bounded on $\operatorname{Re} s \ge \theta$"* right (even when $\theta < 0$)?**
   - **CONFIRMED.** Here $P(s) = a(n_1) n_1^{-s} + a(n_2) n_2^{-s}$ with integers $1 \le n_1 < n_2$. Because $\log n_k \ge 0$ for every integer $n_k \ge 1$, for **every** $\theta \in \mathbb{R}$ (including $\theta < -1 < 0$, which occurs for pairs $(2,3), (2,4), (3,4)$ where $\sigma_0 = -1$) and every $\operatorname{Re} s = \sigma \ge \theta$, $|n_k^{-s}| = e^{-\sigma \log n_k} \le n_k^{-\theta} < \infty$. Thus $|P(s)| \le |a(n_1)| n_1^{-\theta} + |a(n_2)| n_2^{-\theta}$ on $\operatorname{Re} s \ge \theta$, so $\|f - P\|_\infty \le \rho \implies \|f\|_\infty \le \rho + |a(n_1)| n_1^{-\theta} + |a(n_2)| n_2^{-\theta} < \infty$.
3. **Is Bohr's theorem (1913) quoted and applied correctly?**
   - **CONFIRMED.** Bohr's theorem (*J. Reine Angew. Math.* 143, 1913, 203–211; Hardy & Riesz 1915, Thm. 52) states that if an ordinary Dirichlet series $\sum_{n=1}^\infty a_n n^{-s}$ converges somewhere and its sum function $f(s)$ extends holomorphically and boundedly to the open half-plane $\operatorname{Re} s > \theta$, then the Dirichlet series converges uniformly on $\operatorname{Re} s \ge \theta + \delta$ for every $\delta > 0$ (so $\sigma_u \le \theta$). Combined with Bohr's inequality $\sigma_a - \sigma_u \le 1/2$ (immediate from Bohr-Parseval $\sum |a_n|^2 n^{-2\alpha} < \infty$ for $\alpha > \sigma_u$ and Cauchy-Schwarz against $\sum n^{-1-2\varepsilon} < \infty$; note Carlson's 1922 mean-square theorem even gives $\sum |a_n|^2 n^{-2\sigma} \le \sup_{\operatorname{Re} s > \theta} |f(s)|^2$ directly for $\sigma > \theta$ without needing uniform convergence first!), we obtain $3/2 = \sigma_a \le \sigma_u + 1/2 \le \theta + 1/2 \implies \theta \ge 1$. *(Precision note: in prose, "Une série de Dirichlet bornée sur $\operatorname{Re} s > \theta$" means a Dirichlet series convergent somewhere whose analytic continuation is holomorphic and bounded on $\operatorname{Re} s > \theta$; here holomorphicity is already established because $f$ is entire.)*
4. **Is the pair $(1, 2)$ with $\sigma_0 = 1$ exactly handled correctly?**
   - **CONFIRMED.** For $(n_1, n_2) = (1, 2)$, $|a(1)| = 6$ and $|a(2)| = 12$, so $P(c) = -6 + 12 \cdot 2^{-c} = 0 \implies \operatorname{Re}(c) = \sigma_0 = \frac{\log(12/6)}{\log(2/1)} = 1$ **algebraically exact** (the other 10 out-of-domain pairs have exact values $-1, -1, -1, 0, 0$ and Arb-certified values $\le \frac{\log 4}{\log 5} = 0.861353116... < 1$). Crucially, `twoShell_zeros_on_beat_lattice` (`fo/lean/Harmonic/TwoShell.lean` lines 113–116) explicitly requires **strict positivity `(hr : 0 < r)`** and boundedness `(hR : ∀ z : ℂ, c.re - r ≤ z.re → ‖f z - P z‖ ≤ ρ)`. Even when $\sigma_0 = 1$, $r > 0$ forces $\theta := \sigma_0 - r = 1 - r < 1$, contradicting $\theta \ge 1$. (Whether $f$ is bounded on $\operatorname{Re} s \ge 1$ itself is irrelevant because $r > 0$ pushes the half-plane strictly left of $1$.)
5. **Is *"315 of 315 hypotheses false"* justified?**
   - **CONFIRMED with explicit scope statement.** Re-auditing all 315 rows of `L1_two_shell_radius/out/l1_rows.json` (`21` series $\times \binom{6}{2} = 15$ pairs among the **first 6 non-zero shells**) for the **half-plane theorem `twoShell_zeros_on_beat_lattice`**:
     - `296` pairs (`11` simple cubic with $\sigma_0 \le 1 < 3/2$; `15` Leech with $\sigma_0 \le 11.0078 < 12$; `270` Niemeier with $\sigma_0 \le 11.9912 < 12$): $|f(\sigma)| \to +\infty$ as $\sigma \to (3/2)^+$ or $12^+$, so **no** function $f : \mathbb{C} \to \mathbb{C}$ agreeing with the Dirichlet series on its convergence half-plane can be differentiable (`hfd`) or have bounded remainder (`hR`) at the real-axis pole $z = 3/2$ or $z = 12$, which lies inside $\operatorname{Re} z \ge \sigma_0 - r$ for every $r > 0$.
     - `8` pairs (in-domain $(3,5), (3,6), (4,5), (4,6)$ of charged rock-salt and simple cubic, $\sigma_0 > 3/2$): `hR ∧ hdom` is false for all $r > 0, \rho \in \mathbb{R}$ by Bohr vertical-line mean ($8q \ge 34.227 > 1$).
     - `11` pairs (out-of-domain charged rock-salt, $\sigma_0 \le 1$): `hR` is false for the entire analytic continuation $f$ (and `hfd` is false without analytic continuation) for all $r > 0, \rho \in \mathbb{R}$ by Bohr's 1913 theorem.
     - *Scope caveat*: This falsifies all 315 first-6-shell instances of the **half-plane** theorem `twoShell_zeros_on_beat_lattice`; it does not address the **single-disc** theorem `twoShell_zero` on one isolated compact disc $B(\sigma_0 + i t_k, r)$ at high $t_k \neq 0$ (which avoids real-axis poles and half-plane supremum bounds), nor shell pairs beyond the first 6 shells.

### Findings (B4)
- `[CONFIRMED | Severity: Info]` All 11 balance heights of charged rock-salt satisfy $\sigma_0 \le 1$ (with exact maximum $1$ at $(1,2)$), and the deductive exclusion via Bohr's 1913 theorem is mathematically sound.
- `[REFUTED (missing reproducibility script & float artifact in out/b4.txt) | Severity: Minor]` No `b4.py` script was committed in `experiments/L2_four_bets/` showing how `out/b4.txt` was generated, and `out/b4.txt` line 13 printed `max sigma0 = 1.0000000000000002` (an IEEE-754 float64 artifact from `(log(12)-log(6))/log(2)` in `l1_rows.json` that exceeds `1.0` by `2e-16` in raw float, though `RESULT.md` line 25 rightly notes $12/6 = 2$ gives $1$ exactly).
- **Verdict for B4**: **ACCEPT WITH CORRECTIONS**

---

## Bet B7 — Sign Changes of $M_L(x)$ up to $10^6$ for $h \ge 9$ vs $h = 8$

### Commands Run & Verifier's Own Numbers (B7)

`verify_b4_b7.py` computed $\tau(n)$ up to $10^6$ via Euler's pentagonal theorem, $\sigma_{11}(n)$ via linear prime-sieve multiplicativity, and the exact integer-scaled Dirichlet inverse using reduced coefficients $\tilde{a}(n) = a(n)/24 \in \mathbb{Z}$ with $\tilde{a}(1) = h$ (verified against $\sum_{d \mid n} a(d) m(n/d) = 0$ up to $n = 999{,}983$), recording snapshots at $X = 10^5, 2\cdot 10^5, 5\cdot 10^5, 10^6$:

| $h$ | $a(1)$ | Sign Changes at $X = 10^5$ | Sign Changes at $X = 2\cdot 10^5$ | Sign Changes at $X = 5\cdot 10^5$ | Sign Changes at $X = 10^6$ | First / Last Change $n$ ($\le 10^6$) | Exact Zeros $M_L(n)=0$ | Producer $X = 10^6$ |
|---:|---:|---:|---:|---:|---:|---|---:|---:|
| **`8`** | `192` | **`311`** (last `94529`) | `483` (last `184626`) | `1039` (last `487387`) | **`1855`** | `2` / `974863` | `0` | **`1855`** (`974863`) |
| **`9`** | `216` | **`1`** (last `2`) | `1` (last `2`) | `1` (last `2`) | **`1`** | `2` / `2` | `0` | **`1`** (`2`) |
| `10` | `240` | `1` (last `2`) | `1` (last `2`) | `1` (last `2`) | `1` | `2` / `2` | `0` | `1` (`2`) |

### Findings & New Analytic Result via Landau's Theorem (B7)
- `[CONFIRMED | Severity: Info]` Our independent exact-integer algorithm matches `out/b7_n3b_X1000000.txt` identically (`1,855` strict sign changes for $h = 8$ with last change at $n = 974{,}863$; `1` strict sign change at $n = 2$ for $h = 9$ and $h = 10$), and also recovers the intermediate $X = 10^5$ control (`311` for $h = 8$, `1` for $h = 9$) matching `N3_rightmost_zero/out/n3b_X100000.json`.
- `[REFUTED (unexecuted preregistered control, self-disclosed) | Severity: Minor]` As the producer candidly reported in `RESULT.md` lines 34–37, `PREREG.md` required recovering the $10^5$ counts in the same pass via intermediate output, which `n3b.py` lacked (now supplied by `verify_b4_b7.py`).
- **`[NEW MATHEMATICAL PROOF BY VERIFIER | Severity: High Scientific Value]` For $h = 9$, *"plus jamais après $n = 2$"* is FALSE as $x \to \infty$ (Skewes phenomenon proved via Landau's theorem!)**:
  `RESULT.md` line 33 notes *"aucune explication n'est donnée, et « jamais » n'est pas prouvé."* Using 180-bit Arb IVT bisection in `verify_b4_b7.py`, we computed the unique real zero $\sigma_{\mathrm{real}}(h) \in (11, 12)$ of $f_h(s)$ (note $f_h(\sigma) > 0$ on $(12, \infty)$ and $f_h$ has a pole at $s = 12$, so $1/f_h(12) = 0$ is holomorphic at $s = 12$; thus $\sigma_{\mathrm{real}}(h)$ is the rightmost real singularity of $\frac{1}{f_h(s)} = \sum_{n=1}^\infty m(n) n^{-s} = s \int_1^\infty M_L(x) x^{-s-1} dx$):
  - $h = 8$: $\sigma_{\mathrm{real}}(8) = 11.352356682 < \sigma_{\mathrm{complex, B8}}(8) = 11.520353684$ ($\Delta\sigma = +0.1680$) $\implies$ rapid oscillation ($1{,}855$ changes by $10^6$).
  - **$h = 9$**: **$\sigma_{\mathrm{real}}(9) = 11.445335562 < \sigma_{\mathrm{complex, B8}}(9) = 11.507378269$** ($\Delta\sigma = \mathbf{+0.062043} > 0$; also $< 11.476275757$ from N3!). By **Landau's theorem (1905)** on Mellin-Dirichlet integrals of eventually one-signed functions, if $M_L(x) \le 0$ held for all $x \ge 2$, then $1/f_9(s)$ could have no singularity with $\operatorname{Re} s > \sigma_{\mathrm{real}}(9) = 11.445336$. The certified complex zero at $11.507378 + 1379.432 i$ **rigorously proves that $M_L(x)$ for $h = 9$ MUST change sign infinitely often as $x \to \infty$** (suppressed up to $10^6$ because the oscillatory residue $\frac{x^\rho}{\rho f_9'(\rho)}$ is damped by $1/|\rho| \sim 10^{-3}$ while $(10^6)^{0.062} \approx 2.36$, a classic Skewes delay!).
  - **$h \ge 10$**: At $h = 10$, **$\sigma_{\mathrm{real}}(10) = 11.514527294 > 11.493889228$** ($\Delta\sigma = -0.0206$, growing to $-0.6738$ at $h = 46$): $h = 10$ is the true crossover where the real zero moves to the right of the known complex zeros!
- **Verdict for B7**: **ACCEPT WITH CORRECTIONS** (the preregistered prediction up to $10^6$ holds; note missing $10^5$ intermediate printout and add the Landau-theorem proof that $h = 9$ eventually oscillates).

---

## Bet B8 — Out-of-Sample Height Window $1000 < t \le 2000$ (`N3-a`)

### Commands Run (B8)

```bash
# Part 1 & 2: Exact Spearman, RESULT.md check, and 4-zero recertification (Pure-Arb Winding + Complex Krawczyk)
taskset -c 3 nice -n 19 $VENV_ARB/bin/python3 -I -u \
  $OUT/verify_b8.py \
  > $OUT/verify_b8_output.txt 2>&1

# Part 3a-b: Dominance threshold audit (main.rs vs N2 JSON) & h=5 -> h=4 branch continuation
taskset -c 3 nice -n 19 $VENV_ARB/bin/python3 -I -u \
  $OUT/verify_b8_part3.py \
  > $OUT/verify_b8_part3_output.txt 2>&1

# Part 3c: Independent 4x-finer (step = 0.0025) vectorized NumPy search for h = 4 & h = 5 on t in [1220, 1320]
taskset -c 3 nice -n 19 $VENV_NUMPY/bin/python3 -I -u \
  $OUT/verify_b8_subwindow_numpy.py \
  > $OUT/verify_b8_subwindow_numpy_output.txt 2>&1
```

### Verifier's Own Numbers (B8)

1. **Exact Spearman Coefficient & `RESULT.md` Audit**:
   - All 18 real parts in `RESULT.md` lines 39–43, `t = 1735.68` for $h = 2$, the F21 $h = 2$ control zero `12.436035142561 + 1083.4179207317 i`, and the 6 rank-inversion pairs `[(4, 5), (4, 6), (4, 7), (4, 8), (4, 9), (5, 6)]` match `b8_scan_1000_2000.txt.cert.json` and `b8_scan_1000_2000.txt` identically.
   - All 18 $\sigma$-values and $h$-values are strictly distinct (no ties): $\sum_{i=1}^{18} d_i^2 = 1906$, $n(n^2 - 1) = 18 \times 323 = 5814$, giving exact rational Spearman correlation:
     $$\rho = 1 - \frac{6 \times 1906}{5814} = -\frac{5622}{5814} = -\frac{937}{969} = -0.9669762641898865\dots \longrightarrow \mathbf{-0.9670} \le -0.8.$$
2. **Independent Recertification of 4 Zeros ($h = 2, 4, 5, 46$, exceeding the requested 3) via Pure-Arb Winding (`acb.arg()`) AND Complex Krawczyk Contraction on $D(s_0, 10^{-8})$**:

| $h$ | Verifier 20-Digit Certified Zero $s^*$ (`\|s - s0\| < K_rad < 1e-8`) | Pure-Arb Winding on $B_\infty(10^{-3})$ | Shifted $+0.01$ Box | Krawczyk Contraction Radius `K_rad` ($< 10^{-8}$) | Gap to 9-dec `cert.json` |
|---:|---|---|---|---:|---:|
| **`2`** | `12.440224909819998317 + 1735.6800391711296173 i` | `[1.000000000000 +/- 2.54e-14]` | `[+/- 1.73e-15]` | **`3.153e-10`** (`CONTRACTED`) | `2.218e-10` |
| **`4`** | `11.503809467181157306 + 1769.9342027335565841 i` | `[1.0000000000 +/- 2.14e-12]` | `[+/- 5.73e-14]` | **`4.209e-09`** (`CONTRACTED`) | `4.792e-10` |
| **`5`** | `11.538070287644212372 + 1267.6581615092190111 i` | `[1.0000000000 +/- 6.65e-12]` | `[+/- 1.25e-13]` | **`1.643e-09`** (`CONTRACTED`) | `4.179e-10` |
| **`46`** | `11.236554702613168628 + 1968.0699771710601031 i` | `[1.000000000 +/- 7.02e-11]` | `[+/- 3.59e-12]` | **`8.489e-10`** (`CONTRACTED`) | `3.915e-10` |

3. **Search for Missed Zeros Further Right ($h = 4$ and $h = 5$, Height-100 Sub-Window $t \in [1220, 1320]$)**:
   - We selected $t \in [1220, 1320]$ (height 100) specifically because it contains $h = 5$'s window winner `11.538070288 + 1267.658161509 i` (and $h = 6$'s winner `11.538648301 + 1267.724676100 i`), making it the prime place where a missed $h = 4$ zero could hide.
   - **Independent $4\times$-finer (`step = 0.0025`, $16\times$ more cells) 2D scan** (`verify_b8_subwindow_numpy.py`, using direct product $q\prod(1-q^m)^{24}$ and matrix-vectorized Euler-Maclaurin on $[11.0, 12.7325] \times [1220, 1320]$):
     - For **$h = 4$**: found **85 zeros**, matching all **85 zeros** in `b8_scan_1000_2000.txt` (`missed_by_prod = []`, `missed_by_us = []`, max position difference `5.93e-11`). Rightmost zero in $[1220, 1320]$ is `11.503458631 + 1267.574505404 i`.
     - For **$h = 5$**: found **85 zeros**, matching all **85 zeros** in `b8_scan_1000_2000.txt` (`missed_by_prod = []`, `missed_by_us = []`, max position difference `5.50e-11`). Rightmost zero in $[1220, 1320]$ is `11.538070288 + 1267.658161509 i`.
   - **Why $h = 4$ sits left of $h = 5$ (no missed zero!)**: Continuing $h = 5$'s winner `11.538070288 + 1267.658162 i` smoothly down to $h = 4$ lands at **`11.503458631 + 1267.574505404 i`** — which *was* found by the producer's scan, and genuinely curved **left** below $h = 4$'s winner `11.503809467 + 1769.934203 i` (by `0.000351`), just as the $t \approx 899$ branch in B3 peaked in $\sigma$ near $h = 5$ and curved left for $h \le 4$.

### Findings (B8)
- `[CONFIRMED | Severity: Info]` All 18 reported values, Spearman $\rho = -0.9670$, inversions, recertified roots ($h = 2, 4, 5, 46$), and height-100 sub-window completeness (`85/85` zeros each for $h = 4, 5$, zero missed roots) are confirmed.
- `[REFUTED (code-level comment/rounding error in main.rs, saved by 0.01 grid ceil) | Severity: Minor-Medium]` `N3_rightmost_zero/rust/src/main.rs` line 70 states `// h, sigma_dom (N2_dominance/RESULT.md, rounded up at the 6th decimal)` with `(4, 12.722002)` and `(5, 12.607319)`. In fact, `N2_dominance/RESULT_N2.json` gives $\sigma_{\mathrm{dom}}(4) = 12.72200225288\dots$ and $\sigma_{\mathrm{dom}}(5) = 12.60731922809\dots$, so `RESULT.md` rounded to **nearest** (down!), and at $\sigma = 12.722002$ our Arb check shows $\sum_{n \ge 2} a_4(n) n^{-\sigma} = 96.0000444 > 96$ (dominance fails by $4.4 \times 10^{-5}$; true 6-decimal ceiling is `12.722003`, where the sum is `95.999869 < 96`). Fortunately, `main.rs` line 73 computes `((sd - 11.0) / step - 1e-9).ceil()`, which for `step = 0.01` pushed the right grid boundary out to `12.73` ($h=4$) and `12.61` ($h=5$), safely covering true $\sigma_{\mathrm{dom}}$ (for steps $\le 10^{-6}$ it would subtly clip the strip!).
- `[REFUTED (latent branch-cut & radius bug in n3_arb.py seg_arg, benign on these boxes) | Severity: Minor-Medium]` In `n3_arb.py` lines 29–32: (i) `arb(mid.real.mid(), abs(half.real).upper())` drops `mid.real.rad()` when `cs` is a non-dyadic decimal like `arb('11.503809467')`; and (ii) `math.atan2(float(q.imag.mid()), float(q.real.mid()))` converts the Arb quotient `q = f(b)/f(a)` to unverified `float64` without checking that `q` avoids the branch cut $(-\infty, 0]$ (when $f(\text{ball})$ lies in an open half-plane like $\operatorname{Im} z > 0$, `q` can approach $-1 + 0^+ i$, where a 1-ULP midpoint sign flip jumps `atan2` by $-2\pi$, i.e. $\pm 1$ full winding number!). Using FLINT's native ball `q.arg()` with `ang.rad() < 0.05` (as in `verify_b8.py`) eliminates both flaws; all tested `cert.json` boxes remain 100% valid.
- `[UNCLEAR (inherent float scan limitation, properly disclosed) | Severity: Minor]` On the producer's `0.01` grid, `max_phase_step` reached `3.1394` rad for $h = 4$ and `3.1399` rad for $h = 5$ (within $0.002$ rad of $\pi = 3.1416$, when a zero sits very close to a grid edge). While our `0.0025` scan confirmed zero missed roots on `[1220, 1320]`, float grid scans remain Tier `[X]` for completeness, as `RESULT.md` rightly states.
- **Verdict for B8**: **ACCEPT WITH CORRECTIONS**

---

# Rankings of the Eight Bets & Recommended Top Three to Pursue

## (a) Ranking by Solidity (Current Mathematical & Epistemic Rigor, Highest to Lowest)

1. **B4 (`fo`, deductive exclusion of the 11 out-of-domain rock-salt pairs)** — *Pure deduction (`Tier [C]` + `[B]` exact $\sigma_0$)*: rests on classical Bohr (1913) + exact algebra $\sigma_0(1,2) = 1$ + strict $r > 0$ in the Lean theorem; zero grid or truncation gaps.
2. **B7 (`fo`, exact-integer sign changes of $M_L(x)$ up to $10^6$)** — *Exact integer arithmetic (`Tier [B]` on $n \le 10^6$)*: finite, deterministic integer statement verified by two independent exact algorithms (no floating-point approximation anywhere in the tested claim).
3. **B3 (`fo`, single zero curve from $h = 8$ to $46$ in N3)** — *`Tier [X]` across $[8, 46]$, now upgraded to `Tier [B]` on $[8, 12]$*: hits 11 independent Arb-certified targets to $6.4 \times 10^{-10}$ (0–1 ULP of 9-decimal JSON rounding) with $|G'(s)| \in [7.1, 47.6]$ far from zero.
4. **B6 (`fm`, CsCl < CuAu held; NaCl > CuAu crossing refuted)** — *Pointwise Arb-certified on 219 pts `[0, 60]` including exact $M_{\mathrm{CuAu}}$*: smooth, large-margin ($+0.084$ and $+0.077$) Yukawa comparisons whose Piece-3 analytic bound already closes at $x \ge 3.99$, plus an honest negative result on Part 2.
5. **B1 (`fm`, NaCl < ZnS at equal contact)** — *Pointwise Arb-certified on 219 pts `[0, 60]`*: clean, large-margin ($+0.055$) inequality down to $x = 0$ with exact superposition identity $e_{\mathrm{ZnS}}(x) = \frac{1}{2}e_{\mathrm{CsCl}}(x) + \frac{\sqrt{3}}{4}e_{\mathrm{NaCl}}(\frac{2}{\sqrt{3}}x)$, needing only box subdivision on $[0, 3.88]$ to become a full `[B]` theorem for all $x \ge 0$.
6. **B2 (`fm`, equal-density reversal ZnS < NaCl < CsCl)** — *Pointwise Arb-certified on 219 pts `[0, 60]` + exact $p = 4,6,9,12$*: numerically rock-solid (minor 1-ULP $R=120$ truncation at $p=4$ in `z_output.txt`), though physically artificial without hard cores and slightly subtler to certify for all $x \ge 0$.
7. **B5 (`fm`, $D_p$ increasing in $p$ on $[1.05, 24]$)** — *41-point grid (`Tier [X]` in producer, confirmed by exact theta-Mellin)*: producer's value at $p = 1.05$ relied $87.8\%$ on an uncertified quadratic interpolation on $[0, 0.2]$, $1 < p \le 3$ is an analytic continuation rather than a convergent sum, and the $p = 1$ minimum prose omitted $p \ge 1$.
8. **B8 (`fo`, Spearman $\le -0.8$ on $1000 < t \le 2000$)** — *Certified individual zeros (`Tier [B]`), but heuristic float64 completeness (`Tier [X]`)*: individual zeros and Spearman $\rho = -0.9670$ are solid, but window-rightmost rankings depend on an uncertified $0.01$ float grid (with phase jumps up to $3.1399$ rad $< \pi$) over an arbitrary finite height slice $t \in (1000, 2000]$.

## (b) Ranking by Potential Article Value If Pushed Further (Highest to Lowest)

1. **B7 (`fo`, Mertens-Niemeier sign-change transition between $h \le 9$ and $h \ge 10$)** — **Highest scientific upside**: uncovers a striking arithmetic-analytic phase transition in the Dirichlet inverse of Niemeier theta series, directly tied via **Landau's theorem** to the crossing between the real zero $\sigma_{\mathrm{real}}(h) \in (11, 12)$ and the rightmost complex zeros $\sigma^*_{\mathbb{C}}(h)$, including a **provable Skewes-type phenomenon at $h = 9$** ($1$ sign change up to $10^6$, yet guaranteed infinitely many sign changes because $\sigma_{\mathrm{real}}(9) = 11.44534 < 11.50738$).
2. **B1 + B6 (`fm`, upgrading equal-contact `CsCl < NaCl < ZnS < CuAu` to Tier-`[B]` certificates for all $x \ge 0$ + Track Y family corollary)** — **High value for Article 4**: certifying `NaCl < ZnS` (B1) and `NaCl < CuAu` (B6b) for all $x \ge 0$ (which by transitivity with Article 4's `CsCl < NaCl` immediately certifies `CsCl < CuAu`, or even `CsCl < NaCl < ZnS < CuAu`!) upgrades Leunissen *et al.*'s qualitative *"CuAu and ZnS are un- or metastable"* into a complete, certified theorem across the **entire Track Y positive-mixture cone** (including inverse powers $p > 3$ and exact $M_{\mathrm{CuAu}} = 1.59436736\dots$). Note B1 and B6 are grouped operationally below as distinct bets #2 (B1) and #4 (B6).
3. **B4 (`fo`, closing L1 to 315/315 false hypotheses via Bohr 1913)** — **High structural closure for the lattice paper**: turns an awkward *"307 out-of-domain / undecided"* table in L1 into a clean, complete **315/315 impossibility result** explaining *why* two-shell beat dominance fails across every tested lattice series ($296$ by real-axis poles, $8$ by Bohr mean, $11$ by Bohr's $\sigma_a - \sigma_u \le 1/2$ theorem).
4. **B6 (`fm`, CuAu $L1_0$ at equal contact + exact Madelung constant $M_{\mathrm{CuAu}}$)** — Pairs naturally with B1 in Article 4 to cover the main competitor structure (`CuAu`) discussed in Hynninen *et al.* (2006) and refutes the intuitive small-$x$ NaCl–CuAu crossing hypothesis.
5. **B5 (`fm`, monotonicity of $D_p$ in $p \ge 1$: Coulomb $p = 1$ as the closest point in the super-Coulomb cone)** — Nice conceptual punchline for Article 4 (*"among all inverse powers $p \ge 1$, unscreened Coulomb $p = 1$ is where NaCl comes closest to CsCl, within $0.86\%$"*), especially if proved for all real $p \ge 1$ via our Gamma$(p-1, 1)$ stochastic-dominance identity $D_p = \mathbb{E}[e^K D(K)]$.
6. **B8 (`fo`, out-of-sample replication of $\sigma$-vs-$h$ anti-correlation + persistence of the $h = 4$ anomaly)** — Useful empirical validation in the Niemeier paper (replicates N3-a out-of-sample with $\rho = -0.9670$, finds a record $h = 2$ zero at $\sigma = 12.440225$, and confirms $h = 4$ is a reproducible structural exception rather than a $t \le 1000$ fluke), though inherently window-dependent without global $\sigma^*(h)$ bounds.
7. **B2 (`fm`, equal-density reversal `ZnS < NaCl < CsCl` for all $x \ge 0$ and $p > 3$)** — Clean pedagogical contrast in Article 4 Section 5 showing that baseline ordering flips completely depending on whether contact distance or number density is held fixed, though limited physically because point charges without hard cores favor low-coordination collapse.
8. **B3 (`fo`, local branch continuation of N3 winners on $h \in [8, 46]$)** — Useful sanity check justifying a phrase in N3 (*"same implicit-function branch on $t \le 1000$"*), and its backward continuation ($h = 8 \to 2$, peaking near $h = 5$) helps explain why branches turn left at small $h$, but by itself it is an expected consequence of $G' \neq 0$ on one local strand at $t \approx 899$.

*(Note separating B1 and B6 individually in ranking (b): `1. B7`, `2. B1`, `3. B4`, `4. B6`, `5. B5`, `6. B8`, `7. B2`, `8. B3`.)*

## Top Three Bets I Would Pursue & Concrete Next Step for Each

1. **Pursue #1: Bet B7 (`fo` — The $M_L(x)$ Sign-Change Phase Transition & Skewes Phenomenon at $h = 9$)**
   - **Why**: Combines exact arithmetic (`Tier [B]`), analytic number theory (Landau's 1905 theorem), and the complex zeros from N3/B8 into a genuine mathematical theorem rather than just an empirical count.
   - **Concrete next step**: Write a short, self-contained **hand + Arb-certified theorem** proving that **$M_L(x)$ changes sign infinitely often for every $h \in \{2, 3, 4, 5, 6, 7, 8, 9\}$**: (i) for $h \in \{2, 3\}$, $f_h(\sigma) > 0$ has no real zero on $[11, \infty)$ while certified complex zeros exist at $\operatorname{Re}\rho > 11.88$; (ii) for $h \in \{4, \dots, 9\}$, certify in Arb that $f_h(\sigma) \neq 0$ on $(\sigma_{\mathrm{real}}(h), 12) \cup (12, \infty)$ (with $1/f_h(12) = 0$ holomorphic) while $\sigma_{\mathrm{real}}(h) < \operatorname{Re}\rho_{\mathrm{cert}}(h)$ (including $\sigma_{\mathrm{real}}(9) = 11.445336 < 11.507378$), and apply Landau's theorem + estimate the effective Skewes scale $X_{\mathrm{Skewes}}(9)$ from $\frac{x^\rho}{\rho f_9'(\rho)}$ vs $\frac{x^{\sigma_{\mathrm{real}}}}{\sigma_{\mathrm{real}} f_9'(\sigma_{\mathrm{real}})}$; (iii) investigate whether for large $h$ (e.g. $h = 46$, where $\sigma_{\mathrm{real}}(46) = 11.91031$) one can prove $\sigma^*(46) = \sigma_{\mathrm{real}}(46)$ (no complex zeros in $\operatorname{Re} s \ge \sigma_{\mathrm{real}}(46)$!).
2. **Pursue #2: Bet B1 (paired with B6b in `fm` — Full Tier-`[B]` Certificates for `CsCl < NaCl < ZnS < CuAu` for All $x \ge 0$)**
   - **Why**: Directly upgrades Article 4 Section 3 from a two-crystal theorem (`CsCl < NaCl`) to a **four-crystal certified equal-contact hierarchy** (`CsCl < NaCl < ZnS < CuAu`, or at minimum `CsCl < NaCl < ZnS` and `CsCl < NaCl < CuAu`) valid for **all $x \ge 0$** and therefore—by Track Y's Fubini/Tonelli corollary—across every non-zero positive Yukawa mixture and all inverse powers $p > 3$. Because margins at $x = 0$ are $7\times$–$11\times$ larger than `CsCl < NaCl` and Piece 3 closes by $x_2 = 4.0$, the computation is tiny.
   - **Concrete next step**: Adapt `w1_certificate_v2.py` to certify $e_{\mathrm{ZnS}}(x) - e_{\mathrm{NaCl}}(x) > 0$ (B1) and $e_{\mathrm{CuAu}}(x) - e_{\mathrm{NaCl}}(x) > 0$ (B6b, grouping CuAu's $r=1$ shell into net weight $-4$, plus optionally $e_{\mathrm{CuAu}}(x) - e_{\mathrm{ZnS}}(x) > 0$) on $[0, 2]$ via Arb Ewald boxes (width $0.005$, ~400 boxes), $[2, 4.5]$ via direct shell boxes, and $[4.5, \infty)$ via Piece 3, including the 52-digit Arb value of $M_{\mathrm{CuAu}} = 1.5943673628\dots$.
3. **Pursue #3: Bet B4 (`fo` — Complete 315/315 Impossibility Closure for L1)**
   - **Why**: Zero additional heavy compute needed; converts 307 "undecided / out-of-domain" cases in L1 into a clean, rigorous **315/315 false-hypothesis theorem** for `twoShell_zeros_on_beat_lattice`.
   - **Concrete next step**: Commit a deterministic `b4_verify.py` script using `flint.arb` (eliminating the missing-script gap and the `1.0000000000000002` float64 artifact), add a dated addendum to `L1_two_shell_radius/RESULT.md` recording the $296 + 8 + 11 = 315$ breakdown with explicit citation to Bohr (1913) (*J. Reine Angew. Math.* 143, 203–211) or Carlson's (1922) mean-square inequality + Cauchy-Schwarz, and state explicitly that the exclusion applies to the half-plane beat-lattice theorem `twoShell_zeros_on_beat_lattice` on the first 6 non-zero shells.

---

# What Was NOT Checked

1. **Part A (`fm`)**:
   - While we certified 219 discrete screening values $x \in [0, 60]$ in 180-bit Arb ball arithmetic (including $x = 0$ and 40 values in $(0, 0.2)$) and computed exact Piece-3 thresholds $x_2 \in [3.82, 4.80]$, we did **not** run continuous interval-box subdivision covering every real $x \in [0, x_2]$ for B1, B6, or B2, nor did we prove $g'(k) = \frac{d}{dk}[e^k D(k)] > 0$ on all $k \ge 0$ for B5.
   - We did **not** vary the tetragonal distortion $c/a \neq 1$ of CuAu $L1_0$, test non-lattice competitors, unequal charges, hard cores, polymer brushes, or finite-temperature free energies ($T > 0$).
2. **Part B (`fo`)**:
   - **B3**: Our Tier-`[B]` Rouché parameter-tube connectedness certificate covered $h \in [8.0, 12.0]$ (32 overlapping tubes); on $h \in (12.0, 46.0]$ we verified 160-bit `acb` continuation with $\Delta h = 0.1$ hitting all remaining 8 certified targets to $\le 6.37 \times 10^{-10}$, without running Rouché tubes from $12$ to $46$.
   - **B4**: We did **not** formalize Bohr's 1913 theorem or Carlson's inequality in Lean 4, nor did we check pairs beyond the first 6 non-zero shells of the 21 L1 series or single-disc `twoShell_zero` applicability at large imaginary part $t$.
   - **B7**: We independently recounted $M_L(x)$ up to $10^6$ for **$h = 8, 9, 10$** (exceeding the prompt's required $h = 8$ and $h = 9$), and did **not** re-run the other 15 values of $h \in \{2,\dots,7, 12,\dots,46\}$ up to $10^6$ or compute the explicit numerical Skewes crossover height for $h = 9$.
   - **B8**: We independently recertified **4 of the 18 zeros** ($h = 2, 4, 5, 46$, exceeding the required 3) via Pure-Arb winding and Complex Krawczyk contraction, and ran our $4\times$-finer (`step = 0.0025`) missed-zero scan for **$h = 4$ and $h = 5$ on the height-100 sub-window $t \in [1220, 1320]$**; we did **not** re-scan the entire $1000 < t \le 2000$ strip across all 18 values of $h$ or recertify the remaining 14 zeros of `b8_scan_1000_2000.txt.cert.json`.
3. **Literature / Network**: Per hard rules (`no network`), no external web or bibliographic database searches were performed.
