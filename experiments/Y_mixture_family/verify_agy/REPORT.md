# Independent Cross-Family Verification Report — Night 27 (Piece 1: Track Y & Piece 2: Track L1)

- **Verifier**: Antigravity (`agy`, Google Gemini model family — independent from Claude Code producer)
- **Date**: 2026-12-27
- **Execution discipline**: Strictly sequential, one compute job at a time, pinned with `taskset -c 3 nice -n 19`, zero network access, zero git commits/branches/tags/comments, zero modifications inside either checkout (`git status --short` empty on both `$FM` and `$FO`). All verifier scripts, Lean mutants, and raw logs reside exclusively in `$OUT/`.

---

## Inventory of Verifier Files in `$OUT`

| File | Description |
|---|---|
| `y_rerun_output.txt` | Raw stdout of re-running `fm/experiments/Y_mixture_family/y_mixture.py` with `n2replay/bin/python3 -I` |
| `verify_y.py` | Verifier's independent script for Piece 1 (Arb 50-dps Jacobi-theta/Mellin solver, `mpmath` 60-dps solver + Yukawa-theta $D(k)$, and pure-Python 3D integer-triple $(i \ge j \ge k \ge 0)$ enumerator) |
| `verify_y_output.txt` | Raw output of `verify_y.py` |
| `twoshell_compile.txt` | Raw output (`#print axioms` + `rc=0`) of compiling `fo/lean/Harmonic/TwoShell.lean` via `lc.sh` |
| `TwoShellMutant1_rho.lean` & `TwoShellMutant1_rho_compile.txt` | Mutant 1 (`ρ` instead of `2 * ρ` in `twoShell_zero`) + compiler rejection (`rc=1`) |
| `TwoShellMutant2_no_hwr.lean` & `TwoShellMutant2_no_hwr_compile.txt` | Mutant 2 (dropping `hwr : (l2 - l1) * r ≤ 1` in `twoShell_zero`) + compiler rejection (`rc=1`) |
| `TwoShellMutant3_minus_r.lean` & `TwoShellMutant3_minus_r_compile.txt` | Mutant 3 (`c.re - r` instead of `c.re + r` in `twoShell_zero`; mathematically false) + compiler rejection (`rc=1`) |
| `TwoShellMutant4_half_period.lean` & `TwoShellMutant4_half_period_compile.txt` | Mutant 4 (`π k / (l2 - l1)` instead of `2π k / (l2 - l1)` in `twoShell_zeros_on_beat_lattice`; mathematically false) + compiler rejection (`rc=1`) |
| `l1_rerun.txt` & `out/l1_rows.json` | Raw stdout and JSON dump of re-running `fo/experiments/L1_two_shell_radius/l1.py` with `venv-arb/bin/python3 -I` from `CWD=$OUT` |
| `verify_l1.py` | Verifier's independent script for Piece 2 (`fmpz_poly` exact power-series tables, 50-dps Arb classification of all 315 pairs & global-$n$ bounds on $q$, balance ranges, and Arb certificate of the counterexample to Mutant 3) |
| `verify_l1_output.txt` | Raw output of `verify_l1.py` |

---

# PIECE 1 — Track Y (`$FM`, commit `06a3679`)

## 1. Commands Run (Piece 1)

```bash
# Checkout & preregistration integrity check
git -C $FM rev-parse --short HEAD
git -C $FM status --short
sha256sum $FM/prereg/Y_mixture_family.md

# Task 1(a): Isolated reproduction & diff
taskset -c 3 nice -n 19 $VENV_NUMPY/bin/python3 -I \
  $FM/experiments/Y_mixture_family/y_mixture.py \
  > $OUT/y_rerun_output.txt
diff -u $FM/experiments/Y_mixture_family/y_output.txt \
        $OUT/y_rerun_output.txt

# Task 1(b): Verifier's independent Arb + mpmath + 3D-coordinate script
taskset -c 3 nice -n 19 $VENV_ARB/bin/python3 -I -u \
  $OUT/verify_y.py \
  > $OUT/verify_y_output.txt 2>&1
```

## 2. Verifier's Independent Numbers (Piece 1)

With nearest-neighbour contact distance $d = 1$ and charges $q = \pm 1$:
- NaCl occupies $\mathbb{Z}^3$ with charge product $q_0 q(\mathbf{n}) = (-1)^{n_1+n_2+n_3}$ and $E_{\mathrm{NaCl}}(p) = \frac{1}{2} \sum_{\mathbf{n} \in \mathbb{Z}^3 \setminus \{\mathbf{0}\}} (-1)^{n_1+n_2+n_3} |\mathbf{n}|^{-p}$.
- CsCl has simple-cubic sublattice spacing $a = 2/\sqrt{3}$, i.e., doubled integer BCC coordinates $\mathbf{m} \in \mathbb{Z}^3 \setminus \{\mathbf{0}\}$ with $m_1 \equiv m_2 \equiv m_3 \pmod 2$, distance $|\mathbf{m}|/\sqrt{3}$, and $q_0 q(\mathbf{m}) = +1$ (even) or $-1$ (odd).

Using Jacobi theta functions $\theta_2, \theta_3, \theta_4$ and Poisson summation split at $t = 1$:
$$E_{\mathrm{NaCl}}(p) = \frac{\pi^{p/2}}{2\,\Gamma(p/2)} \left[ -\frac{2}{p} + \int_1^\infty \left( t^{p/2 - 1} (\theta_4(t)^3 - 1) + t^{(1-p)/2} \theta_2(t)^3 \right) dt \right],$$
$$E_{\mathrm{CsCl}}(p) = \frac{(3\pi/4)^{p/2}}{2\,\Gamma(p/2)} \left[ -\frac{2}{p} + \int_1^\infty \left( t^{p/2 - 1} (\theta_3(t)^3 - 1 - \theta_2(t)^3) + t^{(1-p)/2} (\theta_3(t)^3 - \theta_4(t)^3) \right) dt \right].$$

### Control at $p = 1$ (Madelung constants via analytic continuation)
- $-2 E_{\mathrm{NaCl}}(1) = [1.747564594633182190636212035544397403485161436625 \pm 3.44 \times 10^{-49}]$
- $-2 E_{\mathrm{CsCl}}(1) = [1.76267477307098839793567332063864429117052861959 \pm 3.75 \times 10^{-48}]$
- $D(k=0) = D_1 = [0.00755508921890310364973064254712344384268359148 \pm 2.82 \times 10^{-48}]$

### Independent Recomputation of $D_p = E_{\mathrm{NaCl}}(p) - E_{\mathrm{CsCl}}(p)$

**Focused required values ($p = 4, 6, 9$):**
- **$p = 4$**:
  - $E_{\mathrm{NaCl}}(4) = [-1.931581903598292743211551876068147602385883401 \pm 5.46 \times 10^{-46}]$
  - $E_{\mathrm{CsCl}}(4) = [-2.019933094530814947945237333160848667051860631 \pm 6.23 \times 10^{-46}]$
  - **$D_4(\infty)$ [Arb certified]**: `[0.08835119093252220473368545709270106466597723 +/- 1.17e-45]`
  - **$D_4$ [3D explicit integer enumeration, $R = 200$ / $R = 400$]**: `0.0883517758` / `0.0883512708`
  - Comparison with producer: producer's $R = 400$ direct sum `0.08835127` matches our $R = 400$ 3D enumeration `0.0883512708` (spherical truncation tail at $R = 400$ is $+7.99 \times 10^{-8}$); producer's Yukawa integral `0.08835118 +- 1.0e-05` differs from $D_4(\infty)$ by $-1.09 \times 10^{-8}$ (because replacing $D(k)$ on $[0, 0.2]$ by its right-endpoint value $D(0.2) = 0.00752876 < D(0) = 0.00755509$ underestimates the $[0, 0.2]$ piece by $1.09 \times 10^{-8}$, well inside the $\pm 1.0 \times 10^{-5}$ error bar).
- **$p = 6$**:
  - $E_{\mathrm{NaCl}}(6) = [-2.3942218569457110137204649100963639646017881 \pm 9.64 \times 10^{-44}]$
  - $E_{\mathrm{CsCl}}(6) = [-2.5822722567657929798407298738696470521386515 \pm 5.82 \times 10^{-44}]$
  - **$D_6(\infty)$ [Arb certified]**: `[0.188050399820081966120264963773283087536863 +/- 5.55e-43]`
  - **$D_6$ [3D explicit integer enumeration, $R = 400$]**: `0.1880503998` (`|R=400 - inf| = 4.414e-13`)
  - Comparison with producer: `0.1880503998` (both columns) — exact match to all 10 printed decimals.
- **$p = 9$**:
  - $E_{\mathrm{NaCl}}(9) = [-2.7623318189826952858584529738036299709891 \pm 8.88 \times 10^{-41}]$
  - $E_{\mathrm{CsCl}}(9) = [-3.1308823374885452454563861248323171448045 \pm 7.37 \times 10^{-41}]$
  - **$D_9(\infty)$ [Arb certified]**: `[0.368550518505849959597933151028687173815 +/- 4.17e-40]`
  - **$D_9$ [3D explicit integer enumeration, $R = 400$]**: `0.3685505185` (`|R=400 - inf| = 6.417e-14`)
  - Comparison with producer: `0.3685505185` (both columns) — exact match to all 10 printed decimals.

**Full table across all $p$ reported in `RESULT.md`:**

| $p$ | Verifier Certified $D_p(\infty)$ (20 sig. digits, Arb = `mpmath`) | Verifier 3D Enum ($R = 400$) | Producer Direct ($R = 400$) | Producer Integral |
|---:|---:|---:|---:|---:|
| 3.5 | `0.068493427441993657438` | `0.0684950253` | `0.06849503` | `0.06849336 +- 4.1e-05` |
| 4 | `0.088351190932522204734` | `0.0883512708` | `0.08835127` | `0.08835118 +- 1.0e-05` |
| 5 | `0.13465403590331446462` | `0.1346540361` | `0.13465404` | `0.13465404 +- 5.1e-07` |
| 6 | `0.18805039982008196612` | `0.1880503998` | `0.1880503998` | `0.1880503998 +- 2.0e-08` |
| 9 | `0.36855051850584995960` | `0.3685505185` | `0.3685505185` | `0.3685505185 +- 4.8e-13` |
| 12 | `0.54172845886236060634` | `0.5417284589` | `0.5417284589` | `0.5417284589 +- 3.9e-18` |
| 24 | `0.90638378440756694162` | `0.9063837844` | `0.90638378` | `0.90638378 +- 2.5e-41` |
| 60 | `0.99946425931640821128` | `0.9994642593` | `0.999464` | — |

**Exact infinite-lattice Yukawa $D(k)$ values (60-dps Ewald/theta):**
`D(0.2) = 0.00752875760736175`, `D(0.5) = 0.00739229605087604`, `D(1) = 0.00692835963747821`, `D(2) = 0.00538608959793598`, `e^2 D(2) = 0.039798118193`, `e^8 D(8) = 0.374607095401`, `e^20 D(20) = 0.883314119391`, `e^40 D(40) = 0.994664117285` (every printed digit in `y_output.txt` matches infinite-lattice exact values).

## 3. Findings (Piece 1)

1. **[CONFIRMED | Severity: Info] Task 1(a) — Exact deterministic reproduction & preregistration hash.**
   `y_mixture.py` exited with code `0` (`failed controls: []`) and `diff -u y_output.txt y_rerun_output.txt` was completely empty (0 bytes difference). `sha256sum prereg/Y_mixture_family.md` matches `PREREG.sha256` (`04c5d7f5...83437`) frozen in commit `ed48950`.
2. **[CONFIRMED | Severity: Info] Task 1(b) — Independent recomputation of $D_p$ for $p = 6, 9, 4$ (and all table entries).**
   Three independent non-`rep3` methods (Arb 50-dps Jacobi-theta/Mellin, `mpmath` 60-dps quadrature, and pure-Python 3D integer-triple enumeration) confirm the producer's crystal geometry, contact-distance normalisation, $1/2$ per-ion prefactor, and numerical values across the entire table.
3. **[REFUTED (overstated without integrability condition) | Severity: Medium] Task 1(c) — `"Members: any positive mixture of screening lengths"` violates absolute convergence for infinite mixtures accumulating near $k = 0$.**
   In $\mathbb{R}^3$, $\sum_{\mathbf{r} \in L \setminus \{\mathbf{0}\}} \frac{e^{-k |\mathbf{r}|}}{|\mathbf{r}|} \asymp k^{-2}$ as $k \to 0^+$ and $\asymp e^{-k}$ as $k \to \infty$. Hence by Tonelli's theorem, for a positive Borel measure $\mu$ on $(0, \infty)$,
   $$\sum_{\mathbf{r} \in L \setminus \{\mathbf{0}\}} \phi(|\mathbf{r}|) < \infty \iff \int_{(0, 1]} k^{-2} \, d\mu(k) + \int_{(1, \infty)} e^{-k} \, d\mu(k) < \infty.$$
   A continuous or countable positive probability mixture of arbitrarily large screening lengths ($\lambda = 1/k \to \infty$), such as $d\mu(k) = dk$ on $(0, 1)$ ($\phi(r) = (1 - e^{-r})/r^2$) or $\mu = \sum_{m=1}^\infty 2^{-m} \delta_{2^{-m}}$, is a genuine positive mixture of screening lengths with $r \phi(r)$ completely monotone, yet its 3D lattice sums **diverge absolutely** ($\sum |\mathbf{r}|^{-2} = \infty$). `"Members"` must say *"any **finite** positive mixture of screening lengths (or any positive mixture with $\int_{(0,1]} k^{-2} d\mu(k) + \int_{(1,\infty)} e^{-k} d\mu(k) < \infty$)"*. Also:
   - In `exp(-k r)/r^p, p >= 1`, the screening parameter must be constrained to **$\kappa > 0$** (and not reuse the dummy integration variable `k`; for $\kappa = 0$ and $1 \le p \le 3$, absolute convergence fails).
   - For strict positivity $\int_{(0,\infty)} D(k) d\mu(k) > 0$, $\mu$ must be **non-zero** ($\mu((0, \infty)) > 0$; in measure theory a "positive measure" $\mu \ge 0$ includes $\mu \equiv 0$).
4. **[REFUTED (imprecise invocation) | Severity: Minor-Medium] Task 1(c) — Tonelli vs. Tonelli + Fubini, and Bernstein's theorem at $k = 0$.**
   - **Tonelli vs. Fubini**: Tonelli's theorem applies *only* to non-negative functions, whereas the ionic lattice sum $\frac{1}{2} \sum_{\mathbf{r} \neq \mathbf{0}} q_0 q(\mathbf{r}) \frac{e^{-k|\mathbf{r}|}}{|\mathbf{r}|}$ has alternating signs $q_0 q(\mathbf{r}) = \pm 1$. Rigorously, one first observes that $\phi(1) = \int_{(0,\infty)} e^{-k} d\mu(k) < \infty$ implies $\mu((0, N]) \le e^N \phi(1) < \infty$ for all $N$, so any Borel measure $\mu$ with finite lattice sums is automatically $\sigma$-finite; next one applies **Tonelli's theorem** to the unsigned modulus $\frac{e^{-k|\mathbf{r}|}}{|\mathbf{r}|} \ge 0$ (as hinted by `"all terms of the absolute sums are positive"`) to prove joint $L^1(\text{count} \times \mu)$ integrability; and finally one applies **Fubini's theorem** to interchange sum and integral for the signed series (or equivalently splits into the non-negative like-charge and opposite-charge sublattices, applies Tonelli to each, and subtracts the two finite integrals).
   - **Bernstein equivalence at $k = 0$**: The parenthetical `"mu a positive measure on k > 0 (equivalently, r phi(r) completely monotone)"` is inaccurate as a standalone equivalence: by Bernstein's theorem, $r \phi(r)$ is completely monotone on $(0, \infty)$ iff $r \phi(r) = \int_{[0, \infty)} e^{-kr} d\mu(k)$ for a positive Borel measure on **$[0, \infty)$** (which allows a Coulomb atom $c \delta_0$ at $k = 0$, i.e. $\phi(r) = c/r$). Support on $k > 0$ corresponds to $r \phi(r)$ completely monotone *with $\lim_{r \to \infty} r \phi(r) = 0$* (though once combined with the subsequent 3D absolute-convergence hypothesis $\sum_{\mathbf{r} \neq \mathbf{0}} \phi(|\mathbf{r}|) < \infty$, any atom at $k = 0$ is automatically excluded because $\sum |\mathbf{r}|^{-1} = \infty$).
5. **[CONFIRMED | Severity: Info] Task 1(c) — $p > 3$ is the exact threshold for the absolute-convergence proof.**
   For $\phi(r) = r^{-p}$ ($d\mu(k) = \frac{k^{p-2}}{\Gamma(p-1)} dk$), $\sum_{\mathbf{r} \neq \mathbf{0}} |\mathbf{r}|^{-p} < \infty \iff \int_0^1 k^{-2} k^{p-2} dk < \infty \iff p > 3$. For $1 < p \le 3$, $\int_0^\infty D(k) \frac{k^{p-2}}{\Gamma(p-1)} dk > 0$ still converges and equals the analytic-continuation / Ewald-screened energy difference, as `RESULT.md` correctly notes in `Limits`, while Tonelli/Fubini on the unscreened real-space sum does not apply.
6. **[REFUTED | Severity: Minor] Task 1(d) — Number-by-number check of `RESULT.md` against `y_output.txt` reveals one counting error in Control C2.**
   Every single floating-point number in the Y1 table, Y2 table, producer estimates, 28-cell main table, and controls C1/C2/C5 in `RESULT.md` matches `y_output.txt` (with accurate rounding). **Exception**: line 36 writes `"C2 the twelve published bounds of the certificate"`. Article 4 Section 3 publishes **3** interval bounds (`[0,2]`, `[2,8]`, `[8, inf)`), and `y_mixture.py` evaluates **13** pointwise inequalities (`5 + 4 + 4`) across **11** distinct $k$-values (`0.2, 0.5, 1, 1.5, 2, 3, 5, 8, 12, 20, 40`), printing **8** values in `y_output.txt` — none of these counts is 12.
7. **[REFUTED | Severity: Medium] Governance / `fm/AGENTS.md` Rule 2 — Proposed tiers (`B` for table, `L` for one-line argument) are misassigned.**
   Line 51 proposes `"B proposed for the table; L proposed for the one-line argument"`. Under `fm/AGENTS.md` Rule 2:
   - `[B]` requires *"certified (Arb ball arithmetic or rigorous intervals)"*, whereas `y_mixture.py` uses unrounded `numpy` float64 with unbounded truncation/quadrature tails (indeed `RESULT.md` line 39 explicitly says *"Floating point, not a certificate"*). The producer's table is tier **`[X]`** (though our independent `verify_y.py` now supplies a genuine `[B]` Arb certificate for $D_p(\infty)$).
   - `[L]` means *"cited literature"*, whereas `RESULT.md` line 47 explicitly states *"Literature not searched for this statement"*. An uncited elementary proof is tier **`[C]`** (hand proof), and the physics inequality inherits the tier of Article 4 Section 3's certificate.
8. **[CONFIRMED | Severity: Info] Task 1(e) — Sentence on the experiment of `[S]` is supported; prior-art assessment.**
   - **Support for `[S]` sentence**: Given the explicit preceding exclusions (*"Outside the family: hard cores, brush repulsion (the model of [S] has one), unequal charges, non-pairwise terms, finite temperature"*), the hedged statement *"For the experiment of [S] this says only that changing the screening law, within pairwise potentials of this class, cannot by itself put NaCl below CsCl at equal contact"* accurately summarizes what the $T=0$, equal-and-opposite charge ($V_{ij}(r) = q_i q_j \phi(r)$, $q_+ = -q_-$), equal-contact theorem does and does not imply about Sbalbi *et al.* `[S]`.
   - **Prior-art likelihood (no invented references)**: Both ingredients are classical and standard, so the statement is very likely known or considered folklore even if we cannot confirm a specific citation without a literature search: (i) 3D ionic cubic lattice sums for inverse powers $q_i q_j r^{-p}$ and NaCl vs. CsCl stability comparisons go back to Madelung (1918), Born & Landé (1918), Hund (1925), Lennard-Jones & Ingham (1925), and the modern Glasser–Zucker / Borwein *et al.* (*Lattice Sums Then and Now*, 2013) literature; (ii) for screened Coulomb $e^{-\kappa r}/r$ at equal contact and 1:1 charge ratio, Hynninen (2005, PhD thesis §8.4) and Leunissen *et al.* (2005, *Nature* 437, 235) already stated that CsCl lies below NaCl at all $\kappa \sigma$ (as documented in `article4`); and (iii) lifting pairwise lattice-energy inequalities from exponential/Gaussian kernels to their positive Laplace/Bernstein measure cone via Fubini/Tonelli is standard (e.g., Cohn & Kumar 2007 for completely monotone functions of $r^2$; note that since $e^{-k\sqrt{u}}/\sqrt{u} = \pi^{-1/2}\int_0^\infty t^{-1/2} e^{-k^2/(4t)} e^{-tu} dt$, every potential with $r\phi(r)$ completely monotone also has $\phi(\sqrt{u})$ completely monotone in $u = r^2$). `RESULT.md` makes no novelty claim (*"Nothing is called new"*).

## 4. What Was NOT Checked (Piece 1)

1. We did **not** re-run or audit the upstream Yukawa certificate code of Article 4, Section 3 (`experiments/W_valency_followup/w1_certificate*.py`) certifying $D(k) > 0$ for all $k \ge 0$; we only verified $D(k)$ independently at 13 discrete values $k \in [0, 40]$. Positivity for the Track Y family is conditional on that upstream certificate.
2. We did **not** check conditionally convergent lattice sums for $1 < p \le 3$, non-lattice competitors, unequal charges, finite-temperature free energies, or the SI polymer-brush calculations of Sections 4–8 of `isotropic_baseline_valency.tex`, nor did we consult external databases/web sources (prohibited by rules).

VERDICT PIECE 1: ACCEPT WITH CORRECTIONS

---

# PIECE 2 — Track L1 (`$FO`, commit `88647bc`)

## 1. Commands Run (Piece 2)

```bash
# Checkout & preregistration tag integrity check
git -C $FO rev-parse --short HEAD
git -C $FO status --short
git -C $FO diff prereg/L1 -- experiments/L1_two_shell_radius/PREREG.md

# Task 2(a): Compile Harmonic/TwoShell.lean (single Lean process, ~7 GB RAM, taskset -c 3 nice -n 19)
taskset -c 3 nice -n 19 bash $WORK/lc.sh \
  $FO/lean Harmonic/TwoShell.lean \
  $OUT/twoshell_compile.txt

# Task 2(c): Compile four Lean mutants strictly sequentially inside $OUT
OUT=$OUT
for m in TwoShellMutant1_rho TwoShellMutant2_no_hwr TwoShellMutant3_minus_r TwoShellMutant4_half_period; do
  bash $WORK/lc.sh "$OUT" "${m}.lean" "$OUT/${m}_compile.txt"
done

# Task 2(d): Re-run l1.py from CWD=$OUT (so out/l1_rows.json is written ONLY inside night27/out/out/) and diff
mkdir -p $OUT/out
cd $OUT && \
  taskset -c 3 nice -n 19 $VENV_ARB/bin/python3 -I \
  $FO/experiments/L1_two_shell_radius/l1.py \
  > $OUT/l1_rerun.txt
diff -u $FO/experiments/L1_two_shell_radius/out/l1.txt \
        $OUT/l1_rerun.txt
diff -u $FO/experiments/L1_two_shell_radius/out/l1_rows.json \
        $OUT/out/l1_rows.json

# Task 2(d) & 2(c): Verifier's independent fmpz_poly + 50-dps Arb script verify_l1.py
taskset -c 3 nice -n 19 $VENV_ARB/bin/python3 -I \
  $OUT/verify_l1.py \
  > $OUT/verify_l1_output.txt
```

## 2. Verifier's Independent Numbers & Compilation Results (Piece 2)

### Task 2(a): Lean Compilation & `#print axioms` (`twoshell_compile.txt`)
Exit code `rc=0`, zero warnings, zero `sorry`:
```text
'Harmonic.TwoShell.balance_near_exponent' depends on axioms: [propext, Classical.choice, Quot.sound]
'Harmonic.TwoShell.twoShell_factor' depends on axioms: [propext, Classical.choice, Quot.sound]
'Harmonic.TwoShell.twoShell_beat' depends on axioms: [propext, Classical.choice, Quot.sound]
'Harmonic.TwoShell.twoShell_norm_lower' depends on axioms: [propext, Classical.choice, Quot.sound]
'Harmonic.TwoShell.twoShell_zero' depends on axioms: [propext, Classical.choice, Quot.sound]
'Harmonic.TwoShell.twoShell_zeros_on_beat_lattice' depends on axioms: [propext, Classical.choice, Quot.sound]
rc=0
```

### Task 2(c): Four Lean Mutants — Compilation Outcomes & Mathematical Truth / Counterexamples

| Mutant File | Mutation Applied | Compiles with Same Proof? | Mutant Statement Mathematically True? | Analysis / Explicit Numerical Counterexample |
|---|---|---|---|---|
| `TwoShellMutant1_rho.lean` | Replace `2 * ρ` by `ρ` in `hdom` of `twoShell_zero` | **NO (`rc=1`)**: type mismatch (`hdom` has `ρ < ...`, expected `2 * ρ < ...`) | **TRUE** | Because $P(z)$ is entire with $P(c) = 0$ and $\|f(z) - P(z)\| \le \rho < \|P(z)\|$ on $\|z - c\| = r$, **Rouché's theorem** (shrunk to $\|z - c\| = r - \varepsilon$ by continuity on `closedBall c r`) implies $f$ and $P$ have the same number of zeros ($\ge 1$) in `ball c r` even with `1 * ρ`. `TwoShell.lean` needs `2 * ρ` only because it routes through the non-holomorphic-approximation minimum-modulus lemma `exists_zero_of_approx_on_sphere` (where `δ` in place of `2 * δ` *is* false for general $g$, e.g. $f \equiv 1$, $g(0)=0$, $g\big|_{S^1} = 3/2$, $\delta = 1$). |
| `TwoShellMutant2_no_hwr.lean` | Drop `(hwr : (l2 - l1) * r ≤ 1)` from `twoShell_zero` | **NO (`rc=1`)**: unknown identifier `hwr` (and `twoShell_norm_lower` requires `(l2 - l1) * r ≤ 1`) | **TRUE** | `hwr` is actually **redundant** in `twoShell_zero` and `twoShell_zeros_on_beat_lattice`: evaluating `hR` at $z = c \in \overline{B(c, r)}$ (`r > 0`) gives $0 \le \|f(c) - P(c)\| \le \rho$, so $2\rho \ge 0$; since $l_2 - l_1 > 0$, $r > 0$, $\|a\| \ge 0$, and $\exp(\dots) > 0$, the strict inequality `hdom` ($0 \le 2\rho < \|a\|\exp(\dots)(l_2-l_1)r(1-(l_2-l_1)r)$) already forces $(l_2 - l_1) r < 1$. |
| `TwoShellMutant3_minus_r.lean` | Replace `c.re + r` by `c.re - r` in `hdom` of `twoShell_zero` (all names & proof character-identical) | **NO (`rc=1`)**: type mismatch against `twoShell_norm_lower` | **FALSE** | **Arb-certified counterexample**: Take $a = 1, b = -1, l_1 = 100, l_2 = 101$ ($0 \le l_1 < l_2$), $c = 0$ ($P(z) = e^{-100z} - e^{-101z}$, $P(0) = 0$), $r = 0.1$ ($(l_2-l_1)r = 0.1 \le 1$). Set $z_0 = -0.1$ ($P(z_0) = e^{10} - e^{10.1} \neq 0$, $\alpha = P'(z_0)/P(z_0) \approx -109.5083$) and define the entire function $f(z) = P(z_0) e^{\alpha(z - z_0)}$. Certified via 10,000 Arb interval boxes on $\|z\| = 0.1$ + Maximum Modulus Principle: $\sup_{\|z\| \le 0.1} \|f(z) - P(z)\| \le 187.6171 \le \rho := 200$, and $2\rho = 400 < 0.09 e^{10} \approx 1982.3819$ (mutant `hdom` holds), yet $f(z) \neq 0$ **for every $z \in \mathbb{C}$**. |
| `TwoShellMutant4_half_period.lean` | Replace `2 * Real.pi * k / (l2 - l1)` by `Real.pi * k / (l2 - l1)` in `twoShell_zeros_on_beat_lattice` (proof character-identical) | **NO (`rc=1`)**: type mismatch in conclusion | **FALSE** | **Counterexample**: Take $a = 1, b = -1, l_1 = 0, l_2 = 1, c = 0, r = 1/2, \rho = 0, f(z) = P(z) = 1 - e^{-z}$, and $k = 1$. Every hypothesis holds ($2\rho = 0 < 1/4$), the mutated disc center is $\pi i$, and every zero of $f$ is at $2\pi m i$ ($m \in \mathbb{Z}$), at distance $\|(2m - 1)\pi\| \ge \pi > 1/2$ from $\pi i$, so `ball (π * I) (1/2)` contains no zero of $f$. |

### Task 2(d): Independent Recomputation of All 315 Pairs & the 8 In-Domain $q$ Values (`verify_l1.py`)

Using `flint.fmpz_poly` exact integer polynomials ($\theta_3(x)^3$ for $r_3(n)$ and direct infinite-product truncation $q \prod_{m=1}^{1999} (1 - q^m)^{24}$ for Ramanujan $\tau(n)$, avoiding Jacobi's triangular-number identity used in `l1.py`) and 50-digit `flint.arb` ball arithmetic:
- **Classification across all 21 objects $\times$ 15 pairs = 315 pairs**:
  - Strictly out of domain ($\sigma_0 \le \sigma_{\mathrm{abs}}$): **307 pairs** (all certified with strict Arb margins: $\sigma_0 \le 1.0000 < 1.5$ for out-of-domain rock-salt/simple-cubic pairs; $\sigma_0 \in [10.966579, 11.007846] < 12$ for Leech; $\sigma_0 \in [7.2671938, 11.991168] < 12$ across all 270 Niemeier pairs).
  - Strictly in domain ($\sigma_0 > \sigma_{\mathrm{abs}}$): **8 pairs** (4 pairs in charged rock-salt `sel gemme charge` and the identical-modulus 4 pairs in `cubique simple`), **all 8 excluded with $8q \ge 34.227 > 1$**:

| Series | Shell Pair $(n_1, n_2)$ | $(|a(n_1)|, |a(n_2)|)$ | Exact $\sigma_0 = \frac{\log|a(n_2)/a(n_1)|}{\log(n_2/n_1)}$ (Arb 12d) | Certified $q = \frac{|a(1)| \cdot 1^{-\sigma_0}}{|a(n_1)| n_1^{-\sigma_0}}$ (Arb 15d, rad $< 5 \times 10^{-46}$) | Maximising shell $n$ (verified over **all** $n \ge 1$) | Producer `l1.txt` ($\sigma_0$, $q$, $n$) |
|---|---|---|---|---|---|---|
| `sel gemme charge` & $(3, 5)$ | $(8, 24)$ | `2.15066010309` | `7.96502072643802` | $n = 1$ | `2.1507`, `7.9650`, `1` |
| `sel gemme charge` & $(3, 6)$ | $(8, 24)$ | `1.58496250072` | `4.27839187101834` | $n = 1$ | `1.5850`, `4.2784`, `1` |
| `sel gemme charge` & $(4, 5)$ | $(6, 24)$ | `6.21256743901` | `5499.69111523811` | $n = 1$ | `6.2126`, `5499.6911`, `1` |
| `sel gemme charge` & $(4, 6)$ | $(6, 24)$ | `3.41902258270` | `114.408082416347` | $n = 1$ | `3.4190`, `114.4081`, `1` |
| `cubique simple` | $(3, 5)$ | $(8, 24)$ | `2.15066010309` | `7.96502072643802` | $n = 1$ | `2.1507`, `7.9650`, `1` |
| `cubique simple` | $(3, 6)$ | $(8, 24)$ | `1.58496250072` | `4.27839187101834` | $n = 1$ | `1.5850`, `4.2784`, `1` |
| `cubique simple` | $(4, 5)$ | $(6, 24)$ | `6.21256743901` | `5499.69111523811` | $n = 1$ | `6.2126`, `5499.6911`, `1` |
| `cubique simple` | $(4, 6)$ | $(6, 24)$ | `3.41902258270` | `114.408082416347` | $n = 1$ | `3.4190`, `114.4081`, `1` |

*(Note: Using the elementary bound $r_3(n) \le 9n$ for $n > 2000$, `verify_l1.py` also certifies $9 \cdot 2001^{1-\sigma_0} / (|a(n_1)| n_1^{-\sigma_0}) < q$ for all 8 pairs, proving $n = 1$ is the global maximizer over **all** $n \in \mathbb{N} \setminus \{n_1, n_2\}$, not merely $n \le 2000$.)*

## 3. Findings (Piece 2)

1. **[CONFIRMED | Severity: Info] Task 2(a) — Clean Lean 4 kernel compilation and standard axioms.**
   `Harmonic/TwoShell.lean` compiled with `rc=0` and `#print axioms` confirmed every one of the 6 theorems depends solely on `[propext, Classical.choice, Quot.sound]`.
2. **[CONFIRMED | Severity: Info] Task 2(b) — Statement adequacy of all 6 theorems in `Harmonic/TwoShell.lean`.**
   - Every theorem is non-vacuous and matches its file-header docstring (`T1` in `l1.py` exhibits an explicit 50-term Dirichlet polynomial satisfying `twoShell_zeros_on_beat_lattice` with `Q = 0.0079 < 1`).
   - Because $(l_2 - l_1) r \le 1 < \pi$, the open discs `ball (c + 2πik/(l2 - l1)) r` ($k \in \mathbb{Z}$) in `twoShell_zeros_on_beat_lattice` are automatically pairwise disjoint, so the theorem genuinely establishes infinitely many distinct zeros along the beat lattice.
   - Structural observation from our audit: `(hwr : (l2 - l1) * r ≤ 1)` is essential for the proof of `twoShell_norm_lower` (via `Complex.norm_exp_sub_one_sub_id_le`), whereas in `twoShell_zero` and `twoShell_zeros_on_beat_lattice` it is redundant (implied by `hr`, `hl`, `hR` at $c$, and `hdom`), and the factor `2` in `2 * ρ` is an artifact of using minimum modulus rather than Rouché's theorem. Neither weakens soundness (both only make the sufficient condition slightly more conservative).
3. **[CONFIRMED | Severity: Info] Task 2(c) — All 4 mutants rejected by Lean (`rc=1`); 2 mathematically true, 2 mathematically false with explicit counterexamples.**
   See Section 2 table above and raw files `TwoShellMutant{1..4}*` in `$OUT/`.
4. **[CONFIRMED | Severity: Info] Task 2(d) — Exact reproduction of `l1.py` and independent Arb recomputation.**
   Re-running `l1.py` with `venv-arb/bin/python3 -I` exited with code `0` and produced empty diffs against both `out/l1.txt` and `out/l1_rows.json`. `PREREG.md` is byte-identical to git tag `prereg/L1`, and the conserved crash logs `l1_run1_failed.err` / `l1_run2_failed.err` match `ADDENDUM_1.md` and `ADDENDUM_2.md`. Note: `l1.py` line 130 writes `"out/l1_rows.json"` relative to `CWD`; we ran it from `night27/out` to avoid touching the `fo` checkout.
5. **[CONFIRMED | Severity: Info] Task 2(e) — Both the Bohr vertical-line supremum inequality and `"8q >= 1 rigorously excludes the hypothesis"` are mathematically sound for Theorem 1 (`twoShell_zeros_on_beat_lattice`).**
   - **Vertical-line supremum**: Let $g(s) = f(s) - P(s) = \sum_{n \neq n_1, n_2} a(n) n^{-s}$ converge absolutely on $\operatorname{Re}(s) = \sigma_0$ (which holds for all 8 in-domain pairs since $\sigma_0 > 3/2$). Because the frequencies $\log n$ ($n \ge 1$) are strictly increasing (hence pairwise distinct) and the series converges uniformly on $\operatorname{Re}(s) = \sigma_0$, term-by-term integration on $[-T, T]$ and Dominated Convergence as $T \to \infty$ give the Bohr coefficient formula
     $$a(m) m^{-\sigma_0} = \lim_{T \to \infty} \frac{1}{2T} \int_{-T}^T g(\sigma_0 + i t) m^{i t} \, dt \implies |a(m)| m^{-\sigma_0} \le \sup_{t \in \mathbb{R}} |g(\sigma_0 + i t)| \qquad \forall m \notin \{n_1, n_2\}.$$
   - **Exclusion from $8q \ge 1$**: Every zero $c$ of $P(s) = a(n_1) n_1^{-s} + a(n_2) n_2^{-s}$ satisfies $\operatorname{Re}(c) = \sigma_0$. For any $r > 0$, the vertical line $\operatorname{Re}(z) = \sigma_0$ lies strictly inside the half-plane $\operatorname{Re}(z) \ge \sigma_0 - r$, so `hR` of `twoShell_zeros_on_beat_lattice` implies $\rho \ge \sup_{t \in \mathbb{R}} |f(\sigma_0 + i t) - P(\sigma_0 + i t)| \ge \max_{n \le 2000, n \neq n_1, n_2} |a(n)| n^{-\sigma_0} = q \, |a(n_1)| e^{-l_1 \sigma_0}$. Meanwhile, since $l_1 = \log n_1 \ge 0$, $r > 0$, and $u(1 - u) \le 1/4$ for all $u = (l_2 - l_1) r \in \mathbb{R}$, the RHS of `hdom` is at most $\frac{1}{4} |a(n_1)| e^{-l_1 \sigma_0}$. Thus `hdom` ($2\rho < \text{RHS}$) forces $2 q < 1/4$, i.e., $8q < 1$. Hence $8q \ge 1$ rigorously excludes the half-plane hypothesis of `twoShell_zeros_on_beat_lattice` for all $r > 0$ and all $\rho$. *(Clarification: this excludes the uniform half-plane hypothesis of `twoShell_zeros_on_beat_lattice`, which is indeed Theorem 1 tested in `PREREG.md` and `RESULT.md`; it would not by itself exclude `twoShell_zero` on one isolated local disc without ruling out local destructive interference among multiple remainder shells.)*
6. **[REFUTED (incomplete prose transcription) | Severity: Minor-Medium] Task 2(f) — Prose statement of `twoShell_zeros_on_beat_lattice` in `RESULT.md` lines 8–10 omits essential hypotheses `0 ≤ l₁ < l₂` and `0 < r`.**
   Without `0 ≤ l₁`, the stated inequality in `RESULT.md` lines 8–10 is **false**: for $l_1 = -100 < l_2 = -99$, $c = 0$, $r = 0.1$, $P(z) = e^{100z} - e^{99z}$ is mapped to our Mutant 3 counterexample under $z \mapsto -z$, allowing a zero-free entire function $f$ within $\rho = 200$ while $2\rho = 400 < 0.09 e^{10} \approx 1982.38$. `RESULT.md` lines 8–10 should state $0 \le l_1 < l_2$ and $0 < r$ (with $(l_2 - l_1) r \le 1$).
7. **[REFUTED (permuted ordering) | Severity: Minor] Task 2(f) — Pair list vs. $q$-value list ordering mismatch in `RESULT.md` lines 24–25.**
   `RESULT.md` lines 24–25 states: *"Les 8 paires du domaine sont les couches (3,5), (3,6), (4,5), (4,6) du sel gemme chargé et du cubique simple ; le rapport q y vaut 4,28 ; 7,97 ; 114,4 ; 5 500"*. In the pair order `(3,5), (3,6), (4,5), (4,6)`, the values of $q$ are **`7,97 ; 4,28 ; 5 500 ; 114,4`** (the text sorted $q$ into ascending order `4,28 ; 7,97 ; 114,4 ; 5 500`, which corresponds to `(3,6), (3,5), (4,6), (4,5)`, without saying *"rangés par ordre croissant"*). All other numbers in `RESULT.md` (307/8/0 counts, Leech `[10,9666 ; 11,0078]`, Niemeier `[7,2672 ; 11,9912]`, controls `T1`–`T5`) match `out/l1.txt` and `out/l1_balance_ranges.txt` exactly.
8. **[REFUTED (script vs. tier rule mismatch, resolved by verifier's Arb run) | Severity: Minor-Medium] Governance / `fo/AGENTS.md` Tier B definition.**
   `RESULT.md` line 60 proposes Tier `B` for the numerical table, whereas `fo/AGENTS.md` defines Tier `B` as *"arithmétique exacte ou par boules (Arb)"* and `l1.py` evaluates `s0` and `q` in unrounded IEEE-754 `float64` (`math.log`, `math.exp`). Our independent `verify_l1.py` has now certified all 315 pair classifications, all 8 $q$ values, and all balance-height ranges in 50-digit `Arb` ball arithmetic.

## 4. What Was NOT Checked (Piece 2)

1. We did **not** recompile the prebuilt dependency `$OLEAN/FrustratedOptimality/LeechZeroExist.olean` from source (we inspected `fo/lean/FrustratedOptimality/LeechZeroExist.lean` directly and confirmed via Lean's kernel `#print axioms` on `TwoShell.lean` that no non-standard axioms or `sorryAx` enter through the import).
2. We did **not** test shell pairs beyond the first 6 non-zero shells of the 21 series, nor did we analyse whether any of the 11 out-of-domain pairs of alternating charged rock-salt (`sel gemme charge`) could satisfy `twoShell_zeros_on_beat_lattice` via analytic continuation of $f(s)$ to $\operatorname{Re}(s) \ge \sigma_0 - r$ (note that not only uncharged simple cubic at $s = 3/2$, as noted in `RESULT.md`, but also Leech and all 18 Niemeier series have a simple pole at $s = 12$ inside $\operatorname{Re}(z) \ge \sigma_0 - r$, which falsifies half-plane differentiability for 296 of the 307 out-of-domain pairs).
3. We did **not** inspect `lean/Harmonic/TwoLayer.lean`, `LeechM4`, or `Harmonic/RelativeDensity`, and performed no external literature search (prohibited by rules).

VERDICT PIECE 2: ACCEPT WITH CORRECTIONS
