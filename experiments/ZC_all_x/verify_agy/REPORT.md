# Independent Cross-Model Verification Report — Track ZC (`fm`), Track L3 (`fo`), `ADDENDUM_3.md` & `b4_exact.py`

- **Verifier**: Antigravity (`agy`, Google Gemini model family — independent of the Claude Code producer)
- **Date**: 2026-12-27
- **Checkouts Audited (Read-Only, Untouched)**:
  - **Part A (`fm`)**: `$FM` at commit `120eda8` (prereg tag `prereg/ZC` at `1961156`; `sha256sum -c experiments/ZC_all_x/PREREG.sha256` = `OK`; `git diff prereg/ZC -- prereg/ZC_all_x.md` empty; `git status --short` empty before and after)
  - **Part B & Addendum (`fo`)**: `$FO` at commit `43e2188` (prereg tag `prereg/L3` at `da12383`; `sha256sum -c PREREG.sha256` = `OK`; `git diff prereg/L3 -- experiments/L3_landau/PREREG.md` empty; `git status --short` empty before and after)
- **Execution Discipline**: Zero git commits, pushes, PRs, comments, or network calls. All heavy compute executed strictly sequentially (one job at a time) prefixed with `taskset -c 4,5 nice -n 19` using `$VENV_ARB/bin/python3 -I` (`python-flint` + `mpmath`; no `numpy`). All verifier scripts, mutants, and raw outputs written exclusively inside `$OUT/`.

---

## Summary of Verdicts & Proposed Tiers

*(Per governance rules, this verifier proposes tiers using `B` = exact or ball arithmetic, `X` = floating point, `C` = hand proof, `L` = cited literature, and **does not set or promote tiers**.)*

| Claim / Piece | Producer Verdict | Verifier Verdict | Proposed Tiers (Not Set by AI) |
|---|---|---|---|
| **Part A — `ZC-1`**: $e_{\mathrm{ZnS}}(x) - e_{\mathrm{NaCl}}(x) > 0\ \forall x \ge 0$ (equal contact $d=1$) | **held** | **accept with corrections** *(math, certificate & `RESULT.md` 100% sound; Control C4 omits reciprocal tail & allows dropped-`ewald_tail` mutant)* | **`B`** (3-piece Arb box/shell certificate) + **`C`** (monotonicity, self-term cancellation, shifted-lattice tail & Piece-3 bounds); `"What follows"` family corollary: **`C`** + **`B`** (given upstream Art. 4 certificate) |
| **Part A — `ZC-2`**: $e_{\mathrm{CuAu}}(x) - e_{\mathrm{NaCl}}(x) > 0\ \forall x \ge 0$ ($L1_0$, 4-ion FCT $c/a=1$, $d=1$) | **held** | **accept with corrections** *(same: math, certificate & `RESULT.md` 100% sound; same Control C4 / assembly-control gap in `zc_cert.py`)* | **`B`** + **`C`** (same breakdown as `ZC-1`) |
| **Part B — `L3-a`**: $M_L(x)$ changes sign infinitely often for $h = 2..9$ | **TENUE** | **accept with corrections** *(complex zeros for $h=3,6,7,8,9$ now independently certified without `n3_arb.py`; minor `C4` off-by-one `n < 4000`, minor omitted justifications in `PREREG.md`, surviving dropped-tail mutant in `landau.py`)* | **`C`** (analytic deduction) + **`L`** (Landau 1905; Deligne 1974 $\|\tau(n)\| \le d(n)n^{11/2}$) + **`B`** (Arb real-interval enclosures & pure-Arb complex-zero recertification directly on $Z_h$) |
| **Part B — `L3-b`**: Landau argument does not conclude for the 10 heights $h \ge 10$ | **TENUE** | **accept with corrections** *(real zero strictly right of all repo-certified complex zeros confirmed for all 10 heights; clarify scope `"du dépôt"` / $t \le 2000$ (`X`) and line 26 parenthetical)* | **`B`** (certified real zero $\sigma_{\mathrm{real}}(h) \in (11,12)$ vs repo-certified complex zeros); **`X`** for heuristic completeness of float scan on $t \le 2000$ |
| **Addendum — `L1/ADDENDUM_3.md` & `L2/b4_exact.py`**: $296 + 11 + 8 = 315$ false hypotheses & exact integer test | **PASS** (`315/315`) | **accept** *(all 315 classifications, exact integer equivalences, and scope qualifiers verified without defect)* | **`B`** (exact integer/rational & Arb classification of all 315 pairs) + **`C`** / **`L`** (Bohr 1913 theorem & real-pole exclusion) |

---

## Inventory of Verifier Files in `$OUT/`

| File | Description |
|---|---|
| `REPORT.md` | This verification report |
| `verify_part_a.py` & `verify_part_a_out.txt` | Independent crystallographic/structure-factor audit, 200-bit Arb + 65-dps `mpmath` 1D Jacobi-theta recomputation at 10 values of $x \in [0, 10]$, ZnS exact superposition check, Piece-3 audit, and $F_r, G_k$ monotonicity check (`exit 0`) |
| `test_part_a_mutants.py`, `test_part_a_m3d.py`, `test_part_a_mutants_out.txt`, `test_part_a_m3d_out.txt`, `mutants_a/*` | Seven mutant tests on `zc_cert.py` covering wrong reciprocal weights, dropped tails (Ewald, shell, assembly), and wrong shell signs (1st, 2nd, 3rd, and outer $20 < r \le 30$ shells) |
| `zc_rerun_output.txt` & `zc_rerun_err.txt` | Full ~18.5-minute rerun of unmodified `zc_cert.py` (`diff -u` against `zc_output.txt` completely empty, `0` bytes difference) |
| `verify_part_b.py` & `verify_part_b_out.txt` | Independent Euler-pentagonal $\tau(n)$, exact $a(n) > 0$ check up to $n = 4000$ inclusive, defect-free pure-Arb winding recertification of all complex zeros for $h = 2..9$ directly on $Z_h(s)$ ($10^{-3}$ squares & $10^{-8}$ micro-squares), and real-zero/interval enclosures for all 18 heights (`exit 0`) |
| `test_part_b_mutants.py`, `test_part_b_mutants_out.txt`, `landau_rerun.txt`, `mutants_b/*` | Deterministic rerun of `landau.py` (byte-identical to `out/landau.txt`) plus four mutants testing wrong sign, dropped Deligne tail, incomplete right box cover, and exit-code behavior on failed `L3-a` |
| `verify_addendum3_b4.py`, `verify_addendum3_b4_out.txt`, `b4_exact_rerun.txt` | Deterministic rerun of `b4_exact.py` and independent exact-rational + 200-bit Arb verification of all $21 \times 15 = 315$ pairs (`296 + 11 + 8 = 315`, `exit 0`) |

---

# PART A — Checkout `fm` (`experiments/ZC_all_x`, commit `120eda8`)

## A1. Audit of Lattice Data, Tail Bounds, Monotonicity of $F_r, G_k$, and Self-Term Cancellation

### 1. Real-Space Shells, Signs, Symmetry, and Cutoffs (`zn_gen`, `cu_gen`)
In `verify_part_a.py`, we constructed NaCl, CsCl, ZnS, and CuAu independently from conventional cubic unit cells and fractional basis coordinates, verified cell charge neutrality and site-by-site isometric equivalence across all $M$ basis ions (confirming $e_X(x) = \frac{1}{2}\sum_{\mathbf{r} \neq \mathbf{0}} q_0 q(\mathbf{r}) \frac{e^{-x|\mathbf{r}|}}{|\mathbf{r}|}$ around a single origin cation equals the energy per ion), and compared every real shell up to $r = RS = 40$:

- **ZnS (zinc blende / sphalerite, `scale = 3`, conventional cube side $a = A_{\mathrm{ZN}} = 4/\sqrt{3}$, $M = 8$ ions)**:
  - Physical coordinates are $\mathbf{r} = \frac{1}{\sqrt{3}}(i, j, k)$ ($r^2 = n / 3$).
  - Like-charge branch (`True`, sign $+1$): $i, j, k$ all even and $(i + j + k) \equiv 0 \pmod 4$. Writing $(i, j, k) = (2u, 2v, 2w)$, $2(u+v+w) \equiv 0 \pmod 4 \iff u + v + w$ even, which is the FCC Bravais lattice $L_{\mathrm{FCC}}$ of cubic side $a = 4/\sqrt{3}$ (4 cations per cell).
  - Opposite-charge branch (`False`, sign $-1$): $i, j, k$ all odd (`i % 2` in Python returns `1` for negative odd integers as well) and $(i + j + k) \equiv 3 \pmod 4$. Writing $(i, j, k) = (2u + 1, 2v + 1, 2w + 1)$, $2(u+v+w) + 3 \equiv 3 \pmod 4 \iff u + v + w$ even, which is $L_{\mathrm{FCC}} + \frac{a}{4}(1, 1, 1)$ (4 anions per cell, shifted by a quarter of the cube diagonal).
  - Although ZnS lacks inversion through an atomic site, Euclidean map $\mathbf{r} \mapsto \frac{a}{4}(1,1,1) - \mathbf{r}$ swaps cations and anions isometrically (`8/8` basis sites yield identical shell tables). First shells: $4$ opposite at $r = 1$ ($n = 3$), $12$ like at $r = \sqrt{8/3}$ ($n = 8$), $12$ opposite at $r = \sqrt{11/3}$ ($n = 11$). Cube bound `W = int(40*sqrt(3)) + 2 = 71 >= 69` covers the entire sphere $n \le 4800$ (`1152/1152` shells match `zc_cert.py` identically).
- **CuAu ($L1_0$, 4-ion FCT cell with $c/a = 1$, `scale = 2`, cubic side $a = A_{\mathrm{CU}} = \sqrt{2}$, $M = 4$ ions)**:
  - Physical coordinates are $\mathbf{r} = \frac{1}{\sqrt{2}}(i, j, k)$ ($r^2 = n / 2$). Condition `(i + j + k) % 2 == 0` defines the FCC sites of cube side $\sqrt{2}$, with `k % 2 == 0` (`+1` like) vs `k % 2 == 1` (`-1` opposite) alternating charge across `(001)` planes: 2 cations $(0,0,0), (\frac{a}{2}, \frac{a}{2}, 0)$ and 2 anions $(\frac{a}{2}, 0, \frac{a}{2}), (0, \frac{a}{2}, \frac{a}{2})$ per cell. Translation by FCC vector $(\frac{a}{2}, 0, \frac{a}{2})$ swaps cation and anion environments (`4/4` basis sites identical).
  - First shells: at $n = 2$ ($r = 1$) there are **both** $8$ opposite neighbours ($(\pm 1, 0, \pm 1), (0, \pm 1, \pm 1)$) and $4$ in-plane like neighbours ($(\pm 1, \pm 1, 0)$); at $n = 4$ ($r = \sqrt{2}$), $6$ like neighbours. Cube bound `W = int(40*sqrt(2)) + 2 = 58 >= 56` covers $n \le 3200$ (`2268/2268` shells match `zc_cert.py` identically).
  - *Note on unmerged $r = 1$ shells in CuAu*: `counts(cu_gen())` keeps `(2, 1, 8, -1)` and `(2, 1, 4, +1)` as separate entries rather than pre-cancelling them to net `-4`. This is **completely sound**: in Piece 1, adding a positive decreasing term $4 F_r(x, \eta, 1)$ to both $P(x)$ and $N(x)$ adds $2(F_r(x_2, \eta, 1) - F_r(x_1, \eta, 1)) \le 0$ to the box lower bound $(P(x_2) - N(x_1))/2$, making the lower bound slightly *more conservative* (never looser); in Pieces 2 and 3, $e^{-x(r-1)}/r$ at $r = \text{arb}(1)$ is identically $\text{arb}(1)$ (independent of $x$), and Piece 3 groups all $r \le 1$ shells into `c1 = (4 + 6 - 8)/2 = 1` while `rmin = 1` restricts `Na` strictly to $r > 1$.

### 2. Reciprocal Points, Weights, and Self-Term Cancellation
Splitting $\frac{e^{-xr}}{r} = \frac{1}{\sqrt{\pi}} \int_0^\infty t^{-1/2} e^{-r^2 t - x^2/(4t)} dt$ at $t = \eta^2$ ($\eta > 0$) and averaging over the $M$ isometric ions $\mathbf{b}_1, \dots, \mathbf{b}_M \in [0, a)^3$ of a charge-neutral cubic cell $L = a\mathbb{Z}^3$ ($V = a^3$, $\sum_{j=1}^M q_j = 0$, $q_j = \pm 1$) via 3D Poisson summation gives:
$$2 e_X(x) = \sum_{\mathbf{r} \in \Lambda_X \setminus \{\mathbf{0}\}} s_X(\mathbf{r}) F_r(x, \eta, |\mathbf{r}|) + \sum_{\mathbf{k} \in \frac{2\pi}{a}\mathbb{Z}^3 \setminus \{\mathbf{0}\}} w_X(\mathbf{k}) G_k(x, \eta, |\mathbf{k}|) - \frac{1}{\sqrt{\pi}} \int_0^{\eta^2} t^{-1/2} e^{-\frac{x^2}{4t}} \, dt,$$
where $G_k(x, \eta, k) = \frac{4\pi e^{-(k^2+x^2)/(4\eta^2)}}{k^2 + x^2}$ and the reciprocal weight is manifestly non-negative:
$$w_X(\mathbf{k}) = \frac{1}{M a^3} \left| \sum_{j=1}^M q_j e^{i \mathbf{k} \cdot \mathbf{b}_j} \right|^2 \ge 0.$$
- **Do the self terms cancel?** **Yes.** The self-energy integral $-\frac{1}{2\sqrt{\pi}} \int_0^{\eta^2} t^{-1/2} e^{-x^2/(4t)} dt$ depends only on $q^2 = 1$, the common contact-distance length unit $d = 1$, $x$, and $\eta$. Because `zc_cert.py` evaluates both crystals $A$ and $B$ at the exact same $\eta$, the self-terms cancel identically in $F(x) = e_A(x) - e_B(x)$ for every $x \ge 0$ (and $\mathbf{k} = \mathbf{0}$ vanishes by charge neutrality $\sum q_j = 0$).
- **ZnS reciprocal data**: For $\mathbf{k} = \frac{2\pi}{A_{\mathrm{ZN}}}(i, j, k)$, the FCC factor $1 + e^{i\pi(j+k)} + e^{i\pi(i+k)} + e^{i\pi(i+j)}$ equals $4$ iff $i \equiv j \equiv k \pmod 2$ and $0$ otherwise; when $i \equiv j \equiv k \pmod 2$, $|1 - e^{i\frac{\pi}{2}(i+j+k)}|^2$ equals $0, 2, 4, 2$ for $(i+j+k) \bmod 4 = 0, 1, 2, 3$. Dividing $16 \times \{0, 2, 4, 2\}$ by $M A_{\mathrm{ZN}}^3 = 8 A_{\mathrm{ZN}}^3$ yields $w_{\mathrm{ZnS}}(\mathbf{k}) = \frac{4}{A_{\mathrm{ZN}}^3} \times \{0, 1, 2, 1\}$, matching `zn_rec()` and `ST["ZnS"]["rec"]` identically (`48/48` radii up to $KK = 40$, max difference $1.15 \times 10^{-57}$). Cutoff `cube(16)` exceeds $40 / (2\pi/A_{\mathrm{ZN}}) = 14.70$.
- **CuAu reciprocal data**: For $\mathbf{k} = \frac{2\pi}{A_{\mathrm{CU}}}(i, j, k)$, $S(\mathbf{k}) = 1 + (-1)^{i+j} - (-1)^{i+k} - (-1)^{j+k}$ equals $4$ iff $i \equiv j \pmod 2$ and $k \not\equiv i \pmod 2$, and $0$ otherwise. Dividing $|4|^2 = 16$ by $M A_{\mathrm{CU}}^3 = 4 A_{\mathrm{CU}}^3$ yields $w_{\mathrm{CuAu}}(\mathbf{k}) = \frac{4}{A_{\mathrm{CU}}^3}$, matching `cu_rec()` and `ST["CuAu"]["rec"]` identically (`41/41` radii up to $KK = 40$, max difference $5.60 \times 10^{-58}$). Cutoff `cube(10)` exceeds $40 / (\pi\sqrt{2}) = 9.003$.

### 3. Validity of `lattice_tail` (Shifted Lattices & Weights) and Monotonicity of $F_r, G_k$
- **Shifted-lattice tail bound (`lattice_tail`)**: For *any* shifted cubic Bravais lattice $L + \mathbf{b} = a\mathbb{Z}^3 + \mathbf{b}$, the translated cells $\mathbf{p} + [0, a)^3$ ($\mathbf{p} \in L + \mathbf{b}$) remain pairwise disjoint with volume $v_{\mathrm{cell}} = a^3$ and diameter $\delta = a\sqrt{3}$. For $|\mathbf{p}| > R > 2\delta$ and $\mathbf{y} \in \mathbf{p} + [0, a)^3$, $|\mathbf{y}| > R - \delta$ and $|\mathbf{p}| \ge |\mathbf{y}| - \delta > R - 2\delta =: u_0 > 0$. Thus for any non-negative, non-increasing $h$ on $[u_0, \infty)$:
  $$\sum_{\substack{\mathbf{p} \in L + \mathbf{b} \\ |\mathbf{p}| > R}} h(|\mathbf{p}|) \le \frac{1}{v_{\mathrm{cell}}} \int_{|\mathbf{y}| > R - \delta} h(|\mathbf{y}| - \delta) \, d\mathbf{y} = \frac{4\pi}{v_{\mathrm{cell}}} \int_{u_0}^\infty (u + \delta)^2 h(u) \, du \le \frac{4\pi}{v_{\mathrm{cell}}} \left(1 + \frac{\delta}{u_0}\right)^2 \int_{u_0}^\infty u^2 h(u) \, du.$$
  - **Real-space constants `rt`**: ZnS decomposes into `nt = 8` shifted cubic lattices of volume $A_{\mathrm{ZN}}^3 = (4/\sqrt{3})^3$ and diameter $A_{\mathrm{ZN}}\sqrt{3} = 4$ ($u_0 = 14 - 8 = 6 > 0$ at $RR = 14$, $u_0 = 32 > 0$ at $RS = 40$); CuAu decomposes into `nt = 4` shifted cubic lattices of volume $A_{\mathrm{CU}}^3 = 2\sqrt{2}$ and diameter $A_{\mathrm{CU}}\sqrt{3} = \sqrt{6} \approx 2.4495$ ($u_0 = 9.101 > 0$ at $RR = 14$, $u_0 = 35.101 > 0$ at $RS = 40$).
  - **Reciprocal constants `kt`**: Every reciprocal vector lies in the dual cubic lattice $L^* = \frac{2\pi}{a}\mathbb{Z}^3$ of cell volume $(2\pi/a)^3$ and diameter $\frac{2\pi}{a}\sqrt{3}$ ($u_0 = 40 - 3\pi = 30.58 > 0$ for ZnS; $u_0 = 40 - 2\pi\sqrt{6} = 24.61 > 0$ for CuAu), with pointwise weight bounded above by $w_{\max} = \max_{\mathbf{k}} w_X(\mathbf{k}) = 8 / A_{\mathrm{ZN}}^3$ for ZnS (`wint = 2`) and $4 / A_{\mathrm{CU}}^3$ for CuAu (`wint = 1`).
  - **Integrals & boundary conditions**:
    - Ewald real: $0 < F_r(x, \eta, r) \le F_r(0, \eta, r) = \frac{\operatorname{erfc}(\eta r)}{r} \le \frac{e^{-\eta^2 r^2}}{r}$ (since $t^2 = (\eta r + s)^2 \ge \eta^2 r^2 + s^2$ for $s, \eta r \ge 0$), decreasing in $r$, with $\int_{u_0}^\infty u e^{-\eta^2 u^2} du = \frac{e^{-\eta^2 u_0^2}}{2\eta^2}$.
    - Ewald reciprocal: $0 < G_k(x, \eta, k) \le \frac{4\pi e^{-k^2/(4\eta^2)}}{k^2}$, decreasing in $k$, with $4\pi \int_{u_0}^\infty e^{-u^2/(4\eta^2)} du \le \frac{4\pi}{u_0} \int_{u_0}^\infty u e^{-u^2/(4\eta^2)} du = 4\pi \frac{2\eta^2}{u_0} e^{-u_0^2/(4\eta^2)}$ for all $u_0 > 0$. Moreover, `ewald_tail` omits the overall factor $1/2$ from $F = (P - N)/2$, making it an extra $2\times$ conservative upper bound.
    - Shell tail: for $x > 0$, $h(u) = \frac{e^{-x(u-1)}}{u}$ is positive and decreasing in $u$, with $\int_{u_0}^\infty u^2 h(u) du = e^{-x(u_0-1)}(\frac{u_0}{x} + \frac{1}{x^2})$, divided by $2$ in `shell_tail`. For $x \in [2, 8]$, every omitted shell has $r > 40 > 1$, so the true remainder of $e^x F(x)$ is bounded by its value at $x = 2$, which is bounded by `T2 = shell_tail(A, B, 2)`.
    - Boundary inequalities (`n <= scale * rcut^2`, `not (k > KK)`, `Q(n, sc) <= Q(rmax)^2`) include all boundary shells at $r = 14$, $k = 40$, and $r = 40$. **Every tail bound is a true rigorous upper bound.**
- **Monotonicity of $F_r, G_k$ and box bound validity**:
  - Differentiating `Fr(x, eta, r)` with respect to $\eta$ gives $\frac{\partial F_r}{\partial \eta} = -\frac{2}{\sqrt{\pi}} e^{-\eta^2 r^2 - x^2/(4\eta^2)}$ with $\lim_{\eta \to \infty} F_r = 0$, confirming $F_r(x, \eta, r) = \frac{1}{\sqrt{\pi}} \int_{\eta^2}^\infty t^{-1/2} e^{-r^2 t} e^{-x^2/(4t)} dt$. Since $t > 0$ and $x \mapsto e^{-x^2/(4t)}$ is strictly positive and strictly decreasing on $[0, \infty)$, **$F_r(x, \eta, r)$ is strictly positive and strictly decreasing in $x \ge 0$**.
  - Likewise, $G_k(x, \eta, k) = 4\pi (k^2 + x^2)^{-1} e^{-(k^2+x^2)/(4\eta^2)}$ is a product of two positive strictly decreasing functions of $x \ge 0$ (for $k > 0$), and every weight $m > 0$, $w_X(\mathbf{k}) \ge 0$ is non-negative.
  - Because `zc_cert.py` evaluates $P$ and $N$ at rational endpoints `qarb(x2)` and `qarb(x1)` ($0 \le x_1 < x_2$), $F(x) \ge \frac{P_{\mathrm{trunc}}(x_2) - N_{\mathrm{trunc}}(x_1)}{2} - \text{tail} \ge \operatorname{lo}\!\left(\frac{P(x_2) - N(x_1)}{2}\right) - \operatorname{hi}(\text{tail})$ holds rigorously for every $x \in [x_1, x_2]$.

---

## A2. Independent Recomputation at Ten Values of $x \in [0, 10]$ via 1D Jacobi Theta Functions

Using the 1D Jacobi-theta factorizations $1 + \Theta_{\mathrm{NaCl}}(t) = \vartheta_4(t)^3$, $1 + \Theta_{\mathrm{ZnS}}(t) = \frac{1}{2}[\vartheta_3(\frac{4t}{3})^3 + \vartheta_4(\frac{4t}{3})^3 - \vartheta_2(\frac{4t}{3})^3]$, and $1 + \Theta_{\mathrm{CuAu}}(t) = \vartheta_4(t)^2 \vartheta_3(2t)$ and their 1D Poisson duals split at $t = 1$ (evaluated in both 200-bit `flint.acb.integral` and 65-dps `mpmath`, plus cross-checked for ZnS via the exact sublattice-superposition identity $e_{\mathrm{ZnS}}(x) = \frac{1}{2}e_{\mathrm{CsCl}}(x) + \frac{\sqrt{3}}{4}e_{\mathrm{NaCl}}(\frac{2}{\sqrt{3}}x)$ to $< 10^{-55}$), `verify_part_a.py` obtained:

### Table A2-1: $F_1(x) = e_{\mathrm{ZnS}}(x) - e_{\mathrm{NaCl}}(x)$
| $x$ | Verifier 1D-Theta (200-bit Arb) | `zc_cert.py` Ewald | $\|\text{Theta} - \text{Ewald}\|$ | `zc_cert.py` Shell ($x \ge 2$) | $\|\text{Theta} - \text{Shell}\|$ | Printed in `zc_output.txt` |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.054754770622196383443` | `0.05475477062219638` | `1.63e-57` | — | — | `0.0547547706222` |
| `0.5` | `0.053022447951567372406` | `0.05302244795156737` | `1.79e-58` | — | — | — |
| `1` | `0.048208725166956870164` | `0.04820872516695687` | `6.57e-59` | — | — | — |
| `1.5` | `0.041302782079641086351` | `0.04130278207964109` | `4.85e-59` | — | — | — |
| `2` | `0.033522131232767270960` | `0.03352213123276727` | `2.89e-59` | `0.03352213123276727` | `5.22e-35` | `0.0335221312328` |
| `3.5` | `0.013806330274149993379` | `0.01380633027414999` | `3.33e-59` | `0.01380633027414999` | `9.41e-60` | — |
| `5` | `0.0043518315093019288510` | `0.004351831509301929` | `3.81e-59` | `0.004351831509301929` | `4.08e-59` | `0.00435183150930` |
| `6.5` | `0.0011780559609747795616` | `0.001178055960974780` | `3.68e-59` | `0.001178055960974780` | `3.64e-59` | — |
| `8` | `0.00029290984160205856450` | `0.0002929098416020586` | `3.25e-59` | `0.0002929098416020586` | `3.24e-59` | `0.000292909841602` |
| `10` | `4.2688956221298607787e-5` | `4.268895622129861e-5` | `2.70e-59` | `4.268895622129861e-5` | `2.70e-59` | — |

### Table A2-2: $F_2(x) = e_{\mathrm{CuAu}}(x) - e_{\mathrm{NaCl}}(x)$
| $x$ | Verifier 1D-Theta (200-bit Arb) | `zc_cert.py` Ewald | $\|\text{Theta} - \text{Ewald}\|$ | `zc_cert.py` Shell ($x \ge 2$) | $\|\text{Theta} - \text{Shell}\|$ | Printed in `zc_output.txt` |
|---:|---:|---:|---:|---:|---:|---:|
| `0` | `0.076598615895575687154` | `0.07659861589557569` | `2.92e-59` | — | — | `0.0765986158956` |
| `0.5` | `0.073919569320188064324` | `0.07391956932018806` | `2.36e-59` | — | — | — |
| `1` | `0.066538643766615461120` | `0.06653864376661546` | `2.61e-59` | — | — | — |
| `1.5` | `0.056121226935083114755` | `0.05612122693508311` | `3.80e-59` | — | — | — |
| `2` | `0.044647481472489709845` | `0.04464748147248971` | `2.74e-59` | `0.04464748147248971` | `1.08e-34` | `0.0446474814725` |
| `3.5` | `0.017108532990864205119` | `0.01710853299086421` | `3.55e-57` | `0.01710853299086421` | `3.56e-57` | — |
| `5` | `0.0050334665559098467118` | `0.005033466555909847` | `1.19e-59` | `0.005033466555909847` | `9.97e-60` | `0.00503346655591` |
| `6.5` | `0.0012920985507137164674` | `0.001292098550713716` | `2.70e-59` | `0.001292098550713716` | `2.68e-59` | — |
| `8` | `0.00030979069702457064945` | `0.0003097906970245706` | `2.37e-59` | `0.0003097906970245706` | `2.37e-59` | `0.000309790697025` |
| `10` | `4.3873408853467457480e-5` | `4.387340885346746e-5` | `1.89e-59` | `4.387340885346746e-5` | `1.89e-59` | — |

All 20 Ewald comparisons agree to $\le 3.55 \times 10^{-57}$, all shell comparisons at $x \ge 2$ agree to $\le 1.08 \times 10^{-34}$ (actual $R=40$ truncation at $x=2$), and all 8 printed values in `zc_output.txt` agree to $< 0.5$ ULP.

---

## A3. Hand Verification of Piece 3 ($x \ge 8$)

For $x \ge 8$, the real-space series for $e^x F(x) = e^x(e_A(x) - e_{\mathrm{NaCl}}(x))$ converges absolutely:
1. **First shell ($r = 1$)**: NaCl contributes $\frac{1}{2}(-6) = -3$, ZnS contributes $\frac{1}{2}(-4) = -2$, and CuAu contributes $\frac{1}{2}(4 - 8) = -2$. Hence for both `ZC-1` and `ZC-2`, the $r = 1$ contribution is identically $c_1 = (-2) - (-3) = +1$ for all $x$.
2. **Shells with $1 < r \le 40$**: Positive terms ($s \cdot \mathrm{flip} > 0$) are $\ge 0$ and dropped conservatively. Negative terms ($s \cdot \mathrm{flip} < 0$) come exclusively from *like-charge* shells of NaCl with $r > 1$ and *opposite-charge* shells of $A$ with $r > 1$. Because $r - 1 > 0$, each magnitude $\frac{m}{2r} e^{-x(r-1)}$ is strictly decreasing in $x$ on $[8, \infty)$, hence bounded above by its value at $x = 8$:
   - NaCl like shells ($r > 1$) at $x = 8$: $\frac{12}{2\sqrt{2}} e^{-8(\sqrt{2}-1)} = 0.154351$ ($r=\sqrt{2}$) $+ \frac{6}{4} e^{-8} = 0.000503$ ($r=2$) $+ \frac{24}{2\sqrt{6}} e^{-8(\sqrt{6}-1)} = 0.000045$ ($r=\sqrt{6}$) $+ \dots = 0.154901$.
   - ZnS opposite shells ($r > 1$) at $x = 8$: $\frac{12}{2\sqrt{11/3}} e^{-8(\sqrt{11/3}-1)} = 0.002077$ ($r=\sqrt{11/3}$) $+ \frac{12}{2\sqrt{19/3}} e^{-8(\sqrt{19/3}-1)} = 0.000013$ ($r=\sqrt{19/3}$) $+ \dots = 0.002090$, giving total $0.154901 + 0.002090 = \mathbf{0.156991}$ (`0.156991254` in Arb).
   - CuAu opposite shells ($r > 1$) at $x = 8$: $\frac{16}{2\sqrt{3}} e^{-8(\sqrt{3}-1)} = 0.013217$ ($r=\sqrt{3}$) $+ \frac{16}{2\sqrt{5}} e^{-8(\sqrt{5}-1)} = 0.000181$ ($r=\sqrt{5}$) $+ \dots = 0.013410$, giving total $0.154901 + 0.013410 = \mathbf{0.168311}$ (`0.168311250` in Arb).
3. **Tail ($r > 40$)**: Bounded at $x = 8$ by `shell_tail(A, "NaCl", 8)` ($u_0 = 32 \implies e^{-8 \times 31} \sim 1.97 \times 10^{-108}$, giving $4.09 \times 10^{-107}$ for ZnS-NaCl; $u_0 = 40 - 2\sqrt{6} = 35.101 \implies e^{-8 \times 34.101} \sim 3.32 \times 10^{-119}$, giving $1.49 \times 10^{-117}$ for CuAu-NaCl).
4. **Conclusion**: For **all** $x \ge 8$, $e^x(e_{\mathrm{ZnS}}(x) - e_{\mathrm{NaCl}}(x)) \ge 1 - 0.156991254 - 4.091 \times 10^{-107} \ge \mathbf{0.843009} > 0$ and $e^x(e_{\mathrm{CuAu}}(x) - e_{\mathrm{NaCl}}(x)) \ge 1 - 0.168311250 - 1.486 \times 10^{-117} \ge \mathbf{0.831689} > 0$. **Piece 3 is completely valid for all $x \ge 8$.**

---

## A4. Verifier's Mutants on `zc_cert.py` (`test_part_a_mutants.py`, `test_part_a_m3d.py`)

| Mutant ID | Mutation Introduced | Caught by Controls? | Caught by Certificate? | Quantitative Explanation |
|---|---|---|---|---|
| **`A_M1`** *(wrong reciprocal weight)* | ZnS `wint` `{0:0, 1:1, 2:2, 3:1}` $\to$ `{0:0, 1:1, 2:1, 3:1}` | **YES** (`exit 1`, **7/25 fail**: `C1 F(0)`, `3x C2`, `3x C3`) | No ($F(0)=0.0545 > 0$ stays positive) | Breaks Poisson duality: $\eta=1.0$ vs $1.3$ differs by $4.93 \times 10^{-3} \gg 10^{-12}$, and $F(0)$ shifts by $-2.52 \times 10^{-4}$. |
| **`A_M2a`** *(dropped Ewald tail)* | `ewald_tail` returns `arb(0)` | **NO — SURVIVES ALL 25 CONTROLS (`exit 0`, 25/25 pass!)** | **NO** (`T1 = 2.63e-15` $\ll$ margin `3.33e-2`) | `C4` line 150 calls `lattice_tail` inline without calling `ewald_tail` (unlike `w1_certificate_v2.py` line 106) and never tests `kt`; in `C3`, `exp(-2)*shell_tail(2) >= 6.11e-29 > gap = 1.08e-34` at $x=2$ and `arb("1e-40") > gap ~ 1e-60` at $x=5,8$. |
| **`A_M2b`** *(dropped shell tail)* | `shell_tail` returns `arb(0)` | **YES** (`exit 1`, **3/25 fail**: `2x C4`, `C3` CuAu $x=2$) | No | `C4` line 152 calls `shell_tail(A, B, 2, R=30)` directly (`0 > 1.002e-23` fails), and at $x=2$ for CuAu `gap = 1.08e-34 > T1 = 1.54e-35`. |
| **`A_M2c`** *(dropped tails in assembly)* | Drop `- hi(tail)` in `certify` and `- shell_tail` in Piece 3 | **NO — SURVIVES ALL 25 CONTROLS (`exit 0`, 25/25 pass!)** | **NO** | Only `C6` calls `certify`, where $F(x) - F(1) \approx -4\times 10^{-4} < 0$ on $(1.0, 1.1]$ stays negative regardless of `T1 ~ 10^-15`. |
| **`A_M3a` / `A_M3d`** *(wrong sign in 1st or 2nd shell)* | `A_M3a`: ZnS 1st shell $-4 \to +4$; `A_M3d`: ZnS 2nd shell $+12 \to -12$ | **YES** (`exit 1`, **8/25 fail** on both: `C1 shells`, `C1 F(0)`, `3x C2`, `3x C3`) | **`A_M3d`: YES** ($F(0) = -0.0990 < 0$, undecided boxes); `A_M3a`: No ($+4$ raises $F$) | `A_M3d` makes $e_{\mathrm{ZnS}} - e_{\mathrm{NaCl}} < 0$ on $[0, 3.8)$, so both controls and certificate reject it. |
| **`A_M3b`** *(wrong sign in 3rd shell)* | ZnS 3rd shell ($n=11, r=\sqrt{11/3}$) $-12 \to +12$ | **YES** (`exit 1`, **7/25 fail**: bypasses `C1 first shells`, caught by `C1 F(0)`, `3x C2`, `3x C3`) | No ($F$ raised) | `first("ZnS", 2)` only checks 2 shells, but short/long-range mismatch breaks $\eta$-invariance (`3.97e-2`) and `C3` (`1.17e-1`). |
| **`A_M3c`** *(wrong sign in outer ZnS shells)* | Flip all ZnS opposite shells in $20 < r \le 30$ ($-1 \to +1$) | **NO — SURVIVES ALL 25 CONTROLS (`exit 0`, 25/25 pass!)** | **NO** | Outside Ewald $RR=14$ and below `C4` $R=30$ (which sums unsigned `Pa+Na` anyway); at $x=2$, perturbation $\sim 4\times 10^{-16} < T_1 = 2.629\times 10^{-15}$ in `C3`. |

---

## A5. Full Rerun of `zc_cert.py` & Line-by-Line Audit of `RESULT.md`

- **Rerun**: `zc_cert.py` completed in `18m30s` with exit code `0`, and `diff -u fm/experiments/ZC_all_x/zc_output.txt out/zc_rerun_output.txt` produced **zero bytes of difference**.
- **Sentence-by-sentence comparison of `fm/experiments/ZC_all_x/RESULT.md` against outputs**:
  - Every single number in `Verdicts` (`2000` and `6000` boxes, bisection `0`, `3.3343e-02`, `2.4524e-01`, `1.000000 - 0.156991 - 4.09e-107 >= 0.843009`, `4.4350e-02`, `3.2640e-01`, `9.948e-26` / `4.518e-28`, `1.000000 - 0.168311 - 1.49e-117 >= 0.831689`), `Controls` (`25 of 25 pass`, `0.0547547706222 vs 0.054754771`, `0.0765986158956 vs 0.076598616`, `C2` midpoint agreement `< 1e-59` [max `9.02e-60`], `813` and `814` undecided boxes in `C6`, `D(0) = 0.0075550892189031` and `D(1) = 0.0069283596374782120` in `C7`), and `Failed runs, kept` (`0.6727` and `R = 8` `AssertionError` in `*_run1_failed.txt`; `0.000e+00` rounding loss vs `~1e-63` [`8.315e-64`, `1.503e-63`] in `*_run2_failed.txt`) matches the archived output files verbatim.

---

## A6. Assessment of *"What follows, if this survives review"* & Prior-Art Likelihood

1. **Is *"What follows, if this survives review"* justified?** **Yes, completely.**
   - Combining Article 4's certificate ($e_{\mathrm{CsCl}}(x) < e_{\mathrm{NaCl}}(x)\ \forall x \ge 0$) with `ZC-1` and `ZC-2` gives by transitivity the exact two chains stated: `CsCl < NaCl < zinc blende` and `CsCl < NaCl < CuAu (four-ion cell, c/a = 1)` at equal contact for every $x \ge 0$ (carefully avoiding any uncertified ordering between ZnS and CuAu).
   - For any potential $\phi(r) = \int_{(0,\infty)} \frac{e^{-\kappa r}}{r} d\mu(\kappa)$ where $\mu$ is a **non-zero positive Borel measure** with **absolutely convergent** 3D lattice sums (equivalent to $\int_{(0,1]} \kappa^{-2} d\mu + \int_{(1,\infty)} e^{-\kappa} d\mu < \infty$, which holds in particular for $\phi(r) = r^{-p}$ with $p > 3$ via $d\mu(\kappa) = \frac{\kappa^{p-2}}{\Gamma(p-1)} d\kappa$ and automatically excludes any atom at $\kappa = 0$), Tonelli's theorem on the unsigned lattice sum yields joint $L^1$ integrability and Fubini's theorem yields $e_A[\phi] - e_B[\phi] = \int_{(0,\infty)} (e_A(\kappa) - e_B(\kappa)) d\mu(\kappa) > 0$. The final qualifier (*"point charges on fixed lattices only"*) properly excludes hard cores, unequal sizes, $c/a \neq 1$, non-lattice competitors, and $T > 0$.
2. **Is the statement likely already known?** **Yes, physically and numerically it is almost certainly known / standard folklore; the all-$x$ interval certificate is likely new as a formal computer-assisted proof.**
   - For unscreened Coulomb ($x = 0$, Madelung constants $1.7627 > 1.7476 > 1.6381 > 1.5944$) and inverse-power potentials $r^{-p}$ at equal contact, $\mathrm{CsCl} < \mathrm{NaCl} < \mathrm{ZnS}$ is textbook ionic crystal theory (Born–Landé 1918, Hund 1925, Lennard-Jones & Ingham 1925). For Yukawa-screened colloids, Leunissen *et al.* (2005) and Hynninen *et al.* (2006) reported numerically that ZnS and undistorted $c/a = 1$ CuAu are unstable relative to CsCl/NaCl for 1:1 point Yukawa charges. `RESULT.md` claims no physical novelty.

---

# PART B — Checkout `fo` (`experiments/L3_landau`, commit `43e2188`)

## B1. Line-by-Line Mathematical Audit of `PREREG.md`

1. **Integral formula (`Point 1`, $1/Z_h(s) = s \int_1^\infty M_L(x) x^{-s-1} dx$ for $\operatorname{Re} s$ large)**: **Valid.**
   - Since $a(1) = K + (24h - K) = 24h \neq 0$ and $\sum_{n \ge 2} |a(n)| n^{-\sigma} \to 0$ as $\sigma \to +\infty$, there exists $\sigma_1 > 12$ where $\sum_{n \ge 2} |a(n)| n^{-\sigma_1} < 24h$. Thus $1/Z_h(s) = \sum_{n=1}^\infty m(n) n^{-s}$ converges absolutely on $\operatorname{Re} s \ge \sigma_1$, implying $|M_L(x)| = O(x^{\sigma_1})$ and, by Abel partial summation across $[n, n+1)$ for $\operatorname{Re} s > \sigma_1$, $s \int_1^\infty M_L(x) x^{-s-1} dx = \sum_{n=1}^\infty M_L(n)(n^{-s} - (n+1)^{-s}) = \sum_{n=1}^\infty m(n) n^{-s} = 1/Z_h(s)$.
2. **Exact statement of Landau's theorem (`Point 2`) & two edge details**: **Valid, with two minor clarifications.**
   - Applying Landau's theorem (Landau, *Math. Ann.* 61, 1905; Hardy & Riesz 1915, Thm. 10; Widder 1941, Ch. II Thm. 5b) to $F(s) := \int_1^\infty M_L(x) x^{-s-1} dx = \frac{1}{s Z_h(s)}$: if there exists $x_0 \ge 1$ such that $M_L(x) \ge 0$ for all $x \ge x_0$ or $M_L(x) \le 0$ for all $x \ge x_0$ (weak inequality suffices because $\int_1^{x_0} M_L(x) x^{-s-1} dx$ is entire), then either the abscissa of convergence is $\sigma_c = -\infty$ (making $F(s)$ entire on $\mathbb{C}$) or $\sigma_c \in \mathbb{R}$ is a real non-removable singularity of $F(s)$ and $F(s)$ is holomorphic on $\operatorname{Re} s > \sigma_c$.
   - *Clarification 1 ($\sigma_c > -\infty$ and the factor $1/s$ at $s = 0$)*: Because $Z_h$ has a certified zero $\rho$ with $\operatorname{Re}\rho > 11 > 0$, $F(s) = \frac{1}{s Z_h(s)}$ has a pole at $s = \rho$, ruling out $\sigma_c = -\infty$ and forcing $\sigma_c \ge \operatorname{Re}\rho > 11 > 0$. Because $\sigma_c > 11 > 0$, the extra singularity of $F(s)$ at $s = 0$ (from dividing $1/Z_h(s)$ by $s$) cannot be $\sigma_c$, so $\sigma_c$ must be a singularity of $1/Z_h(s)$.
   - *Clarification 2 (strict sign changes)*: Because weak sign constancy ($M_L \ge 0$ or $M_L \le 0$ eventually) already triggers Landau's theorem, its contrapositive proves infinitely many **strict** sign changes ($\forall x_0,\ \exists n_1, n_2 \ge x_0$ with $M_L(n_1) > 0$ and $M_L(n_2) < 0$).
3. **Why the pole of $Z_h$ at $s = 12$ (and $\zeta(s)$'s pole at $s = 1$) is harmless**: **Valid.**
   - $L(\Delta, s)$ is entire on $\mathbb{C}$ (Hecke 1937). In $K \zeta(s) \zeta(s - 11)$, at $s = 1$ the simple pole of $\zeta(s)$ is cancelled by the trivial zero $\zeta(1 - 11) = \zeta(-10) = 0$, so $Z_h(s)$ is holomorphic on $\mathbb{C} \setminus \{12\}$. At $s = 12$, $\zeta(s - 11)$ has a simple pole of residue $1$ and $K \zeta(12) > 0$, so $Z_h(s) = \frac{K\zeta(12)}{s - 12} + O(1)$ has a simple pole. Consequently, $\frac{1}{Z_h(s)} = \frac{s - 12}{K\zeta(12) + O(s-12)}$ has a **removable singularity (a simple zero) at $s = 12$** and is holomorphic at $s = 12$. Thus on $\mathbb{C}$ (and specifically $\operatorname{Re} s > 0$), the singularities of $1/Z_h(s)$ are **exclusively** the zeros of $Z_h(s)$.
4. **Positivity of coefficients (`Point 4`, $\sigma > 12$)**: **Valid.**
   - $a(1) = 24h > 0$. Pairing divisors $(d, n/d)$ gives $d(n) \le 2\sqrt{n}$ for all $n \ge 1$, so Deligne's theorem (1974) $|\tau(n)| \le d(n) n^{11/2}$ implies $|\tau(n)| \le 2 n^6$. For $n \ge 2$, $\sigma_{11}(n) > n^{11}$ and $K n^{11} / n^6 = \frac{65520}{691} n^5 \ge \frac{65520 \times 32}{691} \approx 3034.21 > 244$. For $2 \le h \le 9$, $|24h - K| \le 216 - 94.8191 = 121.1809 < 122$ (in fact $3034.21 > 2|24h - K|$ holds for all $h \le 67$, covering all 18 heights including $h = 46$), so $a(n) \ge K n^{11} - 2|24h - K| n^6 > 0$ for all $n \ge 2$. Hence $Z_h(\sigma) > 24h > 0$ for every real $\sigma > 12$.
5. **Neighbourhood of the pole $[12 - 10^{-3}, 12)$ (`Point 4`)**: **Valid (with one short omitted bound supplied).**
   - Integration by parts gives $\zeta(u) = 1 + \frac{1}{u - 1} - u \int_1^\infty \{x\} x^{-u-1} dx$ for all $\operatorname{Re} u > 0, u \neq 1$. For $0 < u < 1$, $u \int_1^\infty \{x\} x^{-u-1} dx > 0$, proving $\zeta(u) < 1 + \frac{1}{u - 1}$ strictly.
   - For $\sigma \in [12 - 10^{-3}, 12)$, $u = \sigma - 11 \in [1 - 10^{-3}, 1)$ gives $\zeta(\sigma - 11) < 1 - 1000 = -999 < 0$, and $\zeta(\sigma) > 1$, so $K \zeta(\sigma)\zeta(\sigma - 11) < -999 K \approx -94724.28$.
   - *Omitted step in `PREREG.md`*: Why $|L(\Delta, \sigma)| \le 1.08$ on $[11.999, 12)$. By Deligne, $|L(\Delta, \sigma)| \le \sum_{n=1}^\infty d(n) n^{11/2 - \sigma} = \zeta(\sigma - \frac{11}{2})^2 \le \zeta(6.499)^2 < (1 + 2^{-6.499} + \int_2^\infty x^{-6.499} dx)^2 < 1.015^2 < 1.04 < 1.08$. Thus $|(24h - K) L(\Delta, \sigma)| < 122 \times 1.08 = 131.76 \ll 94724.28$ (even $< 1090$ at $h = 46$), proving $Z_h(\sigma) < -94592 < 0$ on $[12 - 10^{-3}, 12)$.
6. **Is *"a certified zero of $G - w_h$"* indeed a zero of $Z_h$?** **Yes, provided $L(\Delta, s) \neq 0$ is stated.**
   - Since $w_h = 1 - \frac{24h}{K}$, $Z_h(s) = K \, L(\Delta, s) \, (G(s) - w_h)$. On $\operatorname{Re} s \ge 11$ (away from $s = 12$), $L(\Delta, s)$ is entire and **non-vanishing** — both because its Euler product converges absolutely on $\operatorname{Re} s > 13/2 = 6.5$, and elementarily because $|L(\Delta, s) - 1| \le |\tau(2)| 2^{-11} + |\tau(3)| 3^{-11} + \sum_{n \ge 4} 2 n^{-5} < 0.0118 + 0.0015 + 0.0040 < 0.02 < 1 \implies |L(\Delta, s)| > 0.98 > 0$ everywhere on $\operatorname{Re} s \ge 11$. Hence $G(s) - w_h$ has no poles on any square in $\operatorname{Re} s \ge 11, t > 0$, and its zeros coincide (with multiplicity) with the zeros of $Z_h(s)$. (`PREREG.md` omitted stating $L(\Delta, s) \neq 0$; our recertification below also certifies winding directly on $Z_h(s)$ without dividing by $L(\Delta, s)$.)

---

## B2. Audit of `Zreal` Enclosure and Box-Cover Completeness in `landau.py`

1. **`Zreal` / `Lreal` enclosure**: **Rigorous on the domain used ($\sigma \in [11, 12.5]$).**
   - `TAU[1..4000]` via Jacobi's triangular cube identity in `fmpz_poly` is exact. For $s$ a real `arb` ball with $\sigma = \operatorname{lower}(s) \ge 11 > 7$, since $x \mapsto 2 x^{6 - \sigma}$ is decreasing, $\sum_{n = 601}^\infty |\tau(n)| n^{-\sigma} \le \sum_{n = 601}^\infty \int_{n-1}^n 2 x^{6-\sigma} dx = \int_{600}^\infty 2 x^{6-\sigma} dx = \frac{2 \cdot 600^{7-\sigma}}{\sigma - 7}$ (including the $n = 601$ term without boundary loss). At $\sigma \in [11, 12.5]$, `tail.upper()` is in $[10^{-15}, 4\times 10^{-12}]$ (far from IEEE-754 float64 underflow $2.2 \times 10^{-308}$), and `* 1.0000001` strictly dominates $2^{-52} \approx 2.2 \times 10^{-16}$ float64 rounding, so `arb(0, float(tail.upper())*1.0000001)` rigorously encloses $[-\text{tail}, +\text{tail}]$. *(Defensive note if reused elsewhere: add `assert lo_ > 7` and use pure-Arb `(-tail).union(tail)` to avoid float64 underflow at $\sigma > 120$.)*
2. **Completeness of `[left, 12 - 1e-3]`**: **Complete.**
   - `left = Q(str(z["sigma"])) - Q(1, 1000)`, `right = Q(12) - Q(1, 1000) = Q(11999, 1000)`, `w = Q(1, 500)`, `y = min(x + w, right)`, and `m = (x1 + x2)/2` all use exact `fractions.Fraction` arithmetic, partitioning `[left, 11999/1000]` without gaps. `ball(x1, x2)` encloses $[x_1, x_2]$ via `arb.union`, and `v < 0` in FLINT requires `v.upper() < 0` strictly. For $h = 2$, `left = 12.439224910 > 12`, so $[\operatorname{Re}\rho, \infty) \subset (12, \infty)$ is already covered by Point 4 (`0` boxes needed). *(Micro-detail: `n3_arb.py` centered its square at `arb(repr(round(sg, 9)))` with half-width `arb(1)/1000`, which has $2^{-127}$ ball radius around the decimal rational; in Section B3 below we recertify on exact rational squares $[q_\sigma - 10^{-3}, q_\sigma + 10^{-3}]$ and $10^{-8}$ micro-squares, making `left < Re rho` exact.)*

---

## B3. Independent Recertification of Complex Zeros ($h = 2..9$, Including $h = 3, 6, 7, 8, 9$) Without `n3_arb.py`

In `verify_part_b.py` (220-bit precision, Euler-pentagonal $\tau(n)$), we bypassed `n3_arb.py` and $G(s)$ entirely and certified the argument-principle winding number **directly on $Z_h(s)$** using exact segment unions `acb(a.real.union(b.real), a.imag.union(b.imag))` (preserving endpoint radii) and FLINT's native `q.arg()` accepted **only when `bool(q.real > 0)`** (restricting $q = Z_h(b)/Z_h(a)$ strictly to the open right half-plane, at distance $> \pi/2$ from the $(-\infty, 0]$ branch cut). Every best complex zero in `out/landau.txt` originates from `B8` (`b8_scan_1000_2000.txt.cert.json`):

| $h$ | Source | Verifier 18-Digit Root $\rho^*$ of $Z_h(s)$ (Certified to $\pm 10^{-8}$) | Pure-Arb Winding on Exact $10^{-3}$ Square | Pure-Arb Winding on $10^{-8}$ Micro-Square | Shifted $+0.01$ Square | $\min \|L(\Delta, s)\|$ on $10^{-3}$ Square |
|---:|:---:|---|---|---|---|---:|
| `2` | `B8` | `12.4402249098199983 + 1735.680039171130 i` | `[1.00000000000 +/- 3.77e-13]` | `[1.0000000 +/- 3.68e-9]` | `[+/- 2.56e-14]` | `1.003922` |
| **`3`** | `B8` | `11.8881194279233509 + 1083.322745283966 i` | `[1.000000000 +/- 2.37e-11]` | `[1.000000 +/- 3.34e-7]` | `[+/- 5.78e-13]` | `1.005719` |
| `4` | `B8` | `11.5038094671811573 + 1769.934202733557 i` | `[1.000000000 +/- 1.85e-11]` | `[1.000000 +/- 3.02e-7]` | `[+/- 1.96e-13]` | `0.999636` |
| `5` | `B8` | `11.5380702876442124 + 1267.658161509219 i` | `[1.000000000 +/- 6.11e-11]` | `[1.00000 +/- 9.87e-7]` | `[+/- 1.05e-12]` | `0.995056` |
| **`6`** | `B8` | `11.5386483010338308 + 1267.724676099946 i` | `[1.000000000 +/- 7.64e-11]` | `[1.00000 +/- 1.23e-6]` | `[+/- 1.59e-12]` | `0.994792` |
| **`7`** | `B8` | `11.5316312241622905 + 1379.502908481159 i` | `[1.000000000 +/- 7.53e-11]` | `[1.00000 +/- 1.21e-6]` | `[+/- 2.17e-12]` | `0.997044` |
| **`8`** | `B8` | `11.5203536837587175 + 1379.464023492285 i` | `[1.000000000 +/- 8.04e-11]` | `[1.00000 +/- 1.30e-6]` | `[+/- 2.94e-12]` | `0.996849` |
| **`9`** | `B8` | `11.5073782685670200 + 1379.431977875375 i` | `[1.000000000 +/- 8.64e-11]` | `[1.00000 +/- 1.40e-6]` | `[+/- 3.68e-12]` | `0.996680` |

All requested complex zeros ($h = 3, 6, 7, 8, 9$, plus $2, 4, 5$) are **rigorously certified simple zeros of $Z_h(s)$** within $< 5 \times 10^{-10}$ of the 9-decimal coordinates in `out/landau.txt`.

---

## B4. Independent Real Zeros, Interval Signs, and Verifier's Mutants on `landau.py`

1. **Real zeros & interval signs (`verify_part_b.py`, $N_{\mathrm{cut}} = 1200$, box width $w = 1/333$)**:
   - **For $h = 2, 3, 4, 5$**: Certified $Z_h(\sigma) < 0$ across the **entire** interval $[11, 11.999]$ (`max Z_h <= -55.90, -32.15, -8.41, -0.0584`; `0` undecided boxes), proving $Z_h$ has **no real zero anywhere in $[11, \infty)$** (stronger than `landau.py`'s endpoint sign test on $[11, 11.999]$).
   - **For $h = 6, 7, 8, 9$**: Certified unique real zero $\sigma_{\mathrm{real}}(h) \in (11, 12)$ (`11.013930921383`, `11.220020665316`, `11.352356681631`, `11.445335561809`, matching `out/landau.txt` to $\le 3.83 \times 10^{-10}$, i.e. 0.5 ULP of 9-decimal printing), strictly left of `left`, with $Z_h(\sigma) < 0$ certified on `[left, 11.999]` (`max Z_h <= -93.12, -66.17, -37.49, -8.34`; `0` undecided boxes).
   - **For all 10 heights $h \ge 10$**: Certified unique real zero $\sigma_{\mathrm{real}}(h) \in [11.514527293905, 11.910309488855]$ matching `out/landau.txt` to $\le 4.95 \times 10^{-10}$ and lying strictly to the right of all repo-certified complex zeros.
2. **Rerun & Mutants (`test_part_b_mutants.py`)**:
   - Unmodified `landau.py` reran in `< 5s` with `exit 0` and output **byte-identical** to `out/landau.txt`.
   - **`B_M1_wrong_sign_Zreal`** (`K*zeta*zeta - (24h-K)*Lreal`): **Caught** (`exit 1`; fails `C1`, `C2`, and `C3`).
   - **`B_M2_dropped_deligne_tail`** (`return tot` in `Lreal`, dropping the $NT = 600$ Deligne tail): **SURVIVES ALL 4 CONTROLS (`exit 0`, C1–C4 all PASS)!**
     - *Exact computational explanation*: In `C1` (`landau.py` line 40), `b = (K * Ldelta(sc) * (G(sc) - w_of(h))).real` divides and multiplies by `n3_arb.py`'s `Ldelta(sc)` ($NL = 4000$), inflating `b.rad()` via unsigned Deligne bounds to `1.829e-14` at $(h=9, s=11.3)$, `2.649e-15` at $(4, 11.7)$, and `1.840e-15` at $(30, 11.95)$. Because $\tau(n)$ cancels in sign, the actual omitted partial sums $|(24h - K)\sum_{n=601}^{4000} \tau(n) n^{-s}|$ are only `5.010e-15`, `3.794e-18`, and `4.068e-16` — all smaller than `b.rad()`! Thus `a_notail.overlaps(b)` still returns `True`, and no control checks `Lreal(s).rad() > 0` or tests the Deligne tail against a remainder.
   - **`B_M3a_incomplete_box_cover`** (`right = Q(1155, 100)` instead of `11.999`, leaving `[11.55, 11.999]` uncertified): **SURVIVES ALL 4 CONTROLS (`exit 0`, C1–C4 all PASS)** because `C3` tests a planted zero at $11.4453 < 11.55$ and no control checks that the box cover reaches $12 - 10^{-3}$.
   - **`B_M3b_coarse_box_L3a_fails_exit0`** (`w = Q(1, 1), maxdepth = 0` in main loop): Prints `L3-a : MANQUEE` yet **exits with code `0`** because `sys.exit(1 if fails else 0)` on line 97 ignores `a_ok` and `b_ok`.

---

## B5. Audit of `RESULT.md` vs `out/landau.txt`, Prior Art, and What Is NOT Proved

- **Line-by-line check of `fo/experiments/L3_landau/RESULT.md`**:
  - Every box count (`0 ; 56 ; 249 ; 231 ; 231 ; 235 ; 240 ; 247`), every cell of the 10-row table, the $h = 9$ gap `0,062` (`11.507378269 - 11.445335562 = 0.062043`), and controls `C1`–`C3` (`1 494` undecided boxes) match `out/landau.txt` exactly.
  - **Discrepancies found**:
    1. **Control `C4` off-by-one (`Minor`)**: `RESULT.md` line 40 writes *"C4 coefficients positifs jusqu'à 4 000 pour les 18 hauteurs"* (matching `PREREG.md` line 38 and `landau.py` line 34 label `n <= 4000`), whereas `landau.py` line 34 executes `for n in range(1, NL)` with `NL = 4000`, testing only $1 \le n \le \mathbf{3999}$ and skipping $n = 4000$ (even though `TAU[4000]` and `s11[4000]` are in memory; `verify_part_b.py` confirmed $\min_h a_h(4000) = 3.98 \times 10^{41} > 0$).
    2. **Line 26 parenthetical (`Minor`)**: *"(les huit autres h ≥ 10 sont dans la sortie ; le zéro réel croît avec h, le zéro complexe décroît.)"* — the real part of the complex zero used decreases strictly for **$h \ge 6$** (hence across the ten heights $h \ge 10$), whereas across the full table $h = 2..46$ it increases at $h = 4 \to 5 \to 6$ (`11.5038 < 11.5381 < 11.5386`). Wording should say *"la partie réelle du zéro complexe utilisé décroît pour $h \ge 6$"* (and in line 11 add *"certifiés **du dépôt**"*).
    3. **Table header in `out/landau.txt` line 6 (`Info`)**: Column header says `meilleur zero complexe certifie (source)`, while `landau.py` line 92 never prints which file (`N3` vs `B8`) supplied the zero (all 18 come from `B8`).
- **Is the result likely already known?**
  - Landau's 1905 theorem and its application to sign changes of summatory functions of Dirichlet inverses (such as Mertens' function $M(x)$ via $1/\zeta(s)$) are classical textbook number theory, as `PREREG.md` and `RESULT.md` explicitly state. The specific certified threshold $h \in \{2,\dots,9\}$ for the Dirichlet inverses of these Niemeier root-lattice Epstein zeta series (and the Skewes-like delay at $h = 9$, where only 1 sign change occurs up to $10^6$) is a specialized calculation for this repository's series; no novelty claim is made.
- **What is NOT proved in Track L3?**
  1. **Behavior for $h \ge 10$ as $x \to \infty$**: It is **not** proved that $M_L(x)$ keeps a constant sign for $h \ge 10$. Zero scans only cover $0 < t \le 2000$ in floating point (`Tier X`), so a complex zero with $\operatorname{Re}\rho > \sigma_{\mathrm{real}}(h)$ at $t > 2000$ is not excluded; conversely, even if no such zero existed, proving eventual constant sign would still require an asymptotic/residue dominance proof, since Landau's theorem is only a one-way implication.
  2. **Effective bound on the next sign change for $h = 9$**: Landau's proof is non-constructive; the first $n > 2$ where $M_L(n) > 0$ for $h = 9$ is uncomputed (known only to satisfy $n > 10^6$).
  3. **Global rightmost-zero optimality ($\sigma^*(h)$)** over all $t \in \mathbb{R}$, and the **Leech case ($h = 0$)** where $a_0(1) = 0$.

---

# ADDENDUM AUDIT — `fo/experiments/L1_two_shell_radius/ADDENDUM_3.md` & `fo/experiments/L2_four_bets/b4_exact.py`

Verified both by hand and independently in `verify_addendum3_b4.py` (`exit 0`, byte-identical rerun of `b4_exact.py` against `out/b4_exact.txt`):
1. **Is the exact integer test in `b4_exact.py` right?** **Yes, 100% exact.**
   - By Legendre's three-square theorem, $r_3(n) > 0$ for all $1 \le n \le 6$ (`[6, 12, 8, 6, 24, 24]`; first zero is $n = 7$), and `range(-3, 4)` covers $[-2, 2]^3 \supset \{\mathbf{v} \in \mathbb{Z}^3 : |\mathbf{v}|^2 \le 6\}$.
   - For $1 \le n_1 < n_2 \le 6$ with $a_1 = r_3(n_1) > 0, a_2 = r_3(n_2) > 0$ and $\sigma_0 = \frac{\log(a_2/a_1)}{\log(n_2/n_1)}$, since $n_2 / n_1 > 1$:
     $$\sigma_0 \le 1 \iff \frac{a_2}{a_1} \le \frac{n_2}{n_1} \iff a_2 n_1 \le a_1 n_2 \quad (\text{with } \sigma_0 = 1 \iff a_2 n_1 = a_1 n_2),$$
     $$\sigma_0 > \frac{3}{2} \iff \frac{a_2}{a_1} > \left(\frac{n_2}{n_1}\right)^{3/2} \iff a_2^2 n_1^3 > a_1^2 n_2^3.$$
   - Result: **11 pairs with $\sigma_0 \le 1$** (`(1,2)` equals $1$ exactly since $12 \times 1 = 6 \times 2$; 10 strictly $< 1$), **4 pairs with $\sigma_0 > 3/2$** (`(3,5), (3,6), (4,5), (4,6)`), and **0 pairs in $(1, 3/2]$**.
2. **Is the count $296 + 11 + 8 = 315$ in `ADDENDUM_3.md` right?** **Yes, 100% exact.**
   - Across the $21$ series $\times \binom{6}{2} = 315$ pairs of first 6 non-zero shells (`n = 2..7` for Leech since $a(1)=0$; `n = 1..6` for the other 20 series), tested against the Lean theorem `twoShell_zeros_on_beat_lattice` (`fo/lean/Harmonic/TwoShell.lean` lines 111–116, which requires `hr : 0 < r`, `hfd`, and `hR` on the entire half-plane `c.re - r <= z.re`):
     - **`296` pairs (`11` uncharged simple cubic with $\sigma_0 \le 1 < 3/2$; `15` Leech with $\sigma_0 < 12$; `270` across 18 Niemeier series with $\sigma_0 < 12$)**: Each series has a real simple pole at $z = 3/2$ or $z = 12$, which lies strictly inside $\operatorname{Re} z \ge \sigma_0 - r$ for every $r > 0$, making `hfd` / `hR` impossible for any analytic continuation of the series.
     - **`11` pairs (charged rock-salt with $\sigma_0 \le 1$)**: $f(s) = \sum_{n=1}^\infty (-1)^n r_3(n) n^{-s}$ is entire with $\sigma_a = 3/2$ exact. If $\|f - P\|_\infty \le \rho$ held on $\operatorname{Re} z \ge \sigma_0 - r$, then since $|P(z)| \le a_1 n_1^{-(\sigma_0 - r)} + a_2 n_2^{-(\sigma_0 - r)} < \infty$, $f$ would be bounded on $\operatorname{Re} z > \sigma_0 - r$, so by Bohr's 1913 theorem $\sigma_u \le \sigma_0 - r$ and $3/2 = \sigma_a \le \sigma_u + 1/2 \le \sigma_0 - r + 1/2 \implies \sigma_0 \ge 1 + r > 1$ (since $r > 0$), contradicting $\sigma_0 \le 1$.
     - **`8` pairs (`4` charged rock-salt + `4` simple cubic with $\sigma_0 > 3/2$)**: Excluded by Bohr's vertical-line mean on $\operatorname{Re} z = \sigma_0$ ($8q \ge 34.227 > 1$).
   - `ADDENDUM_3.md` accurately states the exact scope (`twoShell_zeros_on_beat_lattice` and first 6 non-zero shells; single-disc `twoShell_zero` and shells $> 6$ not covered).

---

# Consolidated Findings Table (With Severity & Reproducing Commands)

All paths below use `PY=$VENV_ARB/bin/python3`, `OUT=$OUT`, `FM=$FM`, `FO=$FO`.

| ID | Part | Severity | Finding | Command Showing It |
|---|---|---|---|---|
| **F1** | A | **Minor-Medium** *(controls only; certificate sound)* | `zc_cert.py` Control `C4` omits the Ewald *reciprocal* tail check promised by `prereg/ZC_all_x.md` line 30 (*"each tail bound against an actual remainder"*) and computes the real-space tail inline without calling `ewald_tail`. Consequently, mutants dropping `ewald_tail` (`A_M2a`), dropping tails in `certify`/Piece 3 (`A_M2c`), or flipping ZnS shell signs in $20 < r \le 30$ (`A_M3c`) pass all 25 controls (`exit 0`). | `taskset -c 4,5 nice -n 19 $PY -I $OUT/test_part_a_mutants.py` |
| **F2** | A | **Minor** *(controls only)* | `zc_cert.py` lines 141 & 143 (`C1`, `C2`) test `abs(float(df.mid()))` instead of rigorous ball upper bounds `hi(abs(df))` (benign at 200-bit precision where radii are $\sim 10^{-57}$). | `grep -n "df.mid()" $FM/experiments/ZC_all_x/zc_cert.py` |
| **F3** | B | **Minor-Medium** *(resolved by verifier)* | Five complex zeros used in `L3` ($h = 3, 6, 7, 8, 9$) relied on `n3_arb.py`, whose `seg_arg` drops endpoint radii and uses `float64` `atan2` without checking the $(-\infty, 0]$ branch cut (disclosed in `RESULT.md` line 46). Our `verify_part_b.py` recertifies all $h = 2..9$ zeros directly on $Z_h(s)$ in pure ball arithmetic (`bool(q.real > 0)` + `q.arg()`), confirming all 8 certificates hold. | `taskset -c 4,5 nice -n 19 $PY -I $OUT/verify_part_b.py` |
| **F4** | B | **Minor-Medium** *(controls & exit code)* | In `landau.py`, dropping the Deligne tail in `Lreal` (`B_M2`) or truncating the box cover at `right = 11.55` (`B_M3a`) passes all 4 controls (`C1`–`C4`, because `b.rad = 1.83e-14` in `C1` exceeds the signed remainder `5.01e-15`), and `sys.exit(1 if fails else 0)` on line 97 exits with code `0` even when `L3-a` fails (`MANQUEE`, `B_M3b`). | `taskset -c 4,5 nice -n 19 $PY -I $OUT/test_part_b_mutants.py` |
| **F5** | B | **Minor** | Off-by-one in `landau.py` line 34 (`C4`): `for n in range(1, NL)` with `NL = 4000` checks $1 \le n \le 3999$, whereas the check label, `PREREG.md` line 38, and `RESULT.md` line 40 state $n \le 4000$ / *"jusqu'à 4 000"* (`a_h(4000) >= 3.98e41 > 0` confirmed independently). | `grep -n "range(1, NL)" $FO/experiments/L3_landau/landau.py` |
| **F6** | B | **Minor** | `PREREG.md` omits two short justifications needed for complete self-containment: (i) $L(\Delta, s) \neq 0$ on $\operatorname{Re} s \ge 11$ ($|L(\Delta,s) - 1| < 0.02 < 1$), needed so zeros of $G - w_h$ equal zeros of $Z_h$; (ii) $|L(\Delta,\sigma)| \le \zeta(\sigma - \frac{11}{2})^2 < 1.08$ on $[11.999, 12)$ and why the $s=0$ pole of $\frac{1}{s Z_h(s)}$ does not affect $\sigma_c \ge \operatorname{Re}\rho > 11$. | `cat $FO/experiments/L3_landau/PREREG.md` |
| **F7** | B | **Minor** | In `fo/experiments/L3_landau/RESULT.md` line 26, *"le zéro complexe décroît"* holds for $h \ge 6$ (hence on $h \ge 10$), not across $h = 4..6$ (`11.5038 < 11.5381 < 11.5386`); line 11 should say *"certifiés **du dépôt**"*; and `out/landau.txt` line 6 header `(source)` omits printing the source file (all 18 come from `B8`). | `cat $FO/experiments/L3_landau/out/landau.txt` |
| **F8** | A, B, Add | **Info** *(confirmed)* | Deterministic reruns of `zc_cert.py`, `landau.py`, and `b4_exact.py` all exit `0` and reproduce `zc_output.txt`, `out/landau.txt`, and `out/b4_exact.txt` byte-for-byte (`0` bytes diff). All 315 pair exclusions (`296 + 11 + 8 = 315`) hold rigorously. | `diff -u $FM/experiments/ZC_all_x/zc_output.txt $OUT/zc_rerun_output.txt` |

---

# What Was Not Checked

1. **Upstream Article 4 (`Track W`) full box rerun**: In Part A, the transitive inequalities `CsCl < NaCl < ZnS` and `CsCl < NaCl < CuAu` in *"What follows"* rely on Article 4's certificate (`experiments/W_valency_followup/w1_certificate_v2.py`) for `CsCl < NaCl` across all $x \ge 0$. We audited `w1_certificate_v2.py`'s code and verified `D(0)` and `D(1)` via `C7` and 1D Jacobi-theta integrals, but did not re-run the full 8,000-box execution of `w1_certificate_v2.py` in this session.
2. **Comparisons outside `ZC-1` and `ZC-2`**: We did not certify $e_{\mathrm{CuAu}}(x) - e_{\mathrm{ZnS}}(x)$ for all $x \ge 0$ (whose $r = 1$ constant shells cancel), equal-density comparisons for all $x \ge 0$, tetragonal $c/a \neq 1$ relaxations of CuAu, conditionally convergent inverse powers $1 < p \le 3$, non-lattice configurations, finite-size cores, or $T > 0$ free energies.
3. **Complex zeros of $Z_h(s)$ for $h \ge 10$ and heights $t > 2000$**: In Part B, we recertified all 8 complex zeros used by the positive theorem `L3-a` ($h = 2..9$), and did not recertify the 10 complex zeros for $h \ge 10$ (where `L3-b` makes no positive oscillation claim) or scan $t > 2000$. Nor did we compute an effective Skewes upper bound for the second sign change of $M_L(x)$ at $h = 9$.
4. **Lean recompilation of `TwoShell.lean` & shells beyond the 6th**: For `ADDENDUM_3.md`, we inspected `fo/lean/Harmonic/TwoShell.lean` directly to verify the exact formal hypotheses of `twoShell_zeros_on_beat_lattice` (`hr : 0 < r`, half-plane `hfd` and `hR`), without recompiling the Lean library in this session or testing shell pairs beyond the first 6 non-zero shells.
5. **External literature / network**: Per hard rules (`no network`), no web or bibliographic database searches were performed.
