# Independent Cross-Model Verification Report — Tracks M and E

- **Repository branch under review**: `agora/agy/verify-M-E` at commit `0ba0735`
- **Frozen preregistrations verified (`sha256sum -c`)**: `<repo>/prereg/SHA256_2026-12-23.txt` — all 5 files `OK` (`<repo>/prereg/M_moebius_zeros.md`, `<repo>/prereg/E_real_axis_sign.md`, and sibling brief files untouched)
- **Tier governance**: No tier is set by an AI. Nothing in this report proposes or sets any tier above what the producer proposed (`X` / `C at best` in Track M; `B proposed` / `L proposed` in Track E).

---

## 1. Summary Table of Claims and Verdicts

Verdict vocabulary restricted to: `confirmed`, `partly confirmed`, `discrepancy`, `not run`.

| Claim | Producer value | Your value | Gap | Verdict |
|---|---|---|---|---|
| **M-count**: lattice points $\|x\|^2 \le 10^7$ | `132461190717` | `132461190717` (exact integer) | `0` | confirmed |
| **M-zeros**: nonzero $b_n$ for $n \le 2000$ | `1891` (`109` exact zeros; $b_{1887}=0$, float `-1.480e-15`) | `1891` nonzero, `109` exact zeros ($358,367$ exact zeros for $n \le 10^7$) | `0` (worst rel. gap on $n \le 2000$: `7.731e-15` at $n=936$) | confirmed |
| **M-$A(N)$**: $A(10^6)$ and $A(10^7)$ | `3.435862578323e10` ($10^6$); `3.050950965337e12` (`3.050950965e12` in `RESULT.md`) | `34358625783.23072...` ($10^6$); exact rational $\frac{1723357333933040316608820}{564859072962} = 3050950965337.466...$ ($10^7$) | rel. `2.10e-14` ($10^6$), `1.53e-13` ($10^7$; print rounding only; max `4.27e-13` across all 55 grid rows) | confirmed |
| **M-max**: $\max_{n \le 10^7} \|b_n\|$ | `1.064616e10` (`1.06e10` in `RESULT.md`) at $n = 9,175,040$ | exact $\frac{31938470912}{3} = 10646156970.\overline{6}$ at $n = 9,175,040$ | `3.03e+03` (`2.8e-7` rel. vs 7-digit print) | confirmed |
| **M1**: $p(10^7) \in [1.70, 2.24]$ and decade slopes $p(10^3..10^7)$ | `1.938927`, `1.963294`, `1.950481`, `1.948377`, `1.948399` (**held**, tier `X` proposed) | `1.93892727`, `1.96329425`, `1.95048137`, `1.94837675`, `1.94839944` (from exact rational $A(N)$ in 256-bit Arb) | $\le 4.42 \times 10^{-7}$ on decade points | confirmed |
| **M-grid**: "8 points per decade" and $p(n) = \log_{10}(A(n)/A(n/10))$ in `out/run_nacl_1e7.txt` | header claims $p(n) = \log_{10}(A(n)/A(n/10))$ on 8 pts/decade (`p(18) = 2.120208`, `p(10) = -`) | `[1,10]` has 6 pts after deduplication; `i-8` shifts indices so row $n=18$ computes $\log_{10}(A(18)/A(1))$ (ratio 18, not 10) and $p(10) = 1.642355$ is omitted | `0.478` index-shift artifact at $n=18$; `0` on all $10^k$ ($k \ge 2$) | discrepancy |
| **M2**: $\|Z(2.5)\sum_{n \le 10^6} b_n n^{-2.5} - 1\| < 10^{-3}$ | `3.8e-6` at $10^6$ (`5.1e-7` at $10^7$), **held** | `3.78888177e-6` at $10^6$ (`5.10614240e-7` at $10^7$) via Bessel-$K$ & shifted-Ewald $Z(2.5) = -4.378601149933441103$ and 106-bit DD exact-$b_n$ sums | `< 7e-15` on $B(N)$, matches 2-digit quote | confirmed |
| **M3**: partial products at $s = 1.6$ ($N = 10^5, 10^6, 10^7$) differ by $> 0.1$ | `1.611`, `0.215`, `1.883`, **held** | `1.61107244`, `0.21524061`, `1.88323196` (pairwise gaps `1.396`, `1.668`, `0.272`, all $> 0.1$) | `< 3e-14` on $B(N)$, matches 3-decimal quote | confirmed |
| **M4**: order of slopes $p(10^7)$ across ZnS $\le$ NaCl $\le$ CsCl | not computed ("not executable as preregistered") | $c_1 = c_2 = 0$ for CsCl ($c_3=-8$) and ZnS ($c_3=-4$); $b_1 = 1/c_1$ undefined; rescaling $\|x\|^2/3$ yields non-integer general Dirichlet series on $\{k/3^j\}$ | `0` (correctly not run without amendment) | confirmed |
| **M-HW**: Hewitt–Williamson theorem & conditional conjecture near $1.95$ | conjecture clearly flagged; line 32 states $\sigma_a(1/Z)$ is "the least $\sigma$ such that $\|Z\|$ is bounded below on $\operatorname{Re} s \ge \sigma$" | conjecture wording confirmed; application to $Z_{\text{NaCl}}$ ($\sigma > 3/2$) valid, but general statement in line 32 writes "least" for "infimum", omits "by a positive constant", and drops $\sigma \ge \sigma_a(Z)$ | wording imprecision in general theorem only | partly confirmed |
| **E1**: $Z_{\text{NaCl}}(\sigma) < 0$ on $[0.55, 2.24]$ | certified negative on 170 boxes, max upper bound `-1.78714225...` (`-1.7871`), exit `0` (**held**, `B proposed`) | re-run exit `0` (170 boxes, max UB `-1.78714225...`); 61-pt independent Ewald($\lambda=1.37$) & 1D-Theta($\lambda=0.73$) grid strictly negative (`[-4.1242795, -1.8251954]`) | max point gap `5.04e-27` vs Arb; `1.2e-35` between our 2 methods | confirmed |
| **E2 (CsCl)**: $Z_{\text{CsCl}}(\sigma) < 0$ on $[0.55, 2.310]$ | certified negative on 177 boxes, max upper bound `-0.32823264...` (`-0.3282`), exit `0` (**held**, `B proposed`) | re-run exit `0` (177 boxes, max UB `-0.32823264...`); 61-pt independent Ewald($\lambda=1.37$, primitive $P=2$) & 1D-Theta($\lambda=0.73$) grid strictly negative (`[-1.0070415, -0.34998038]`) | max point gap `1.29e-26` vs Arb; `2.03e-35` between our 2 methods | confirmed |
| **E2 (ZnS)**: $Z_{\text{ZnS}}(\sigma) < 0$ on $[0.55, 2.200]$ | certified negative on 166 boxes, max upper bound `-0.26595332...` (`-0.2660`), exit `0` (**held**, `B proposed`) | re-run exit `0` (166 boxes, max UB `-0.26595332...`); 61-pt independent Ewald($\lambda=1.37$) & 1D-Theta($\lambda=0.73$) grid strictly negative (`[-0.92926263, -0.28819870]`) | max point gap `5.71e-27` vs Arb; `2.9e-35` between our 2 methods | confirmed |
| **E-extra**: $Z_X(\sigma) < 0$ on $[0.501, 0.55]$ (outside prereg) | 5 boxes each, max UB `-1.7101`, `-0.9714`, `-0.8947`, exit `0` | re-run exit `0` on all 3 crystals, identical 5 boxes and upper bounds | `0` | confirmed |
| **E-crystals & Madelung**: crystal charge functions & $-\text{fac}\cdot Z_X(1/2)$ | gaps `9.36e-18` (NaCl), `1.60e-15` (CsCl), `5.76e-16` (ZnS), all $< 10^{-9}$ | crystallography confirmed (rock salt $P=2$; CsCl B2 doubled coords; ZnS B3 tetrahedral non-centrosymmetric doubled coords); Madelung gaps reproduced | `0` | confirmed |
| **E-proofs**: monotonicity of $E(a,x)$ and tail bounds `2` and `1700` | Proofs 1, 2, 3 in `RESULT.md` (`L proposed`) | Proofs 1 & 3 exact (`638.84 < 640 < 1700`); Proof 2 final bound `2(N+1)^{3/2}e^{-\pi N}` valid ($>160\times$ margin), but intermediate written step `1.07 * 16.5 * exp(-pi) < 0.76` is `0.76294 > 0.76` | `+0.00294` slip in intermediate display step of Proof 2 | partly confirmed |
| **E-controls**: `controls.py` and negative controls (`plant:1.3`, `drop_pole`, `flip2`) | `controls.py` exit `0`; `plant:1.3` exit `1`; `drop_pole` exit `1`; `flip2` exit `0` on sign, caught on value | all exit codes and numerical outputs reproduced; 2 of our 3 custom mutants (`zero_shells_ge8`, `unsound_point_hull`) survive `controls.py` due to `1e-9`/`5e-3` tolerances and prefactor ball widening | `0` on producer runs; control coverage limitations documented | confirmed |
| **Article 1 upstream certificates** (complex zero `1.7521 + 9.4165i`; Bohr-torus half-planes `2.24, 2.310, 2.200`) | quoted from Article 1 | upstream repository certifier not re-run in this audit | — | not run |

---

## 2. Track M — Detailed Verification

### 2.1 Independent Exact Rational Recomputation of $b_n$ to $N = 10^7$
In `<repo>/verify_agy_ME/rust_moebius_exact/src/main.rs`, we wrote a standalone Rust verifier independent of `<repo>/experiments/M_moebius_zeros/rust/src/main.rs`:
1. **Shell counts $r_3(n)$**: Computed by enumerating sorted integer triples $0 \le x \le y \le z$ with $x^2 + y^2 + z^2 \le N$ and applying exact octahedral symmetry weights (`1, 6, 12, 24, 8, 24, 48`), rather than the producer's 2D-to-3D square convolution.
2. **Exact rational arithmetic to $N = 10^7$**: Because $r_3(d)$ is even for every $d \ge 1$ and $c_1 = -6$, scaling $b_n$ by $2 \cdot 3^{\Omega(n)+1}$ (where $\Omega(n)$ is the prime-factor multiplicity computed via a smallest-prime-factor sieve) yields an **exact integer** $u_n = 2 \cdot 3^{\Omega(n)+1} b_n \in \mathbb{Z}$ obeying the pure integer recurrence
   $$u_1 = -1, \qquad u_n = \sum_{d \mid n,\, d \ge 2} \left(\frac{c_d}{2} \cdot 3^{\Omega(d)-1}\right) u_{n/d} \quad (n \ge 2).$$
   For $n \le 10^7$, $\max \Omega(n) = 23$, so every $b_n$ has common denominator $D = 2 \cdot 3^{24} = 564,859,072,962$, and every term fits comfortably in signed 128-bit integers (`i128` with `overflow-checks = true` and explicit `.checked_mul`/`.checked_add`, plus a direct convolution assertion $\sum_{d \mid n} c_d b_{n/d} = 0$ for all $2 \le n \le 5000$).
3. **Comparison with producer outputs (`<repo>/verify_agy_ME/track_m_verification_out.txt`)**:
   - The producer's double-precision Neumaier summation remained accurate to ~13–14 digits all the way to $N = 10^7$ (eliminating the unbounded-rounding concern noted in `<repo>/experiments/M_moebius_zeros/RESULT.md`):

| $N$ | Producer $A(N)$ | Exact $A(N)$ (256-bit Arb from exact `i128` rational) | Rel. gap | Producer $p(N)$ | Exact $p(N)$ | Abs. gap |
|---|---|---|---|---|---|---|
| `1e2` | `5.431954732510e2` | `543.1954732510288` | `5.30e-14` | `1.870753` | `1.870752806` | `1.94e-7` |
| `1e3` | `4.719363328761e4` | `47193.63328760860` | `2.97e-14` | `1.938927` | `1.938927272` | `2.72e-7` |
| `1e4` | `4.336882552939e6` | `4336882.552939084` | `1.95e-14` | `1.963294` | `1.963294248` | `2.48e-7` |
| `1e5` | `3.869537282242e8` | `386953728.2242177` | `4.59e-14` | `1.950481` | `1.950481374` | `3.74e-7` |
| `1e6` | `3.435862578323e10` | `34358625783.23072` | `2.10e-14` | `1.948377` | `1.948376750` | `2.50e-7` |
| `1e7` | `3.050950965337e12` | `3050950965337.466` | `1.53e-13` | `1.948399` | `1.948399442` | `4.42e-7` |

   - Across all 55 printed grid points, the maximum relative gap between the producer's printed 13-digit $A(N)$ and the exact rational value is `4.270e-13` (at $N = 562,341$), and the maximum discrepancy against the printed 6-decimal `p(N)` column (comparing the same formula `log10(a_at[i]/a_at[i-8])`) is `4.709e-7` (at $N = 75$) — both purely print-format rounding.

### 2.2 Independent Verification of M2 and M3
We computed $Z_{\text{NaCl}}(s)$ independently in `<repo>/verify_agy_ME/verify_track_m.py` by two non-quadrature methods:
1. **Benson–Mackenzie 1D-Poisson Bessel-$K$ expansion** (`mpmath`, 50 digits):
   $$Z_{\text{NaCl}}(s) = -2(1 - 2^{1-2s})\zeta(2s) + \frac{4\pi^s}{\Gamma(s)} \sum_{n=1}^\infty (-1)^n r_2(n) \sum_{m=0}^\infty \left(\frac{2m+1}{2\sqrt{n}}\right)^{s-1/2} K_{s-1/2}\!\left(\pi(2m+1)\sqrt{n}\right).$$
2. **Shifted-split Ewald expansion** in 256-bit Arb at $\lambda = 0.73$ and $\lambda = 1.37$ (agreeing with each other to $\le 2.8 \times 10^{-58}$ and with the Bessel-$K$ series to $\le 7.6 \times 10^{-18}$ at `max_arg = 45`).

Combining $Z_{\text{NaCl}}(2.5) = -4.378601149933441102934...$ and $Z_{\text{NaCl}}(1.6) = -3.371909383770362324648...$ with 106-bit double-double (`DD`, Newton-refined $n^{-5/2}$ and $n^{-8/5}$) partial sums $B(N) = \sum_{n \le N} b_n n^{-s}$ computed directly from our exact rational $b_n$:
- **M2 ($s = 2.5$)**: $B(10^6) = -0.228382576278597933$ (producer `-0.2283825762786`, diff `2.07e-15`), giving $|Z(2.5)B(10^6) - 1| = 3.78888177 \times 10^{-6} < 10^{-3}$ (**confirmed**; at $10^7$, $5.10614240 \times 10^{-7}$).
- **M3 ($s = 1.6$)**: $Z(1.6) B(N)$ at $N = 10^5, 10^6, 10^7$ gives `1.61107243778`, `0.215240609859`, and `1.88323196381` (producer `1.611`, `0.215`, `1.883`), with pairwise differences `1.39583`, `1.66799`, `0.27216`, all $> 0.1$ (**confirmed**).

### 2.3 Judgment on the Amendment of `check_exact.py` (`LOG.md` Item 2)
**Verdict: Acceptable.**
- Among $1 \le n \le 2000$, exactly 109 coefficients satisfy $b_n = 0$ (`nonzero = 1891`). For 108 of those 109 indices, every divisor product vanishes identically so `f64` gives `0.0`. At $n = 1887 = 3 \times 17 \times 37$, however, five nonzero rational products cancel nontrivially:
  $$c_3 b_{629} + c_{17} b_{111} + c_{37} b_{51} + c_{51} b_{37} + c_{629} b_3 = -\frac{32}{3} + \frac{256}{3} + \frac{160}{3} - 32 - 96 = 128 - 128 = 0.$$
  In IEEE-754 `f64`, summing non-dyadic thirds of size $\sim 10^2$ leaves an unavoidable rounding residue of `-1.480e-15`.
- Because relative error $|v - b_n|/|b_n|$ is undefined when $b_n = 0$, the preregistered check could not be evaluated at $n = 1887$ without specifying a zero-case rule. Preserving `<repo>/experiments/M_moebius_zeros/out/check_exact_trial_v1.txt`, logging the failure before the $10^7$ run, and requiring $|v| < 10^{-10} \min_{m \le 2000,\, b_m \neq 0} |b_m| = \frac{1}{6} \times 10^{-10} \approx 1.67 \times 10^{-11}$ is legitimate and conservative at $N = 2000$ (note: for larger $N$ where cancelling summands exceed $10^6$, the zero tolerance would need to scale with $\sum_{d \mid n, d \ge 2} |c_d b_{n/d}| / |c_1|$ rather than $\min |b_m|$).

### 2.4 Line-by-Line Audit of Track M `RESULT.md`, Conjecture Wording, and Hewitt–Williamson
1. **Conjecture wording**: Yes — in `<repo>/experiments/M_moebius_zeros/RESULT.md` (lines 33–38), *"the certified half-plane 2.24 of article 1 would not be sharp"* (and *"ne serait pas optimal"* in `<repo>/RAPPORT.md`) is explicitly framed as a conditional conjecture and nothing more (*"If p(N) converges to about 1.95 — **which a finite computation cannot establish** ... This is a conjecture read off a float computation (tier X at best), not a result"*). Note also that if $p(N) \to \alpha > 0$, then $\lim_{N \to \infty} (\log A(N)/\log N) = \alpha$ indeed equals $\sigma_a(1/Z)$ by Hardy–Riesz Theorem 7.
2. **Hewitt–Williamson (1957) usage**: Hewitt and Williamson (*Proc. Amer. Math. Soc.* 8, 1957, 863–868) prove that for an ordinary Dirichlet series $f(s) = \sum_{n=1}^\infty a_n n^{-s}$ with $\sum_{n=1}^\infty |a_n| < \infty$, $1/f$ has an absolutely convergent ordinary Dirichlet series on $\operatorname{Re} s \ge 0$ if and only if $\inf_{\operatorname{Re} s \ge 0} |f(s)| > 0$. By shifting $s \mapsto s + \sigma$, **for $\sigma \ge \sigma_a(Z)$ where $\sum |c_n| n^{-\sigma} < \infty$**, the equivalence holds (note that $\inf_{\operatorname{Re} s \ge \sigma} |Z(s)| > 0$ automatically forces $|c_1| = \lim_{\operatorname{Re} s \to +\infty} |Z(s)| > 0$).
   - Every deduction applied to $Z_{\text{NaCl}}$ in Track M is **valid**, because $\sigma_a(Z_{\text{NaCl}}) = 3/2 = 1.5$ and Article 1's zero at $\operatorname{Re}\rho = 1.7521 > 1.5$ confines $\sigma_a(1/Z_{\text{NaCl}})$ to $[1.7521, 2.24] \subset (3/2, \infty)$ (likewise $m = 2\sigma \le 3.50 < 2 \times 1.752097 = 3.5042$ and $m \ge 4.48 = 2 \times 2.24$ are valid).
   - However, the general statement in `RESULT.md` line 32 (*"the abscissa of absolute convergence of 1/Z is the least sigma such that |Z| is bounded below on Re s >= sigma"*) has three wording defects listed in Section 4 below ("least" instead of "infimum"; omitting "by a positive constant"; and omitting $\sigma \ge \sigma_a(Z)$, which fails in general: by Bohr / Bohnenblust–Hille, there exist Dirichlet series $h(s)$ bounded by $1$ on $\operatorname{Re} s \ge 1.1$ with $\sigma_a(h) = 1.5$, so $f(s) = 2 + h(s)$ satisfies $|f(s)| \ge 1$ on $\operatorname{Re} s \ge 1.1$ yet $\sigma_a(1/f) = 1.5 > 1.1$, because if $\sigma_a(1/f) < 1.5$ then applying Hewitt–Williamson to $1/f$ at $\sigma \in (1.1, 1.5)$ would force $\sigma_a(f) \le \sigma < 1.5$).

### 2.5 Is M4 Really Not Executable as Preregistered?
**Yes, confirmed.** In doubled integer coordinates ($n = |x|^2 \in \mathbb{Z}_{\ge 1}$), CsCl has $c_1 = c_2 = 0, c_3 = -8$ and zinc blende has $c_1 = c_2 = 0, c_3 = -4$, so the frozen definition $b_1 = 1/c_1$ divides by zero (no ordinary Dirichlet series can invert $O(3^{-\sigma})$). Even if one rescaled nearest-neighbor distance to unity ($n' = |x|^2 / 3$), the shell radii become non-integer rationals $m/3$ ($1, 4/3, 8/3, 3, 11/3, \dots$ for CsCl; $1, 8/3, 11/3, 4, \dots$ for ZnS), whose formal reciprocal is a *general* Dirichlet series supported on the dense multiplicative monoid $\{k / 3^j\} \subset \mathbb{Q}_{>0}$, so $\sum_{n \le 10^7} |b_n|$ over integers is still undefined without a dated amendment defining a new indexation and cutoff.

---

## 3. Track E — Detailed Verification

### 3.1 Independent 61-Point Grid Evaluation Across the Three Crystals
In `<repo>/verify_agy_ME/verify_track_e_grid.py` (`mpmath` at 35 decimal digits), we recomputed $Z_X(\sigma)$ on 61 rational points of each preregistered interval (60 evenly spaced points from start to end plus $\sigma = 3/2$ explicitly) using **two** methods different from the producer's `t = 1` 3D Arb evaluator:
- **Method A (all 61 points $\times$ 3 crystals = 183 evaluations)**: Generalized Ewald / incomplete-gamma summation with a **different splitting parameter $\lambda = 1.37 \neq 1$**, and built from crystallographic basis vectors using the **minimal primitive period $P = 2$** for CsCl (rather than the producer's $P = 4$ supercell).
- **Method B (7 representative points $\times$ 3 crystals = 21 evaluations, including both endpoints and $\sigma = 3/2$)**: Pure **1D Jacobi-theta Mellin integral quadrature** (`mpmath.quad`) split at $\lambda = 0.73$, using no 3D shell tables $a(n)$ or $D(m)$ at all, via the exact 1D identities
  $$\Theta_{\text{NaCl}}(t) = \vartheta_4(t)^3, \quad \Theta_{\text{CsCl}}(t) = \vartheta_3(4t)^3 - \vartheta_2(4t)^3, \quad \Theta_{\text{ZnS}}(t) = \tfrac{1}{2}\!\left(\vartheta_3(4t)^3 + \vartheta_4(4t)^3 - \vartheta_2(4t)^3\right)$$
  and their 1D Jacobi modular transforms on $(0, \lambda)$.

Across all 61 points on each interval, $Z_X(\sigma) < 0$ holds strictly (`Ew(1.37)` and `1D-Theta(0.73)` agree to $\le 2.9 \times 10^{-35}$, and agree with `Zfun` imported from `<repo>/experiments/E_real_axis_sign/sign_real_axis.py` to $\le 1.29 \times 10^{-26}$):

| Crystal | $\sigma$ | Our `Ew(1.37)` (`mpmath`) | Our `1D-Theta(0.73)` (`mpmath`) | Producer `Zfun` midpoint (110-bit Arb) | $\| \text{Ours} - \text{Prod} \|$ |
|---|---|---|---|---|---|
| `nacl` | `0.55000` (`11/20`) | `-1.82519535211137878` | `-1.82519535211137878` | `-1.82519535211137878` | `1.36e-31` |
| `nacl` | `0.83644` (`987/1180`) | `-2.26965818825668340` | `-2.26965818825668340` | `-2.26965818825668340` | `9.78e-31` |
| `nacl` | `1.18017` (`6963/5900`) | `-2.78749829986313252` | `-2.78749829986313252` | `-2.78749829986313252` | `3.76e-29` |
| `nacl` | `1.50000` (`3/2`) | `-3.23862476605177710` | `-3.23862476605177710` | `-3.23862476605177710` | `5.04e-27` |
| `nacl` | `1.72441` (`5087/2950`) | `-3.53203433968396710` | `-3.53203433968396710` | `-3.53203433968396710` | `5.84e-29` |
| `nacl` | `2.01085` (`2966/1475`) | `-3.87551614491672477` | `-3.87551614491672477` | `-3.87551614491672477` | `7.88e-29` |
| `nacl` | `2.24000` (`56/25`) | `-4.12427949655793896` | `-4.12427949655793896` | `-4.12427949655793896` | `7.27e-29` |
| `cscl` | `0.55000` (`11/20`) | `-1.00704152403145888` | `-1.00704152403145888` | `-1.00704152403145888` | `3.80e-32` |
| `cscl` | `0.84831` (`1001/1180`) | `-0.915149101455616978` | `-0.915149101455616978` | `-0.915149101455616978` | `1.07e-31` |
| `cscl` | `1.20627` (`7117/5900`) | `-0.768940299847744347` | `-0.768940299847744347` | `-0.768940299847744347` | `2.85e-30` |
| `cscl` | `1.50000` (`3/2`) | `-0.642940857350307240` | `-0.642940857350307240` | `-0.642940857350307240` | `1.29e-26` |
| `cscl` | `1.77305` (`10461/5900`) | `-0.532273884090896937` | `-0.532273884090896937` | `-0.532273884090896937` | `2.14e-29` |
| `cscl` | `2.07136` (`12221/5900`) | `-0.424531181588918003` | `-0.424531181588918003` | `-0.424531181588918003` | `8.39e-28` |
| `cscl` | `2.31000` (`231/100`) | `-0.349980378994920108` | `-0.349980378994920108` | `-0.349980378994920108` | `2.96e-27` |
| `zns` | `0.55000` (`11/20`) | `-0.929262631895618519` | `-0.929262631895618519` | `-0.929262631895618519` | `4.19e-32` |
| `zns` | `0.82966` (`979/1180`) | `-0.818618583681217935` | `-0.818618583681217935` | `-0.818618583681217935` | `3.61e-31` |
| `zns` | `1.16525` (`275/236`) | `-0.668196311216437440` | `-0.668196311216437440` | `-0.668196311216437440` | `3.86e-30` |
| `zns` | `1.50000` (`3/2`) | `-0.523884476553389688` | `-0.523884476553389688` | `-0.523884476553389688` | `5.71e-27` |
| `zns` | `1.69661` (`1001/590`) | `-0.447538267464833252` | `-0.447538267464833252` | `-0.447538267464833252` | `4.73e-29` |
| `zns` | `1.97627` (`583/295`) | `-0.352469762635825049` | `-0.352469762635825049` | `-0.352469762635825049` | `2.72e-29` |
| `zns` | `2.20000` (`11/5`) | `-0.288198700822330800` | `-0.288198700822330800` | `-0.288198700822330800` | `2.17e-28` |

### 3.2 Audit of the Three Short Proofs and Crystal Charge Functions
1. **Proof 1 (monotonicity of $E(a, x) = x^{-a}\Gamma(a, x)$ in $a$ & `arb.lower()`/`upper()`)**:
   - For all $x > 0$ and all real $a \in \mathbb{R}$ (including $a = 3/2 - s \in [-1, 0]$), $\Gamma(a, x) = \int_x^\infty t^{a-1} e^{-t}\,dt = x^a \int_1^\infty u^{a-1} e^{-xu}\,du$ is entire in $a$, and since $\log u > 0$ on $(1, \infty)$, $E(a, x)$ is strictly increasing in $a$.
   - Verified directly in `python-flint` 0.9.0: `a.lower()` and `a.upper()` return exact dyadic `arb` numbers (`rad() == 0`) rounded outward (`lo <= a <= hi`), and `x.gamma_upper(arb(0))` evaluates cleanly at $a = 0$ (`s = 3/2`) with radius $\sim 10^{-32}$. Evaluating $E(\text{lo}, x)$ and $E(\text{hi}, x)$ on the Arb ball `x` and forming `(L + U)/2 + arb(0, 1)*(U - L)/2` rigorously encloses $\{E(a', x') : a' \in a, x' \in x\}$.
2. **Proof 2 (first sum tail bound with constant `2`)**:
   - $|a(n)| \le r_3(n) \le (2\sqrt{n}+1)^3 \le 27 n^{3/2}$ ($n \ge 1$): true.
   - For $s \le 5/2$ and $u \ge 1$: $u^{s-1} \le u^{3/2} \le e^{3(u-1)/2} \implies E(s, x) \le e^{-x}/(x - 3/2)$ for $x > 3/2$: true.
   - For $x = \pi n$ ($n \ge 1$): $\pi n - 3/2 \ge (\pi - 3/2)n$, and $\frac{27}{\pi - 3/2} = 16.4474420259... < 16.5$: true.
   - Successive-term ratio $\sqrt{(n+1)/n}\, e^{-\pi}$ is $\le \sqrt{2} e^{-\pi} = 0.0611137... < 0.062$ for all $n \ge 1$ (and $0.0435667 < 0.062$ for $n \ge 61$), with $\frac{1}{1 - 0.062} = 1.066098... < 1.07$: true.
   - **Arithmetic slip in intermediate displayed step**: `RESULT.md` line 39 states `1.07 x 16.5 x exp(-pi) (N+1)^(1/2) exp(-pi N) < 0.76 (N+1)^(1/2) exp(-pi N)`, whereas literally $1.07 \times 16.5 \times e^{-\pi} = 0.7629417269... > 0.76$ (the unrounded product is $0.757023 < 0.76$ for $n \ge 1$ and $0.743134 < 0.76$ for $n \ge 61$). Because both $0.757$ and $0.763$ are $< 2$, and $(N+1)^{1/2} \le (N+1)^{3/2}$ gives an additional factor of $N + 1 = 61$, **the bound actually used in the code, $2(N+1)^{3/2} e^{-\pi N}$, is strictly valid with a safety margin exceeding $160\times$**.
3. **Proof 3 (second sum tail bound with constant `1700`)**:
   - Every inequality holds strictly as written: $|D(m)| \le 27 m^{3/2} P^3$; for $s \ge 1/2$, $a = 3/2 - s \le 1 \implies E(a, x) \le e^{-x}/x$; $\frac{27 \times 16}{\pi} = 137.50987083... < 137.6$ for $P \le 4$; for $m \ge 401$, $\sqrt{402/401}\, e^{-\pi/16} = 0.82274891... < 0.823$; $\frac{1}{1 - 0.823} = 5.6497175... < 5.65$; and $5.65 \times 137.6 \times e^{-\pi/16} = 638.84185... < 640 < 1700$.
   - Also verified: `float(err.upper()) * 1.0000001 >= err.upper()` holds strictly for all three runs (`2.646e-30` and `1.308e-79`, well above IEEE-754 float64 underflow `2.2e-308`, though writing `arb(0, err.upper())` directly would avoid float64 conversion altogether if $N$ were ever raised past $230$).
4. **Crystal charge functions (`charge()` in `sign_real_axis.py`)**:
   - **CsCl (`cscl`)**: Places $+1$ on $(2\mathbb{Z})^3$ and $-1$ on $(2\mathbb{Z}+1)^3$ (lattice constant $a_0 = 2$, nearest-neighbor distance $d_{\text{nn}} = \sqrt{3}$, shells $a(3) = -8, a(4) = +6, a(8) = +12$). Using period $P = 4$ with $M = 1600$ is a $2 \times 2 \times 2$ supercell of the primitive period $P = 2$ with $M = 400$ and produces the identical function $Z_{\text{CsCl}}(s)$ to 32 digits, reproducing $M_{\text{CsCl}} = -\sqrt{3} Z_{\text{CsCl}}(1/2) = 1.76267477307098840...$. **Confirmed right crystal.**
   - **Zinc blende (`zns`)**: Places $+1$ on the $a_0 = 4$ FCC sublattice $\{x \in (2\mathbb{Z})^3 : \frac{1}{2}(x_1+x_2+x_3) \equiv 0 \pmod 2\}$ (`(0,0,0), (0,2,2), (2,0,2), (2,2,0)`) and $-1$ on the $(\frac{1}{4},\frac{1}{4},\frac{1}{4})a_0$-shifted FCC sublattice (`(1,1,1), (1,3,3), (3,1,3), (3,3,1)` mod 4, regular tetrahedron of 4 anions at $d_{\text{nn}} = \sqrt{3}$, shells $a(3) = -4, a(8) = +12, a(11) = -12$, periodic for all signed coordinates in Python). Although individual structure factors $S(k)$ have nonzero imaginary parts because sphalerite is non-centrosymmetric, pairing $k$ with $-k$ cancels $\operatorname{Im} S(k)$ on every shell $|k|^2 = m$, and $-\sqrt{3} Z_{\text{ZnS}}(1/2) = 1.63805505338878942...$ matches the sphalerite Madelung constant. **Confirmed right crystal.**

### 3.3 Re-Run of `controls.py` and Certification Runs
Re-running `<repo>/experiments/E_real_axis_sign/controls.py` and all certification commands (`<repo>/verify_agy_ME/track_e_reruns_out.txt`) reproduced every number and exit code in `<repo>/experiments/E_real_axis_sign/out/run_all.txt`, `<repo>/experiments/E_real_axis_sign/out/run_extra_low_strip.txt`, and `RESULT.md`:
- `controls.py`: `CONTROLS AS EXPECTED`, exit `0`.
- `nacl 0.55 2.24` (170 boxes, max UB `-1.78714225...`), `cscl 0.55 2.310` (177 boxes, max UB `-0.32823264...`), `zns 0.55 2.200` (166 boxes, max UB `-0.26595332...`): all `Z < 0 CERTIFIED`, exit `0`.
- Extra low strip `[0.501, 0.55]` on `nacl`, `cscl`, `zns`: 5 boxes each, all exit `0`.
- Negative controls: `plant:1.3` on `[1.2, 1.4]` -> `NOT CERTIFIED`, exit `1`; `drop_pole` on `[0.55, 2.24]` -> `NOT CERTIFIED`, exit `1`; `flip2` on `[0.55, 2.24]` -> exit `0` on sign (max UB `-1.79493934...`), caught by value control in `controls.py` (transparently reported by the producer).

### 3.4 Judgment on the Two Code Amendments (`LOG.md` Items 4 and 5)
**Verdict: Acceptable; neither weakens the certificate.**
1. **Item 4 (monotone endpoint hull for $E(a, x)$ and widening domain assertion from `[0.5, 2.4]` to `[1/2, 5/2]`)**: Preserved the failed first run (`out/run_all_v1_FAILED.txt`), left all frozen thresholds and intervals untouched, replaced Flint's singular ball blow-up of `gamma_upper` across $a = 0$ ($s = 3/2$) by a provably sound monotone hull at exact endpoints, and re-proved Proof 2 up to $s = 5/2$ so the direct-sum control at $s = 12/5 = 2.4$ sits strictly inside $[1/2, 5/2]$.
2. **Item 5 (halting bisection on boxes with `z.lower() > 0`)**: When `certify` returns `0` (`not bad`), no box ever has `z.lower() > 0`, so the certificate path on certified negative runs is completely untouched; whenever `z.lower() > 0` occurs, the box is appended to `bad` and `sign_real_axis.py` still exits `1`. (It did introduce two minor diagnostic-label glitches when `bad` is non-empty; see Section 4.)

### 3.5 Literature Check (Track E Item 6)
We ran seven targeted literature queries across the mathematical and solid-state lattice-sum literature (*Borwein, Borwein & Taylor*, J. Math. Phys. 26, 1985, 2999; *Glasser & Zucker*, Theor. Chem. Adv. Perspect. 5, 1980, 67; *Borwein, Glasser, McPhedran, Wan & Zucker*, *Lattice Sums Then and Now*, 2013; *Crandall*, Exp. Math. 8, 1999, 1; *Burrows, Cooper & Schwerdtfeger*, Proc. R. Soc. A 478, 2022, 20220334 / `arXiv:2202.01392`; *Bétermin & Knüpfer*, J. Nonlinear Sci. 28, 2018, 1629 / `arXiv:1704.02887`; *Bétermin, Faulhuber & Knüpfer*, 2021):
- **Rock salt (`nacl`)**: The integral representation $\pi^{-s}\Gamma(s) Z_{\text{NaCl}}(s) = \int_0^\infty t^{s-1}(\vartheta_4(t)^3 - 1)\,dt$ for $\operatorname{Re} s > 0$ is standard in Zucker / Borwein / Burrows–Cooper–Schwerdtfeger, and together with Jacobi's triple product $\vartheta_4(t) = \prod_{k=1}^\infty (1 - q^{2k})(1 - q^{2k-1})^2 \in (0, 1)$ ($q = e^{-\pi t} \in (0, 1)$) it immediately implies $\vartheta_4(t)^3 - 1 < 0$ for all $t > 0$ and hence $Z_{\text{NaCl}}(\sigma) < 0$ for all real $\sigma > 0$ (consistent also with Bétermin & Knüpfer 2018 proving rock-salt minimizes completely monotone / inverse-power energies among periodic neutral $\pm 1$ configurations on $\mathbb{Z}^3$). However, none of the queried sources states this sign theorem explicitly as a standalone proposition on $[0.55, 2.24]$.
- **CsCl and zinc blende**: No published statement establishing $Z_{\text{CsCl}}(\sigma) < 0$ on $[0.55, 2.310]$ or $Z_{\text{ZnS}}(\sigma) < 0$ on $[0.55, 2.200]$ was found. Thus the producer's assessment in `<repo>/docs/LITERATURE_2026-12-23.md` §3 is confirmed.

---

## 4. List of Wording and Diagnostic Problems Found

1. **Track M — Grid deduplication shifts the 1-decade index in `<repo>/experiments/M_moebius_zeros/rust/src/main.rs` (lines 47–53) and `<repo>/experiments/M_moebius_zeros/out/run_nacl_1e7.txt` (lines 3–18)**:
   - `RESULT.md` line 20 says *"Full grid (8 points per decade): `out/run_nacl_1e7.txt`"*, and the file header says `p(n)=log10(A(n)/A(n/10))`. Because `round(10^(k/8))` deduplicates $k=0,1 \to 1$ and $k=2,3 \to 2$, the first decade `[1, 10]` contains **6 points, not 8**. Consequently, `a_at[i - 8]` omits $p(10)$, computes $\log_{10}(A(18)/A(1))$ at $n = 18$ (`2.120208`, spanning a factor of $18$ rather than $10$), computes $\log_{10}(A(24)/A(2))$ at $n = 24$ (factor $12$), and at small non-power-of-10 rows ($n = 32, 42, 56, 75$) divides by $1$ instead of $\log_{10}(n / n_{i-8})$. All power-of-10 rows $N \in \{10^2, 10^3, 10^4, 10^5, 10^6, 10^7\}$ quoted in `RESULT.md` have exact ratio $10$ and are unaffected.
2. **Track M — Imprecise general paraphrase of Hewitt–Williamson in `<repo>/experiments/M_moebius_zeros/RESULT.md` (line 32)**:
   - *"the abscissa of absolute convergence of 1/Z is the least sigma such that |Z| is bounded below on Re s >= sigma"* writes **"least sigma"** instead of **"infimum of sigma"** (the set is typically open on the left; lines 33–35 actually use it as an infimum), omits **"by a positive constant"**, and drops the hypothesis **$\sigma \ge \sigma_a(Z)$** (which was present in `<repo>/docs/LITERATURE_2026-12-23.md` §2). Does not affect $Z_{\text{NaCl}}$ since $\sigma_a(Z_{\text{NaCl}}) = 1.5 < 1.7521$.
3. **Track M — Omitted diagnostic lines in `<repo>/experiments/M_moebius_zeros/out/controls.txt` (lines 9–14)**:
   - Running the committed `check_exact.py` on `out/flip2_b2000.txt` prints two indented lines (`exact b_146 = 0, float value -1.067e+01` and `exact b_1887 = 0, float value -1.480e-15`) before the summary line; those two lines are absent from section 2 of `out/controls.txt` (the summary metrics and `exit=1` match).
4. **Track E — Intermediate arithmetic inequality in Proof 2 of `<repo>/experiments/E_real_axis_sign/RESULT.md` (line 39)**:
   - Written: `1.07 x 16.5 x exp(-pi) (N+1)^(1/2) exp(-pi N) < 0.76 (N+1)^(1/2) exp(-pi N)`. Literally $1.07 \times 16.5 \times e^{-\pi} = 0.7629417... > 0.76$ (unrounded product is $0.75702 < 0.76$; final bound $2(N+1)^{3/2}e^{-\pi N}$ holds by $>160\times$).
5. **Track E — Downward rounding of undecided-box distance in `<repo>/experiments/E_real_axis_sign/RESULT.md` (line 59)**:
   - States *"6 undecided, all within 1.7e-6 of 1.3"*, whereas `out/run_all.txt` line 91 shows box `(1.3000011625744048, 1.3000017438616072)`, whose outer edge is `1.744e-6` from `1.3` (`< 1.8e-6`, not `< 1.7e-6`).
6. **Track E — Misleading diagnostic labels when certification fails in `<repo>/experiments/E_real_axis_sign/sign_real_axis.py` (lines 124–126)**:
   - Line 124 prints `undecided at width 1e-6: {len(bad)}` even when `bad` consists of width-`0.01` `CERTIFIED POSITIVE` boxes (printing `undecided at width 1e-6: 55` for `plant:1.3` when only 6 are undecided and 49 are certified positive, and `undecided at width 1e-6: 170` plus `undecided box (..., 'CERTIFIED POSITIVE ...')` for `drop_pole`), and line 125 prints `smallest certified box: 1.69` when `0` boxes were certified (`smallest` left at sentinel `hi - lo`).

---

## 5. Mutation Testing of Track E (`<repo>/verify_agy_ME/mutant*.py`)

We created three standalone mutant copies of `sign_real_axis.py` inside `<repo>/verify_agy_ME/` and tested each against both unmodified `controls.py` and the three crystal sign runs (`<repo>/verify_agy_ME/track_e_mutants_out.txt`):

| Mutant file | Mutation applied | Caught by `controls.py`? | Caught by sign runs (`nacl`, `cscl`, `zns`)? |
|---|---|---|---|
| `<repo>/verify_agy_ME/mutant1_drop_dual.py` | Drops entire reciprocal-lattice sum `sec / self.P ** 3` | **Yes** (`exit=1`, Madelung & `s=2.4` direct-sum controls fail by `0.32` to `4.99`) | **No — SURVIVES all 3** (`exit=0` on `nacl`, `cscl`, `zns`) |
| `<repo>/verify_agy_ME/mutant2_zero_shells_ge8.py` | Zeros out all direct-space shells `a[8..60]` (53 of 60 shells deleted, including the second shell `a(8)=+12` of ZnS) while keeping `t1` at $N=60$ | **No — SURVIVES** (`exit=0`, all 10 control lines print `PASS`) | **No — SURVIVES all 3** (`exit=0` on `nacl`, `cscl`, `zns`) |
| `<repo>/verify_agy_ME/mutant3_unsound_point_hull.py` | Replaces monotone box enclosure `hull(x, a)` by left-endpoint point evaluation `a.lower()` (unsound interval enclosure of theta sums) | **No — SURVIVES** (`exit=0`, all 10 control lines print `PASS`) | **No — SURVIVES all 3** (`exit=0` on `nacl`, `cscl`, `zns`) |

### Quantitative Computational Explanation of Each Survivor
1. **Why Mutant 1 survives all three sign runs**:
   By direct evaluation (`run_mutants_and_explain.py`), the omitted dual contribution $\Delta_{\text{dual}}(\sigma) = \frac{\pi^\sigma}{\Gamma(\sigma)} P^{-3} \sum_{m=1}^M D(m) E(3/2-\sigma, \pi m/P^2)$ is **strictly positive** across all three preregistered intervals:
   - `nacl`: $\Delta_{\text{dual}}(0.55) = +0.3684$, $\Delta_{\text{dual}}(1.5) = +1.5182$, $\Delta_{\text{dual}}(2.24) = +2.3260$ (pushing $Z_{\text{m1}}$ down to `[-6.4503, -2.1936]`).
   - `cscl`: $\Delta_{\text{dual}}(0.55) = +1.1046$, $\Delta_{\text{dual}}(2.31) = +4.8416$ (pushing $Z_{\text{m1}}$ from `-0.3500` down to `-5.1916`).
   - `zns`: $\Delta_{\text{dual}}(0.55) = +1.1823$, $\Delta_{\text{dual}}(2.20) = +4.8315$ (pushing $Z_{\text{m1}}$ from `-0.2882` down to `-5.1196`).
   Because subtracting a positive contribution makes $Z(\sigma)$ even more negative everywhere, the sign test alone cannot detect dropping the entire reciprocal-lattice sum; `controls.py` is essential and catches it immediately.
2. **Why Mutant 2 survives BOTH `controls.py` and the sign runs (unsound Arb balls)**:
   Deleting shells $8 \le n \le 60$ removes $a(8) E(s, 8\pi) = 12 (8\pi)^{-s} \Gamma(s, 8\pi)$ as the leading omitted term ($e^{-8\pi} \approx 1.216 \times 10^{-11}$). At $s = 1/2$, $|-c Z_{\text{true}}(1/2) - (-c Z_{\text{m2}}(1/2))|$ equals:
   - `nacl`: `5.16566e-12` (whereas the sum of the two Arb ball radii is `1.280e-29` — the mutated ball misses the true value by **`4.04e+17` ball radii**, `balls_overlap = False`!).
   - `cscl`: `9.86718e-12` (misses true ball by **`3.79e+18` ball radii**, `balls_overlap = False`!).
   - `zns`: `9.86775e-12` (misses true ball by **`3.28e+18` ball radii**, `balls_overlap = False`!).
   At $s = 2.4$, $|Z_{\text{true}}(2.4) - Z_{\text{m2}}(2.4)| \approx 7.0 \times 10^{-11}$ to $7.7 \times 10^{-11}$. Because `controls.py` tests float-style scalar tolerances (`gap < 1e-9` at $s = 1/2$ and `gap < 5e-3` at $s = 2.4$) rather than testing Arb ball overlap against the 16-digit reference (`arb(ref)` overlapping `-fac * Zfun(cr)(half)`), an unsound certificate off by $>10^{17}$ ball radii passes every control.
3. **Why Mutant 3 survives BOTH `controls.py` and the sign runs**:
   - Controls 1–4 evaluate `Zfun` at points (`1/2`) or 110-bit point balls (`arb(12)/5`), where `a.lower()` and `a.upper()` coincide to 33 digits, so removing the interval hull of $E(a, x)$ changes nothing at point controls.
   - On wide boxes $s = [a, b]$ (width `0.01`) and in Control 5 (`planted zero` at `1.3`), `Zfun.__call__` still evaluates the prefactor `F(s) = pi ** s / s.gamma()` and the pole term `-1 / s` on the **full ball** `s`. On `[1/2, 5/2]`, both $F(s)$ and $-1/s$ are strictly increasing, so independent ball multiplication `F(s) * tot_m3(s)` inflates the radius by $|F|\operatorname{rad}(-1/s) + |\text{tot}|\operatorname{rad}(F)$. Across `[0.51, 2.49]` (`width = 0.01`), our scan shows `Z_m3` shrinks the ball radius by up to `41%` (at `zns [2.48, 2.49]`, radius drops from `0.02183` to `0.01280`, cutting the upper-endpoint containment margin from `0.0218` down to `0.00269`, and shifting `cscl` `max_ub` from `-0.3282` to `-0.3458`), and on a width-$10^{-6}$ box at $s = 1.3$ `F(s) * tot_m3(s)` still has radius `3.59e-6` straddling `0`, leaving 5 undecided boxes (`[1.2999983, 1.3000012]`) so Control 5 still passes! Adding a direct enclosure soundness control (`Z(arb(a)) in Z(box)` and `Z(arb(b)) in Z(box)`, plus testing `hull` directly) would catch interval-enclosure bugs without relying on accidental dependency widening from `pi**s / s.gamma()`.

---

## 6. What Was NOT Checked

1. **Primary PDFs not accessible here**: We did not read the full text of Hewitt & Williamson (1957, *Proc. Amer. Math. Soc.* 8, 863–868; theorem statement cross-checked via secondary mathematical citations), Edwards (1957), or the scanned PDF of Zhang & Chen on lattice-inversion convergence conditions.
2. **Upstream Article 1 certificates**: We did not re-run the complex zero certifier or the Bohr-torus lower-bound certifiers in the source repository (`SocrateAI-Scientific-FrustratedOptimality`) that produced the certified half-planes (`2.24`, `2.310`, `2.200`), the certified NaCl complex zero (`1.75209738616538 + 9.41645709877172 i`), or the float scan of zeros up to $t = 200$. Consequently, the joined deduction "no real zero for $\sigma \ge 0.55$" is verified here only on the Track E half (`[0.501, 2.24]`, `[0.501, 2.310]`, `[0.501, 2.200]` plus $\sigma = 1/2$).
3. **Uncovered micro-interval `]1/2, 0.501[`**: As accurately disclosed by the producer, boxes touching $1/2$ round below $1/2$ in 110-bit outward rounding where Proof 3 (`s >= 1/2`) stops applying; `]1/2, 0.501[` was not covered by Arb boxes by either the producer or us.
4. **Other tracks**: Tracks F and S were not audited beyond verifying the frozen `sha256` checksums in `<repo>/prereg/SHA256_2026-12-23.txt`.

---

## 7. AI Declaration

- **Model**: Gemini Carbon (High) (Google DeepMind Gemini model family, completely independent of the producer's Anthropic Claude model family), invoked via Antigravity CLI.
- **Tools executed**:
  - Rust toolchain (`cargo` / `rustc` 1.97.1) for independent exact-rational (`i128`) and 106-bit double-double (`DD`) Dirichlet-inverse verification up to $N = 10^7$ (`<repo>/verify_agy_ME/rust_moebius_exact/`).
  - Isolated Python environment (`<venv-arb>/bin/python3 -I`) with `python-flint` 0.9.0 (Arb ball arithmetic at 110 and 256 bits) and `mpmath` 1.4.1 (Bessel-$K$, shifted-split Ewald at $\lambda = 1.37$, and 1D Jacobi-theta Mellin quadrature at $\lambda = 0.73$).
  - All compute jobs run sequentially on a single pinned CPU core under `taskset -c 4 nice -n 19`, each under 5 minutes.
  - Web search tool (`search_web`) for the Hewitt–Williamson (1957) and generalized Madelung real-axis sign literature checks.
  - Standard read-only utilities (`sha256sum`, `git status`, `git log`).
