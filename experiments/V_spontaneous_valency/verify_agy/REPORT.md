# Independent Cross-Model Verification Report — Track V (`V_spontaneous_valency`)

- **Audited commit:** `fbf673fea550d9e7b57c3f929c0a8b364a6b7f79`
- **Audited scope:** `<repo>/experiments/V_spontaneous_valency/` (`PREREG.md`, `ADDENDUM_2026-12-25.md`, `PREREG.sha256`, `RESULT.md`, `trackv.py`, `trackv2.py`, `explore_three_shells.py`, `trackv_output.txt`, `trackv_output_round1_failed.txt`, `trackv2_output.txt`, `trackv2_half_output.txt`, `explore_three_shells_output.txt`)
- **Verification directory:** `<repo>/experiments/V_spontaneous_valency/verify_agy/`
- **Execution hygiene:** `taskset -c 5 nice -n 19`, single job at a time, isolated Python (`-I`) using `python-flint` 0.9.0 (Arb ball arithmetic) and `mpmath` 1.4.1. No existing file modified; no commit, push, PR, or network access. No tier is set or proposed.

---

## Summary Verification Table

| Claim | Producer value | Your value | Verdict |
|---|---|---|---|
| **1a.** Equal-contact Yukawa energies $E_{\mathrm{NaCl}}, E_{\mathrm{CsCl}}, E_{\mathrm{ZnS}}$ at $x = 0.3, 1, 2.7, 5, 12$ vs `trackv2_output.txt` | Matches printed values in `trackv2_output.txt` (6 dp at $x=0.3$; 13 dp at $x=1, 2.7$; 6–7 sig. figs. at $x=5, 12$) | Certified Arb Ewald ($\mathrm{rad} \le 6.5\times 10^{-64}$): agrees with every printed value in `trackv2_output.txt` within rounding ($\le 4.8\times 10^{-7}$ at 6 dp; $\le 4.6\times 10^{-14}$ at 13 dp) | confirmed |
| **1b.** Half-radius comparison vs `trackv2_half_output.txt` and `RESULT.md` claim ("identical to the 12 digits printed at x = 0.3, 1, 2.7, 12") | `trackv2_half_output.txt` prints 12 dp; `RESULT.md` claims identical to 12 digits at $x = 0.3, 1, 2.7, 12$ | Agrees to 12 dp at $x = 1, 2.7, 12$, **but NOT at $x = 0.3$**: differs by $1.97\times 10^{-10}$ (NaCl), $2.73\times 10^{-11}$ (CsCl), $2.39\times 10^{-11}$ (ZnS), and `trackv2_output.txt` only printed 6 dp at $x=0.3$ (still $< 10^{-9}$ for K2) | discrepancy |
| **1c.** $D(x) = E_{\mathrm{NaCl}}(x) - E_{\mathrm{CsCl}}(x)$ at $x = 0.3, 1, 2.7, 5, 12$ and extension to $x = 0.05, 0.1$ ($D > 0$?) | $+7.496\times 10^{-3}$ ($0.3$), $+6.928\times 10^{-3}$ ($1$), $+4.137\times 10^{-3}$ ($2.7$), $+1.171\times 10^{-3}$ ($5$), $+3.818\times 10^{-6}$ ($12$); $x < 0.3$ not covered | Certified Arb Ewald ($\mathrm{rad} \le 1.3\times 10^{-63}$): confirms all five $x \ge 0.3$ values, and gives $D(0.05) = +7.55344028302040\times 10^{-3} > 0$, $D(0.1) = +7.54849604669608\times 10^{-3} > 0$ (**yes, $D > 0$ there too**) | confirmed |
| **2a.** Equal-density contact-distance ratios $d_{\mathrm{CsCl}} : d_{\mathrm{NaCl}} : d_{\mathrm{ZnS}}$ and site densities (lead V3) | $1.0911 : 1 : 0.8660$ (`1.0911236 : 1.0 : 0.8660254`); densities $1.2990, 1, 0.6495$ per $d^3$ | Exact: $(3\sqrt{3}/4)^{1/3} : 1 : \sqrt{3}/2 = 1.0911236359717214 : 1 : 0.8660254037844386$; densities $3\sqrt{3}/4 = 1.2990381057$, $1$, $3\sqrt{3}/8 = 0.6495190528$ | confirmed |
| **2b.** Equal-density order $E_{\mathrm{ZnS}} < E_{\mathrm{NaCl}} < E_{\mathrm{CsCl}}$ at $x = 0.3, 2, 8, 20$ (lead V3) | Held at $x = 0.3, 2, 8, 20$ (and all grid points on $[0.3, 20]$) | Certified Arb Ewald confirms $E_{\mathrm{ZnS}} < E_{\mathrm{NaCl}} < E_{\mathrm{CsCl}}$ at $x = 0.3, 2, 8, 20$ (and at $x = 0, 0.05, 0.1$) to all printed digits | confirmed |
| **3a.** Recomputation of V2 pair potential minimum at $4\ \mathrm{mM}$ from formulas in `PREREG.md` only (V2-a) | Min $-7.93\ kT$ at $60.80\ \mathrm{nm}$, $\kappa R = 1.75$, brush contact $62.8\ \mathrm{nm}$ | `PREREG.md` **omits** the explicit formula for $V_{\mathrm{AdG}}(r)$ ("as printed in SI 7"); supplying standard Derjaguin Alexander–de Gennes gives min $-7.929501\ kT$ at $60.80126\ \mathrm{nm}$ ($-7.929500\ kT$ at $60.80\ \mathrm{nm}$), $\kappa R = 1.74757$ | partly confirmed |
| **3b.** V2 complete-sum lattice energies of NaCl and CsCl (at each lattice's optimal distance) at $4, 0.4, 0.2, 0.05, 0.03\ \mathrm{mM}$ | $\mathrm{NaCl}-\mathrm{CsCl} = +4.724, +0.613, +0.300, +0.023, -0.048\ kT$; crossing in $(0.03, 0.05)\ \mathrm{mM}$ | Non-neutral Yukawa Ewald: $+4.7242, +0.6132, +0.2999, +0.0226, -0.0479\ kT$; exact crossing $c^* = 0.04242\ \mathrm{mM}$ ($0.001\ kT$ shift on individual $4\ \mathrm{mM}$ energies from producer's $0.025\ \mathrm{nm}$ $d$-grid) | confirmed |
| **3c.** V2 three-shell truncated sums at $4, 0.4, 0.2, 0.05, 0.03\ \mathrm{mM}$ and crossing near $0.4\text{--}0.6\ \mathrm{mM}$ | Crossing in $(0.4, 0.6)\ \mathrm{mM}$; $\mathrm{NaCl}-\mathrm{CsCl} = +4.724, -0.113, -1.632, -5.832, -6.326\ kT$ | Crossing confirmed at $c^*_{\text{3-shell}} = 0.42581\ \mathrm{mM}$ ($+4.7237, -0.1133, -1.6323, -5.8324\ kT$ at $4\text{--}0.05\ \mathrm{mM}$); **at $0.03\ \mathrm{mM}$**, producer's $[40,90]\ \mathrm{nm}$ grid clamps 3-shell CsCl at $d=90\ \mathrm{nm}$ ($-6.3257\ kT$), whereas true min is at $d^*=94.24\ \mathrm{nm}$ ($-6.3105\ kT$) | partly confirmed |
| **3d.** Producer's explanation of the $\sim 0.04\ \mathrm{mM}$ crossing (charge mismatch, $1.5\%$ excess, "not from screening", 6-shell support) | Attributed to charge mismatch ($12.3 / -14.5\ \mathrm{mV}$, $+1.5\%$, "not from screening"), citing no crossing at 6 shells with equal $\psi$ | Complete-sum equal-$\psi$ Ewald (not run by producer) confirms crossing vanishes down to $0.001\ \mathrm{mM}$ ($+0.0532\ kT$); **however**, producer's 6-shell test was confounded (6 shells had **no crossing even for measured $\psi$**: $+0.160, +0.320, +0.979\ kT$), excess is $1.36\%$ (not $1.5\%$), and crossing requires weak-screening $\rho_L/\kappa^2$ monopole amplification | partly confirmed |
| **4a.** Protocol hashes (`PREREG.sha256`) and git commit order (`PREREG` before runs, `ADDENDUM` before round 2) | Hashes recorded in `PREREG.sha256`; frozen before runs | Both SHA-256 hashes match; commit `5a6f07a6` froze `PREREG.md` before round 1; commit `e12022ef` committed `ADDENDUM_2026-12-25.md` (with round-1 `trackv.py` & failed output) 16m26s before round 2 (`fbf673fe`); neither modified later (note: missing `LOG.md` required by `AGENTS.md` Rule 9) | confirmed |
| **4b.** `ADDENDUM_2026-12-25.md` account of failed round-1 control V1-a and frozen-criteria application | V1-a failed due to $+x/2$ small-$x$ term ($2.9\%$) & CsCl 2nd shell ($10\%$ at $x=12$); stopped after mutant line; round 2 applied frozen criteria | Account of V1-a failure confirmed (round-1 $160 d$ cut also had $45\%$ error on $D(0.05)$); round-2 criteria applied as frozen except K2 (`half radius`) is **not** checked programmatically in `trackv2.py` and `PREREG.md` V2-c prose omitted the $[0.01, 0.07)\ \mathrm{mM}$ label coded in `trackv.py` | partly confirmed |
| **4c.** Wording accuracy of `<repo>/experiments/V_spontaneous_valency/RESULT.md` vs raw outputs and preprint | Claims 12-digit half-radius match at $x=0.3$, $82\%$ CsCl 3-shell ratio at $\kappa R=0.39$, $1.5\%$ weight excess, and "removes one sentence of its SI" | Multiple factual errors and overclaims identified (see Section 4 below), notably on $x=0.3$ half-radius digits, $82\%$ ($\kappa d=2.7$ V1) vs $84.8\%$ ($\kappa R=0.39$ V2), confounded 6-shell evidence, and claiming to remove an SI sentence without reading Fig. S8's low-salt $\psi_\pm(c)$ | discrepancy |
| **5.** Independent verifier mutant (omitting Yukawa Ewald self-energy $-\kappa\operatorname{erfc}(\kappa/(2\eta))$) | — | Survives $x=0$ Madelung control ($1.9\times 10^{-58}$) and cancels identically out of equal-contact $D(x)$ at shared $\eta$ ($2.5\times 10^{-58}$), while corrupting $E_{\mathrm{NaCl}}(1)$ by $-0.3002$ and equal-density V3 by $-0.0164$; decisively killed by two-$\eta$ Arb ball overlap gate ($5.09\times 10^{-2}$, `overlap=False`) | confirmed |

---

## 1. Step 1 — Independent Yukawa Ewald / Theta-Splitting Verification (Lead V1)

- **Script & raw output:** `<repo>/experiments/V_spontaneous_valency/verify_agy/step1_ewald_yukawa.py`, `<repo>/experiments/V_spontaneous_valency/verify_agy/step1_ewald_yukawa_output.txt`
- **Method (no spherical shell sums):** Direct 3D Cartesian Ewald / Laplace–theta splitting of $\frac{e^{-\kappa r}}{r} = \frac{1}{\sqrt{\pi}} \int_0^\infty t^{-1/2} e^{-r^2 t - \kappa^2/(4t)}\,dt$ at $t = \eta^2$ over primitive two-ion cells ($V_{\mathrm{cell}} = 2, \frac{8}{3\sqrt{3}}, \frac{16}{3\sqrt{3}}$ at $d = 1$ for NaCl, CsCl, ZnS), summing directly over 3D lattice index triples $(i,j,k) \in [-M, M]^3$ and reciprocal triples $(h,k,l) \in [-K, K]^3$:
  $$
  E_L(\kappa) = E_{\mathrm{real}}(\eta) + E_{\mathrm{recip}}(\eta) - \frac{1}{2}\left[\frac{2\eta}{\sqrt{\pi}} e^{-\kappa^2/(4\eta^2)} - \kappa\operatorname{erfc}\!\left(\frac{\kappa}{2\eta}\right)\right],
  $$
  with rigorous analytical 1D-factorized Gaussian box-complement tail bounds added outward to the `flint.arb` ball radius at 65 decimal digits working precision. Every point was evaluated at two distinct splitting parameters ($\eta_1 = 1.35$ with $M=K=18$, and $\eta_2 = 1.85$ with $M=22, K=16$), requiring non-empty Arb ball intersection, and cross-checked against an explicit ungrouped `mpmath` triple loop at 50 decimal digits ($\eta_3 = 1.60$, agreement $\le 4.1 \times 10^{-46}$) as well as $x = 0$ Madelung constants ($M_{\mathrm{NaCl}} = 1.7475645946331821906362120355444$, $M_{\mathrm{CsCl}} = 1.7626747730709883979356733206386$, $M_{\mathrm{ZnS}} = 1.6380550533887894237500347763586$, certified to $\pm 4.5\times 10^{-32}$).
- **Precision:** Every reported $E_L(x)$ and $D(x)$ below is enclosed in a certified Arb interval of radius $\le 1.3 \times 10^{-63}$ ($\ge 58$ guaranteed significant decimal digits; 18 digits displayed below for readability).

### Certified Equal-Contact Energies ($d = 1$) and $D(x) = E_{\mathrm{NaCl}}(x) - E_{\mathrm{CsCl}}(x)$

| $x = \kappa d$ | $E_{\mathrm{NaCl}}(x)$ | $E_{\mathrm{CsCl}}(x)$ | $E_{\mathrm{ZnS}}(x)$ | $D(x) = E_{\mathrm{NaCl}} - E_{\mathrm{CsCl}}$ | Producer $D(x)$ (`trackv2_output.txt`) |
|---:|---:|---:|---:|---:|---:|
| $0$ | $-0.873782297316591095$ | $-0.881337386535494199$ | $-0.819027526694394712$ | $+7.555089218903104\times 10^{-3}$ | $+0.0076$ (`PREREG.md`) |
| **$0.05$** | $-0.849021291195953256$ | $-0.856574731478973657$ | $-0.794284179811540895$ | **$+7.553440283020401\times 10^{-3}$** | *(not covered; round 1 failed)* |
| **$0.1$** | $-0.824738114789313254$ | $-0.832286610836009338$ | $-0.770053939779420686$ | **$+7.548496046696084\times 10^{-3}$** | *(not covered)* |
| $0.3$ | $-0.732369524148400797$ | $-0.739865520771666645$ | $-0.678246167054861936$ | $+7.495996623265848\times 10^{-3}$ | $+7.496\times 10^{-3}$ |
| $1$ | $-0.467341563884310894$ | $-0.474269923521789107$ | $-0.419132838717354024$ | $+6.928359637478212\times 10^{-3}$ | $+6.928\times 10^{-3}$ |
| $2.7$ | $-0.129495777433985150$ | $-0.133632385988167160$ | $-0.106365665766642184$ | $+4.136608554182010\times 10^{-3}$ | $+4.137\times 10^{-3}$ |
| $5$ | $-0.016993688361847630$ | $-0.018165174017282013$ | $-0.012641856852545701$ | $+1.171485655434383\times 10^{-3}$ | $+1.171\times 10^{-3}$ |
| $12$ | $-1.8253873529141684\times 10^{-5}$ | $-2.2072117266760098\times 10^{-5}$ | $-1.2277408258117684\times 10^{-5}$ | $+3.818243737618414\times 10^{-6}$ | $+3.818\times 10^{-6}$ |

- **Is $D > 0$ at $x = 0.05$ and $x = 0.1$?** **Yes.** Both Arb intervals lie strictly above zero ($D(0.05) = +0.007553440283020401$, $D(0.1) = +0.007548496046696084$), approaching $D(0) = +0.007555089218903104$ quadratically as $D(x) = D(0) - O(x^2)$ because the linear $+x/2$ screening self-term is lattice-independent and cancels identically in $E_{\mathrm{NaCl}}(x) - E_{\mathrm{CsCl}}(x)$.
- **Comparison with `trackv2_output.txt` and `trackv2_half_output.txt`:**
  - Every value in `<repo>/experiments/V_spontaneous_valency/trackv2_output.txt` agrees with our certified Ewald values to all printed digits (including K1 13-digit values at $x=1, 2.7$, K3 6-digit values at $x=0.3$, V3 $s=1$ NaCl at $x=5$, K4 at $x=12$, and V1-d 3-shell ratios `1.000002`, `0.999974`, `1.003407`, `0.816652`).
  - **Refutation of `RESULT.md` 12-digit claim on `trackv2_half_output.txt`:** At $x = 1, 2.7, 12$, `trackv2_half_output.txt` agrees to all 12 printed decimal places. **At $x = 0.3$, it does not:**
    - NaCl: `trackv2_half_output.txt` $= -0.732369523951$ vs exact $-0.732369524148$ ($|\Delta| = 1.97 \times 10^{-10}$)
    - CsCl: `trackv2_half_output.txt` $= -0.739865520799$ vs exact $-0.739865520772$ ($|\Delta| = 2.73 \times 10^{-11}$)
    - ZnS: `trackv2_half_output.txt` $= -0.678246167031$ vs exact $-0.678246167055$ ($|\Delta| = 2.39 \times 10^{-11}$)
    At half-radius $R/2 = 80 d$ and $x = 0.3$, $e^{-x R/2} = e^{-24} \approx 3.8 \times 10^{-11}$, leaving a $\sim 2\times 10^{-10}$ spherical-shell truncation error. Control K2's threshold ($< 10^{-9}$) is satisfied, **but** `RESULT.md`'s statement `"half radius: identical to the 12 digits printed at x = 0.3, 1, 2.7, 12"` is factually false (and `trackv2_output.txt` never printed 12 digits at $x = 0.3$).

---

## 2. Step 2 — Equal Number Density Verification (Lead V3)

- **Script & raw output:** `<repo>/experiments/V_spontaneous_valency/verify_agy/step2_equal_density.py`, `<repo>/experiments/V_spontaneous_valency/verify_agy/step2_equal_density_output.txt`
- **Contact-distance ratios at equal site density ($\rho = 1$):**
  - At unit contact distance $d = 1$, the exact site densities are $\rho_{\mathrm{CsCl}} = \frac{3\sqrt{3}}{4} = 1.2990381056766579701\dots$, $\rho_{\mathrm{NaCl}} = 1$, and $\rho_{\mathrm{ZnS}} = \frac{3\sqrt{3}}{8} = 0.6495190528383289851\dots$ (matching `1.2990, 1, 0.6495` in `PREREG.md` and `1.2990381, 1.0, 0.6495191` in `trackv2.py`).
  - Setting $\rho_L(d_L) = \rho_L(1)/d_L^3 = 1$ gives exact contact-distance ratios:
    $$
    d_{\mathrm{CsCl}} : d_{\mathrm{NaCl}} : d_{\mathrm{ZnS}} = \left(\frac{3\sqrt{3}}{4}\right)^{1/3} : 1 : \frac{\sqrt{3}}{2} = 1.0911236359717214036 : 1 : 0.8660254037844386468,
    $$
    confirming `1.0911 : 1 : 0.8660` (`PREREG.md`) and `1.0911236 : 1.0 : 0.8660254` (`trackv2.py`).
- **Equal-density energies ($x = \kappa d_{\mathrm{NaCl}}$, certified Arb balls at $\eta_0 = 1.35, 1.85$):**

| $x$ | $E_{\mathrm{ZnS}}^{\mathrm{eq\text{-}dens}}(x)$ | $E_{\mathrm{NaCl}}^{\mathrm{eq\text{-}dens}}(x)$ | $E_{\mathrm{CsCl}}^{\mathrm{eq\text{-}dens}}(x)$ | Order $\mathrm{ZnS} < \mathrm{NaCl} < \mathrm{CsCl}$ |
|---:|---:|---:|---:|:---:|
| $0.3$ | $-0.8037197393149772$ | $-0.7323695241484008$ | $-0.6670355282177226$ | **Confirmed** |
| $2$ | $-0.2765519841011891$ | $-0.2262312685741999$ | $-0.1845892206069140$ | **Confirmed** |
| $8$ | $-2.217036423399862\times 10^{-3}$ | $-9.567328602329078\times 10^{-4}$ | $-4.914870835123591\times 10^{-4}$ | **Confirmed** |
| $20$ | $-6.938802956244321\times 10^{-8}$ | $-6.181255280324955\times 10^{-9}$ | $-1.194137344403044\times 10^{-9}$ | **Confirmed** |

  All values match `<repo>/experiments/V_spontaneous_valency/trackv2_output.txt` to all 6 printed significant digits (and the same ordering holds at $x = 0, 0.05, 0.1$).

---

## 3. Step 3 — Lead V2: DLVO + Brush Baseline, Three-Shell Cut, and the $0.04\ \mathrm{mM}$ Crossing

- **Script & raw output:** `<repo>/experiments/V_spontaneous_valency/verify_agy/step3_v2_dlvo.py`, `<repo>/experiments/V_spontaneous_valency/verify_agy/step3_v2_dlvo_output.txt`
- **Formula completeness audit of `PREREG.md`:**
  `<repo>/experiments/V_spontaneous_valency/PREREG.md` states $V_E(r) = (\psi_i \psi_j e^2/(kT)^2)(a^2/l_B)\exp(-\kappa(r-2a))/r$ ($a = R+L$) and all numerical constants ($kT/e = 25.69\ \mathrm{mV}$, $l_B = 0.7135\ \mathrm{nm}$, $\kappa^{-1} = 0.3040/\sqrt{I}\ \mathrm{nm}$, $R = 8.4\ \mathrm{nm}$, $L = 23\ \mathrm{nm}$, $\sigma = 0.7\ \mathrm{nm}^{-2}$, $\psi_+ = 12.3\ \mathrm{mV}$, $\psi_- = -14.5\ \mathrm{mV}$), **but omits the formula for $V_{\mathrm{AdG}}(r)$**, writing only `"V_AdG as printed in SI 7 for 2R <= r <= 2(R + L)"`. Lead V2 therefore **cannot** be recomputed from `PREREG.md` alone without supplying the textbook Derjaguin-integrated Alexander–de Gennes two-sphere brush repulsion:
  $$
  \frac{V_{\mathrm{AdG}}(r)}{kT} = \frac{16\pi R L^2 \sigma^{3/2}}{35}\left[28(u^{-1/4}-1) + \frac{20}{11}(1 - u^{11/4}) + 12(u-1)\right], \qquad u = \frac{r - 2R}{2L} \in (0,1),
  $$
  which matches `trackv2.py`.
- **Pair potential minimum at $4\ \mathrm{mM}$ (V2-a):**
  With the expression above, $\kappa(4\ \mathrm{mM}) = 0.20804458\ \mathrm{nm}^{-1}$, $\kappa R = 1.74757$ (`1.75` vs preprint `1.73`), brush contact $2(R+L) = 62.8\ \mathrm{nm}$ (preprint `62.4 nm`), and the continuous opposite-pair minimum is **$-7.929501\ kT$ at $r_{\min} = 60.80126\ \mathrm{nm}$** ($-7.929500\ kT$ at $60.80\ \mathrm{nm}$ on the producer's $0.01\ \mathrm{nm}$ grid), confirming `-7.93 kT at 60.80 nm`.
- **Complete sums (via non-neutral 3D Yukawa Ewald) vs Three-shell cut:**
  Writing $p_\pm = \psi_\pm / (kT/e)$, $\bar{p} = (p_+ - p_-)/2$, and $\delta p = (p_+ + p_-)/2$, the exact infinite-crystal electrostatic energy decomposes into:
  $$
  E_{\mathrm{elec}}(d, \kappa) = \frac{a^2 e^{2\kappa a}}{l_B d}\left[\bar{p}^2 E_L^{\mathrm{alt}}(\kappa d) + (\delta p)^2 E_L^{\mathrm{mono}}(\kappa d)\right],
  $$
  where $E_L^{\mathrm{alt}}$ is the neutral alternating $(+1/-1)$ Yukawa Ewald energy and $E_L^{\mathrm{mono}}$ is the all-positive $(+1/+1)$ Yukawa Ewald energy (including the $\mathbf{G} = \mathbf{0}$ reciprocal monopole term $\frac{2\pi \rho_L}{\kappa^2} e^{-\kappa^2/(4\eta^2)}$), verified invariant between $\eta = 1.30$ and $\eta = 1.80$ to $\le 1.2\times 10^{-44}\ kT$.

| Salt $c$ [mM] | Complete $E_{\mathrm{NaCl}}$ ($d^*$) | Complete $E_{\mathrm{CsCl}}$ ($d^*$) | Complete $\mathrm{NaCl}-\mathrm{CsCl}$ (Producer) | 3-shell $E_{\mathrm{NaCl}}$ ($d^*$) | 3-shell $E_{\mathrm{CsCl}}$ ($d^*$) | 3-shell $\mathrm{NaCl}-\mathrm{CsCl}$ (Producer) |
|---:|---:|---:|---:|---:|---:|---:|
| $4.00$ | $-23.5787$ ($60.814$) | $-28.3029$ ($60.937$) | **$+4.7242$** (`+4.724`) | $-23.5787$ ($60.814$) | $-28.3025$ ($60.937$) | **$+4.7237$** (`+4.724`) |
| $0.40$ | $-14.4590$ ($61.951$) | $-15.0722$ ($62.055$) | **$+0.6132$** (`+0.613`) | $-14.4886$ ($61.950$) | $-14.3753$ ($62.089$) | **$-0.1133$** (`-0.113`) |
| $0.20$ | $-12.0683$ ($62.140$) | $-12.3682$ ($62.225$) | **$+0.2999$** (`+0.300`) | $-12.1217$ ($62.137$) | $-10.4893$ ($62.314$) | **$-1.6323$** (`-1.632`) |
| $0.05$ | $-8.4366$ ($62.380$) | $-8.4592$ ($62.439$) | **$+0.0226$** (`+0.023`) | $-8.6721$ ($62.366$) | $-2.8396$ ($72.995$) | **$-5.8324$** (`-5.832`) |
| $0.03$ | $-7.4789$ ($62.437$) | $-7.4310$ ($62.491$) | **$-0.0479$** (`-0.048`) | $-7.8930$ ($62.412$) | $-1.5673$ ($90.000^\dagger$) | **$-6.3257^\dagger$** (`-6.326`) |

  $^\dagger$*Boundary artifact in `explore_three_shells.py` at $0.03\ \mathrm{mM}$ (and $0.01\ \mathrm{mM}$):* CsCl's first three shells have signed charge sum $-8 + 6 + 12 = +10$ (net repulsive at large $r$). At $0.03\ \mathrm{mM}$, `explore_three_shells.py` searches only $d \in [40, 90]\ \mathrm{nm}$ and hits the upper boundary $d = 90\ \mathrm{nm}$ ($-1.5673\ kT$, diff $-6.3257\ kT$), whereas the true unconstrained 3-shell minimum is $-1.5825\ kT$ at $d^* = 94.24\ \mathrm{nm}$ (diff $-6.3105\ kT$; at $0.01\ \mathrm{mM}$, clamped $+1.0545\ kT$ at $90\ \mathrm{nm}$ giving `-7.933 kT`, vs unconstrained $-0.5664\ kT$ at $163.22\ \mathrm{nm}$ giving `-6.312 kT`).
- **Does the three-shell cut produce a crossing near $0.4\text{--}0.6\ \mathrm{mM}$ that complete sums do not have?**
  **Yes.** Three-shell sums cross at **$c^*_{\text{3-shell}} = 0.42581\ \mathrm{mM}$** (from $+0.5772\ kT$ at $0.6\ \mathrm{mM}$ to $-0.1133\ kT$ at $0.4\ \mathrm{mM}$) solely because truncating CsCl after shells $(-8, +6, +12)$ omits the fourth shell of $-24$ opposite neighbours at $1.9149 d$. Complete sums remain positive ($+0.6132\ kT$ at $0.4\ \mathrm{mM}$, $+0.2999\ kT$ at $0.2\ \mathrm{mM}$) down to **$c^* = 0.04242\ \mathrm{mM}$**.
- **Is the producer's explanation of the $\sim 0.04\ \mathrm{mM}$ crossing (charge mismatch) correct?**
  **Mechanistically yes, but the producer's computational evidence and wording in `RESULT.md` are flawed (`partly confirmed`):**
  1. *Verified with complete sums (which the producer did not run):* Setting equal opposite potentials $\psi_\pm = \pm 13.4\ \mathrm{mV}$ (or RMS-matched $\pm 13.445\ \mathrm{mV}$) in **complete Ewald sums** removes the crossing completely down to $0.001\ \mathrm{mM}$ ($\mathrm{NaCl}-\mathrm{CsCl} = +0.1523\ kT$ at $0.05\ \mathrm{mM}$, $+0.1185\ kT$ at $0.03\ \mathrm{mM}$, $+0.0798\ kT$ at $0.01\ \mathrm{mM}$, $+0.0532\ kT$ at $0.001\ \mathrm{mM}$).
  2. *Exact decomposition:* In the measured-potential ($+12.3/-14.5\ \mathrm{mV}$) complete sum, $\Delta(\text{Neutral}+\text{Brush})$ stays positive ($+0.1522\ kT$ at $0.05\ \mathrm{mM}$, $+0.1183\ kT$ at $0.03\ \mathrm{mM}$, $+0.0789\ kT$ at $0.01\ \mathrm{mM}$), while the uncompensated monopole mismatch term $\Delta(\text{Monopole}) \propto (\delta p)^2 (\rho_{\mathrm{NaCl}} - \rho_{\mathrm{CsCl}})/\kappa^2$ penalizes the $1.299\times$ denser CsCl lattice by $-0.1296, -0.1662, -0.3300\ kT$, causing the $c^* = 0.04242\ \mathrm{mM}$ crossing.
  3. *Flaw in producer's evidence (`explore_three_shells.py`):* `RESULT.md` cites `"With equal potentials on the two species and six shells there is no crossing at all down to 0.01 mM"`. Yet line 2 of `<repo>/experiments/V_spontaneous_valency/explore_three_shells_output.txt` shows that **measured potentials ($12.3/-14.5\ \mathrm{mV}$) with six shells ALSO had no crossing down to $0.01\ \mathrm{mM}$** (`+0.160`, `+0.320`, `+0.979 kT`), because 6 shells leaves NaCl with net charge $-6+12-8+6-24+24 = +4$ vs $0$ for CsCl. Thus the 6-shell run did not isolate charge mismatch.
  4. *Flaw in wording:* Like-charge weight exceeds opposite-charge weight by $\frac{(12.3^2+14.5^2)/2}{12.3\times 14.5} - 1 = \mathbf{1.36\%}$ (not `"1.5 %"`), and writing `"comes from the slight charge mismatch ... not from screening"` obscures that the $1.36\%$ mismatch is $-0.077\ kT$ at $4\ \mathrm{mM}$ and only overtakes CsCl **through weak screening ($\kappa \to 0$)** via the $\kappa^{-2} \propto 1/c$ divergence of an unneutralized non-stoichiometric background charge.

---

## 4. Step 4 — Protocol, Hashes, Commit Order, Addendum Account, and Line-by-Line `RESULT.md` Audit

- **Script & raw output:** `<repo>/experiments/V_spontaneous_valency/verify_agy/step4_protocol_audit.py`, `<repo>/experiments/V_spontaneous_valency/verify_agy/step4_protocol_audit_output.txt`
- **Hashes & duplicate file check:**
  - `PREREG.md`: `010e6474e7900599844422027c6ed0e0eddb191a3cd3d51d7afb0f39e2f3036b` — **matches `PREREG.sha256`**.
  - `ADDENDUM_2026-12-25.md`: `2ff9f873b278c7d4ed0c4af91b20a4b30956b9e001fcd57f27370b6f822423f1` — **matches `PREREG.sha256`**.
  - `trackv_output.txt` and `trackv_output_round1_failed.txt` are byte-identical (`954` bytes).
- **Commit order:**
  1. `5a6f07a62ac26f71fb42195f102fce93b9102ca6` (`2026-12-25 22:17:35 +0100`): added `PREREG.md` and `PREREG.sha256` alone, **before** any code/output commit.
  2. `e12022ef52103933d504d347d5cfae6f44f30e33` (`2026-12-25 22:20:59 +0100`): committed `ADDENDUM_2026-12-25.md` and updated `PREREG.sha256` together with round-1 `trackv.py` and failed outputs (`1m47.556s` runtime), **16m26s before** the round-2 commit (`15m05.054s` runtime). Neither `PREREG.md` nor `ADDENDUM_2026-12-25.md` was modified subsequently.
  3. `fbf673fea550d9e7b57c3f929c0a8b364a6b7f79` (`2026-12-25 22:37:25 +0100`): committed `trackv2.py`, `trackv2_output.txt`, `trackv2_half_output.txt`, `explore_three_shells.py`, `explore_three_shells_output.txt`, and `RESULT.md`.
  - *Repository-rule omissions (`<repo>/AGENTS.md`):* No `LOG.md` is present in `<repo>/experiments/V_spontaneous_valency/` (Rule 9), and no `FOUNDATIONS` theorem/conjecture ID is cited (Rule 3).
- **Accuracy of `ADDENDUM_2026-12-25.md` on the failed control V1-a:**
  - Confirmed: at small $x$, $E(x) = -M/2 + x/2 + O(x^2)$, so exact $E(0.05)$ lies $2.83\%$ (NaCl), $2.81\%$ (CsCl), and $3.02\%$ (ZnS) above $-M/2$ and could never satisfy a $2\%$ threshold relative to $-M/2$. In addition, our exact Ewald values reveal that the round-1 $160 d$ spherical cut at $x = 0.05$ (`-0.847094`, `-0.858028`, `-0.794750`) had truncation errors $+0.001927$, $-0.001453$, $-0.000466$, distorting $D(0.05)$ to $+0.010934$ (a **$45\%$ error** vs $+0.007553$), fully justifying the addendum's restriction to $x \ge 0.3$ for spherical shell sums. At $x = 12$, CsCl's second shell contributes $+2.494\times 10^{-6}$, which is $10.15\%$ of the first shell ($-2.458\times 10^{-5}$), so a $1\%$ single-shell threshold could not pass. As claimed, `trackv_output_round1_failed.txt` printed only the `D(2.7) = +0.004137` mutant line and `STOP`.
- **Frozen criteria application:**
  - K1, K3, K4, mutant, V1-b, V1-c, V1-d, V2-a, V2-b, V3-a were executed as frozen/amended.
  - **Gap 1:** Control K2 (`half radius` agrees to `1e-9` at `x = 0.3, 1, 2.7, 12`, failure stops the round) is **not programmatically checked** in `trackv2.py` (`trackv2.py half` only prints values and exits).
  - **Gap 2:** In `PREREG.md`, V2-c prose defined `"Held"` ($c^* \in [0.07, 0.6]\ \mathrm{mM}$) and `"not reproduced under my assumptions"` (no crossing down to $0.01\ \mathrm{mM}$), omitting prose for $c^* \in [0.01, 0.07)\ \mathrm{mM}$, though `trackv.py` line 108 froze `"outside the frozen range"` before round 1.

### Wording Errors and Overclaims in `<repo>/experiments/V_spontaneous_valency/RESULT.md`

1. **False 12-digit equality claim for K2 (`RESULT.md` line 12):**
   `"half radius: identical to the 12 digits printed at x = 0.3, 1, 2.7, 12"` — false at $x = 0.3$, where `trackv2_output.txt` only printed 6 decimal digits and half-radius differs from full-radius / exact values in the 10th–11th decimal places ($1.97\times 10^{-10}$ NaCl, $2.73\times 10^{-11}$ CsCl, $2.39\times 10^{-11}$ ZnS).
2. **Conflation of V1 with the preprint's SI 7 model (`RESULT.md` line 29):**
   `"1. Their baseline statement survives a complete lattice sum, and comes out stronger. For point charges with a screened Coulomb interaction at equal contact distance..."` — the preprint's baseline in SI 7 is **not** equal-contact $\pm 1$ Yukawa point charges (V1); it is $V_T = V_E + V_{\mathrm{AdG}}$ minimized separately over lattice spacing for each crystal with unequal species potentials (V2), where under the producer's own complete sum CsCl is *not* lower below $0.042\ \mathrm{mM}$. Also, V1 was checked on a discrete grid `[0.3, 20]` (step `0.05`) plus $x = 0$, leaving $(0, 0.3)$ and $(20, \infty)$ unchecked by the producer.
3. **Inaccurate characterization of the preprint's contact constraint (`RESULT.md` line 34):**
   `"In the paper the contact distance is set by the corona, which is the equal-contact case"` — even in V2 (`trackv2_output.txt`), optimizing $V_E + V_{\mathrm{AdG}}$ gives $d^*_{\mathrm{CsCl}} > d^*_{\mathrm{NaCl}}$ ($60.94$ vs $60.81\ \mathrm{nm}$ at $4\ \mathrm{mM}$) because 8-coordinated CsCl experiences $4/3\times$ more first-shell brush repulsion per particle than 6-coordinated NaCl.
4. **Unqualified attribution of low-salt parameters to the preprint (`RESULT.md` lines 35–36):**
   `"With their formulas and the parameters they give, complete sums put it near 0.04 mM rather than '0.2 mM or below'."` — omits the crucial qualification (acknowledged in `PREREG.md` and `Limits`) that the preprint's zeta potentials **vary with salt concentration** (Fig. S8, unread by the producer), and that the producer's $R = 8.4\ \mathrm{nm}, L = 23\ \mathrm{nm}$ gives brush contact $62.8\ \mathrm{nm}$ and $\kappa R = 1.75$ vs the preprint's $62.4\ \mathrm{nm}$ and $1.73$. Because the low-salt crossing is hypersensitive to the species potential asymmetry $\psi_+(c) + \psi_-(c)$, one cannot state where complete sums put the crossing for the preprint's actual low-salt parameters without Fig. S8.
5. **Wrong percentage / mismatched parameter in exploratory SI critique (`RESULT.md` line 42):**
   `"(at kappa R = 0.39 three shells give 82 % of the CsCl sum)"` — `82 %` (`0.8167`) came from V1-d at $x = \kappa d = 2.7$ for pure Yukawa point charges. At $\kappa R = 0.39$ ($c = 0.20\ \mathrm{mM}$), $\kappa d \approx 2.894$ ($83.6\%$ for pure Yukawa), and in the actual V2 model at $0.20\ \mathrm{mM}$ ($\kappa R = 0.39$), three shells give **$84.8\%$** (`-10.489 / -12.368`) of the complete CsCl energy.
6. **Confounded 6-shell argument, wrong `1.5 %` figure, and `"not from screening"` (`RESULT.md` lines 40–44):**
   Implies 6 shells crossed below $0.05\ \mathrm{mM}$ for measured potentials and stopped crossing for equal potentials, whereas 6 shells had **no crossing even for measured potentials** (`explore_three_shells_output.txt` line 2); states `"1.5 %"` instead of **$1.36\%$** (`180.77 / 178.35 - 1`); and claims `"not from screening"` whereas weak screening ($\kappa \to 0$) is what amplifies the monopole mismatch as $\rho_L/\kappa^2$.
7. **Overclaim about refuting/"removing" a sentence of the preprint's SI (`RESULT.md` lines 39 & 45–46):**
   `"Cutting the same sums after three shells, as the SI says was done..."` and `"it removes one sentence of its SI and strengthens the main-text claim ('Madelung energies for CsCl always being lower')."` — `PREREG.md` quotes the SI as saying sums converge within $99.9\%$ for three shells (which is true at the main $4\ \mathrm{mM}$ condition, $\kappa d \approx 12.65$, where 3 shells give $99.998\%$). Claiming an unpreregistered exploratory script under frozen $4\ \mathrm{mM}$ zeta potentials `"removes one sentence of its SI"` directly overreaches the header `"proves nothing by itself"` and the unread Fig. S8 low-salt zeta potentials (and even with 3 shells under frozen $4\ \mathrm{mM}$ potentials, the crossing is at $0.43\ \mathrm{mM}$, not `"0.2 mM or below"`).

---

## 5. Step 5 — Independent Verifier Mutant

- **Script & raw output:** `<repo>/experiments/V_spontaneous_valency/verify_agy/step5_mutant.py`, `<repo>/experiments/V_spontaneous_valency/verify_agy/step5_mutant_output.txt`
- **Mutant definition:** In the 3D Yukawa Ewald self-energy $I_{\mathrm{self}}(\kappa, \eta) = \frac{2\eta}{\sqrt{\pi}} e^{-\kappa^2/(4\eta^2)} - \kappa\operatorname{erfc}\!\left(\frac{\kappa}{2\eta}\right)$, drop the Yukawa screening correction $-\kappa\operatorname{erfc}\!\left(\frac{\kappa}{2\eta}\right)$ (a realistic bug when adapting a Coulomb Ewald code to Yukawa).
- **Measured behavior:**
  1. **Survives $x = 0$ Madelung control:** $|E_{\mathrm{mut}}(0) - E_{\mathrm{exact}}(0)| \le 1.90 \times 10^{-58}$ (vanishes identically at $\kappa = 0$).
  2. **Cancels identically out of equal-contact $D(x)$ at shared $\eta$:** At $x = 1, \eta = 1.35$, $|D_{\mathrm{mut}}(1) - D_{\mathrm{exact}}(1)| \le 2.52 \times 10^{-58}$, because $I_{\mathrm{self}}$ is lattice-independent at equal contact distance.
  3. **Corrupts individual lattice energies and equal-density comparisons:** Shifts $E_{\mathrm{NaCl}}(1)$ from $-0.467341563884$ to $-0.767556372501$ (error $-0.300215$) and shifts equal-density $E_{\mathrm{NaCl}} - E_{\mathrm{CsCl}}$ at $x = 1$ from $-0.05860992$ to $-0.07499835$ (error $-0.016388$, since $\eta = \eta_0 / d_L$ scales with $d_L$).
  4. **Killed by our $\eta$-invariance gate:** Comparing $\eta_1 = 1.35$ against $\eta_2 = 1.85$ at $x = 1$ gives $|E_{\mathrm{mut}}(1.35) - E_{\mathrm{mut}}(1.85)| = 5.093433 \times 10^{-2}$ (`Arb overlap = False`), killing the mutant immediately (`exit 0` on kill assertion).

---

## What Was NOT Checked

1. **Original ChemRxiv preprint PDF (`10.26434/chemrxiv.15000576`, v2):** No network access was used and the PDF is not stored in `<repo>`. Consequently, verbatim accuracy of quotes, SI Section 7's exact printed prefactors/conventions for $V_E$ and $V_{\mathrm{AdG}}$, whether SI 7 actually truncated low-salt sums at three shells, and the numerical salt-dependent zeta potentials in Fig. S8 could not be checked against the source document.
2. **Global analytical proof of $D(x) > 0$ for all $x \in [0, \infty)$:** We certified $D(x) > 0$ rigorously at discrete points $x \in \{0, 0.05, 0.1, 0.3, 1, 2.7, 5, 12\}$, not over continuous intervals covering all $x \ge 0$.
3. **Other crystal structures, non-lattice packings, finite-temperature free energies, and soft-corona many-body physics:** `Th3P4`, `CaF2`, `beta-UH3`, non-periodic competitors, $T > 0$ entropic/phonon contributions, and ligand-rearrangement models were not evaluated.
4. **External colloid-Yukawa literature:** Leunissen et al. (2005) and Hynninen et al. (2006) were not consulted.

---

## AI Declaration

This verification report, together with all verification scripts (`step1_ewald_yukawa.py`, `step2_equal_density.py`, `step3_v2_dlvo.py`, `step4_protocol_audit.py`, `step5_mutant.py`) and raw outputs (`*_output.txt`) in `<repo>/experiments/V_spontaneous_valency/verify_agy/`, was written and executed independently by an AI model from a different model family (Google Gemini) instructed to attempt to refute the producer's work (Claude Code). No tier is set or proposed.
