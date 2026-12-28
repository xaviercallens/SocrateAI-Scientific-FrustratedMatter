# Independent Verification Report — Track K (`K_stacking_extremes`)

Repository commit under review: `5c1041a` (read-only verification).
Verifier: Gemini Carbon (different model family from producer).

---

## Step 1 — Line-by-line pen-and-paper audit of `experiments/K_stacking_extremes/PROPOSITION.md`

### Step-by-step verdicts

- **Setting & Proposition statement (lines 7–23): valid.**
  For $L \ge 2$, $s: \mathbb{Z}/L \to \{A,B,C\}$ with $s_i \ne s_{i+1}$ for all $i \in \mathbb{Z}/L$, and $0 < x < 1$, we have $0 \le \rho_k(s) \le 1$, so both series $\sum_{k \ge 1} (\rho_k(s) - [3|k]) x^{k^2}$ and $\sum_{k \ge 1} (\rho_k(s) - [2|k]) x^{k^2}$ converge absolutely. Under $s_i \ne s_{i+1}$, the condition $s_{i+3} = s_i$ ($\forall i \in \mathbb{Z}/L$) forces $\gcd(L,3) \ne 1$ (else $s_{i+1}=s_i$), hence $3 \mid L$ and $(s_0,s_1,s_2)$ is a permutation of $(A,B,C)$ (either chirality $ABC\dots$ or $ACB\dots$, both isometric cubic close-packed lattices). Likewise $s_{i+2} = s_i$ ($\forall i \in \mathbb{Z}/L$) forces $2 \mid L$ and alternating distinct pairs (hexagonal close-packed).

- **Step 1 ("1. A spectral measure.", lines 26–34): proved.**
  Let $f_a(m) = \mathbf{1}_{s_m = a}$ on $\mathbb{Z}/L$ and $F_a(j) = \sum_{m \in \mathbb{Z}/L} f_a(m) e^{-2\pi \mathrm{i} m j / L}$. Direct expansion gives
  $$\frac{1}{L}\sum_{j \in \mathbb{Z}/L} |F_a(j)|^2 e^{2\pi \mathrm{i} j k / L} = \sum_{m,n \in \mathbb{Z}/L} f_a(m) f_a(n) \left(\frac{1}{L}\sum_{j \in \mathbb{Z}/L} e^{2\pi \mathrm{i}(n+k-m)j/L}\right) = \sum_{n \in \mathbb{Z}/L} f_a(n) f_a(n+k).$$
  Summing over $a \in \{A,B,C\}$ and dividing by $L$ yields $\rho_k(s) = \sum_{j \in \mathbb{Z}/L} w_j e^{2\pi \mathrm{i} j k / L}$ with $w_j = L^{-2} \sum_a |F_a(j)|^2 \ge 0$. Since $f_a$ is real-valued, $F_a(-j) = \overline{F_a(j)}$, so $w_{-j} = w_j$ and $\rho_k(s) = \sum_{j \in \mathbb{Z}/L} w_j \cos(2\pi j k / L)$.
  The three facts hold:
  1. $\sum_{j \in \mathbb{Z}/L} w_j = \rho_0(s) = 1$.
  2. $w_0 = \sum_{a \in \{A,B,C\}} (\#\{m : s_m = a\}/L)^2 \ge \frac{1}{3}\left(\sum_a \#\{m : s_m = a\}/L\right)^2 = \frac{1}{3}$ by Cauchy–Schwarz.
  3. $\sum_{j \in \mathbb{Z}/L} w_j \cos(2\pi j / L) = \rho_1(s) = 0$ **using the hypothesis $s_i \ne s_{i+1}$ for all $i \in \mathbb{Z}/L$**.

- **Step 2 ("2. A convex function.", lines 36–45): gap** *(minor analytical omission + minor parenthetical bound slip; conclusion true and easily supplied).*
  - *Jacobi's triple product & convergence:* For $|q| < 1$ and $z \in \mathbb{C} \setminus \{0\}$, $\sum_{k \in \mathbb{Z}} q^{k^2} z^k = \prod_{n \ge 1} (1 - q^{2n})(1 + q^{2n-1} z)(1 + q^{2n-1} z^{-1})$. Here $q = x \in (0,1)$ and $z = e^{\mathrm{i}\theta} \ne 0$ ($\theta \in \mathbb{R}$, $u = \cos\theta$) satisfy the exact hypotheses, giving $\sum_{k \in \mathbb{Z}} x^{k^2}\cos(k\theta) = \prod_{n \ge 1} (1 - x^{2n})(1 + 2 x^{2n-1} u + x^{4n-2}) =: \Theta(u)$.
  - *Missing argument for $\Theta'' \ge f'' g > 0$:* Passing from partial products to $\Theta = f g$ and writing $\Theta'' \ge f'' g > 0$ requires (i) $g(u) > 0$ strictly (a pointwise limit of positive functions can vanish), (ii) $C^2$ differentiability of $g$ (a general convex function need not be $C^2$), and (iii) $f > 0, f' \ge 0$ on $[-1,1]$ (true because $f = \Phi_1 \Phi_2$ is the product of two positive increasing affine functions on $[-1,1]$, not merely because $f$ is a quadratic with positive leading coefficient). All follow immediately from $0 < x < 1 \implies \sum_{n \ge 1} x^n < \infty$: by Weierstrass's theorem for infinite products, $g(u) = \prod_{n \ge 3} \Phi_n(u)$ converges locally uniformly on $\mathbb{C}$ to an entire ($C^\infty$) function, and on $[-1,1]$ we have $g(u) \ge g(-1) = \prod_{n \ge 3}(1-x^{2n})(1-x^{2n-1})^2 > 0$ since $0 < 1 - (1-x^{2n})(1-x^{2n-1})^2 \le x^{2n} + 2x^{2n-1}$ is summable and each factor is $> 0$. (Alternatively, without differentiating $g$, the partial products satisfy $\Theta_N''(u) \ge f''(u) g_N(-1) \ge 8 x^4(1-x^2)(1-x^4) g(-1) =: c(x) > 0$, so $\Theta_N(u) - \frac{c(x)}{2}u^2$ is convex on $[-1,1]$ for every $N$, hence so is its pointwise limit $\Theta(u) - \frac{c(x)}{2}u^2$, directly giving strict convexity of $\Theta$.)
  - *Minor parenthetical slip (line 40):* The $n$-th factor $(1 - x^{2n})(1 + 2 x^{2n-1} u + x^{4n-2})$ has minimum $(1 - x^{2n})(1 - x^{2n-1})^2$ on $[-1,1]$ (at $u=-1$), which is strictly less than $(1 - x^{2n-1})^2$ because $0 < 1 - x^{2n} < 1$ (still $> 0$).

- **Step 3 ("3. The sum as an integral.", lines 47–50): proved.**
  Since $\mathbb{Z}/L$ is finite and $\sum_{k \in \mathbb{Z}} x^{k^2} < \infty$ for $0 < x < 1$, exchanging $\sum_{k \in \mathbb{Z}}$ and $\sum_{j \in \mathbb{Z}/L}$ uses only finite linearity. On $j \in \{0, 1, \dots, L-1\}$, $u_j = \cos(2\pi j/L) = 1 \iff j = 0$, so the pushforward probability measure $\mu_w = \sum_{j \in \mathbb{Z}/L} w_j \delta_{u_j}$ on $[-1,1]$ has mass $\mu_w(\{1\}) = w_0 \ge 1/3$ at $1$ and mean $\sum_j w_j u_j = \rho_1(s) = 0$.

- **Step 4 ("4. Lower bound.", lines 52–61): proved.**
  Since $\mu_w(\{1\}) = w_0 \ge 1/3$, $\nu := \frac{3}{2}(\mu_w - \frac{1}{3}\delta_1)$ is a probability measure on $[-1,1]$ of mean $\frac{3}{2}(0 - 1/3) = -1/2$ (using $\rho_1(s)=0$, i.e. consecutive layers differ). Convexity of $\Theta$ and Jensen's inequality give $\int \Theta \, d\nu \ge \Theta(-1/2)$, so $S(s) \ge \frac{1}{3}\Theta(1) + \frac{2}{3}\Theta(-1/2) = \sum_{k \in \mathbb{Z}} [3|k] x^{k^2} = S(ABC)$. Since $\rho_0(s) = 1 = [3|0]$ and $\rho_{-k}(s) = \rho_k(s)$, $S(s) - S(ABC) = 2 \sum_{k \ge 1} (\rho_k(s) - [3|k]) x^{k^2} \ge 0$.
  *Equality case:* Strict convexity of $\Theta$ forces $\nu = \delta_{-1/2}$, so $\mu_w = \frac{1}{3}\delta_1 + \frac{2}{3}\delta_{-1/2}$. Having $u_j = \cos(2\pi j/L) = -1/2$ requires $3 \mid L$ and $j \equiv \pm L/3 \pmod L$, giving $\rho_k(s) = \frac{1}{3} + \frac{2}{3}\cos(2\pi k/3) = [3|k]$, and $\rho_3(s) = 1 \implies s_{i+3} = s_i$ for all $i$. Conversely, if $s_{i+3} = s_i$ for all $i \in \mathbb{Z}/L$, **using $s_i \ne s_{i+1}$ again** gives $s_i \ne s_{i+1}$, $s_{i+1} \ne s_{i+2}$, and $s_{i+2} \ne s_{i+3} = s_i$, so lifted to $\mathbb{Z}$ the sequence is 3-periodic with 3 distinct letters per period, hence $\rho_k(s) = [3|k]$.

- **Step 5 ("5. Upper bound.", lines 63–67): proved.**
  Convexity of $\Theta$ on $[-1,1]$ gives the chord inequality $\Theta(u) \le \frac{1+u}{2}\Theta(1) + \frac{1-u}{2}\Theta(-1)$ for $u \in [-1,1]$, which is strict for $u \in (-1,1)$ by strict convexity of $\Theta$. Integrating against $\mu_w$ (mean $0$, again using $\rho_1(s) = 0$ from $s_i \ne s_{i+1}$) yields $S(s) \le \frac{1}{2}\Theta(1) + \frac{1}{2}\Theta(-1) = \sum_{k \in \mathbb{Z}} [2|k] x^{k^2} = S(AB)$, and $S(s) - S(AB) = 2 \sum_{k \ge 1} (\rho_k(s) - [2|k]) x^{k^2} \le 0$.
  *Equality case:* Strict convexity on $(-1,1)$ forces $\operatorname{supp}(\mu_w) \subseteq \{-1, 1\}$; total mass $1$ and mean $0$ force $\mu_w = \frac{1}{2}\delta_1 + \frac{1}{2}\delta_{-1}$, which requires $u_j = -1$ ($L$ even, $j = L/2$), giving $\rho_k(s) = \frac{1 + (-1)^k}{2} = [2|k]$ and $\rho_2(s) = 1 \implies s_{i+2} = s_i$ for all $i$. Conversely, $s_{i+2} = s_i$ **together with $s_i \ne s_{i+1}$** implies $\rho_k(s) = [2|k]$.

- **Corollary (energies, lines 69–83): gap** *(Gaussian part valid once $\tau \notin \Lambda$ is stated; positive-mixture / completely-monotone extension omits non-triviality and convergence hypotheses on the measure and omits the Tonelli justification for exchanging sums and integrals).*
  - *Reduction of Gaussian energy to $\rho_k$:* Represent $\{A, B, C\}$ by in-plane shifts $\{0, \tau, 2\tau\}$ with $3\tau \in \Lambda$ and $\tau \notin \Lambda$. By orthogonality of the layer planes and stacking axis, particles in layer $m+k$ have squared distance $|\lambda + (\sigma_{m+k}-\sigma_m)|^2 + k^2 h^2$ from $(\sigma_m, mh)$. When $s_{m+k} = s_m$ (frequency $\rho_k(s)$ over $m \in \mathbb{Z}/L$), the in-plane sum over $\lambda \in \Lambda$ is $\theta_0(\alpha)$; when $s_{m+k} \ne s_m$ (frequency $1 - \rho_k(s)$), $\sigma_{m+k} - \sigma_m \in \{\pm\tau, \pm 2\tau\} \equiv \{\pm\tau\} \pmod{\Lambda}$, and since $-\Lambda = \Lambda$ we have $\theta_{-\tau}(\alpha) = \theta_\tau(\alpha)$. Subtracting $1$ for the self-term $(k=0, \lambda=0)$ gives
    $$E_s(\alpha) = \theta_\tau(\alpha) \sum_{k \in \mathbb{Z}} x^{k^2} + \bigl(\theta_0(\alpha) - \theta_\tau(\alpha)\bigr) \sum_{k \in \mathbb{Z}} \rho_k(s) x^{k^2} - 1, \qquad x = e^{-\alpha h^2},$$
    so $E_{s_1}(\alpha) - E_{s_2}(\alpha) = 2\bigl(\theta_0(\alpha) - \theta_\tau(\alpha)\bigr) \sum_{k \ge 1} (\rho_k(s_1) - \rho_k(s_2)) x^{k^2}$ with **positive** prefactor $\theta_0(\alpha) - \theta_\tau(\alpha) > 0$.
  - *Poisson summation & "for every $\alpha > 0$, every $h > 0$ and every scale of $\Lambda$":* For $\alpha > 0$, $y \mapsto e^{-\alpha |y+v|^2}$ is in $\mathcal{S}(\mathbb{R}^2)$, so 2D Poisson summation applies absolutely and yields
    $$\theta_v(\alpha) = \frac{\pi}{\alpha \operatorname{covol}(\Lambda)} \sum_{\xi \in \Lambda^*} e^{-\pi^2 |\xi|^2 / \alpha} e^{2\pi \mathrm{i} \xi \cdot v} = \frac{\pi}{\alpha \operatorname{covol}(\Lambda)} \sum_{\xi \in \Lambda^*} e^{-\pi^2 |\xi|^2 / \alpha} \cos(2\pi \xi \cdot v).$$
    Hence $\theta_0(\alpha) - \theta_\tau(\alpha) = \frac{\pi}{\alpha \operatorname{covol}(\Lambda)} \sum_{\xi \in \Lambda^*} e^{-\pi^2 |\xi|^2/\alpha}(1 - \cos(2\pi \xi \cdot \tau)) > 0 \iff \tau \notin (\Lambda^*)^* = \Lambda$. Rescaling $(\Lambda, \tau) \mapsto (c\Lambda, c\tau)$ ($c > 0$) preserves $3(c\tau) \in c\Lambda$ and $c\tau \notin c\Lambda$ (equivalently rescales $\alpha \mapsto c^2 \alpha > 0$), while $\alpha > 0, h > 0 \implies 0 < x = e^{-\alpha h^2} < 1$. Thus the Gaussian result holds for every $\alpha > 0$, every $h > 0$, and every in-plane scale of $\Lambda$.
  - *Positive mixtures of Gaussians & sum/integral exchange:* See Findings F1-3 and F1-4 below. For $f_{a,u}(r^2) = e^{-\pi a r^2} + u a^{-3/2} e^{-\pi r^2/a}$ ($a > 0, u > 0$), the mixing measure $\mu = \delta_{\pi a} + u a^{-3/2} \delta_{\pi/a}$ is a finite 2-atom positive measure supported in $(0, \infty)$, so finite linearity applies directly and the corollary holds without issue for $f_{a,u}$.

---

### Step 1 Findings (in required format)

#### Finding F1-1
- **(a) File and line/step:** `experiments/K_stacking_extremes/PROPOSITION.md`, Step 1, line 27.
- **(b) Sentence or formula:** `F_a(j) = sum_i f_a(i) e^(-2 pi i ij/L)`
- **(c) Why it is wrong or unproved:** Typographic symbol collision: `i` denotes both $\sqrt{-1}$ and the summation index $i \in \mathbb{Z}/L$ in `i ij`.
- **(d) Short derivation:** Writing $m \in \mathbb{Z}/L$ for the summation index and $\mathrm{i} = \sqrt{-1}$ gives $F_a(j) = \sum_{m \in \mathbb{Z}/L} f_a(m) e^{-2\pi \mathrm{i} m j / L}$, matching the Fourier inversion used on line 28.
- **(e) Severity:** note.

#### Finding F1-2
- **(a) File and line/step:** `experiments/K_stacking_extremes/PROPOSITION.md`, Step 2, lines 40–45.
- **(b) Sentence or formula:** `Each factor is an affine function of u with positive slope, positive on [-1, 1] (at least (1 - x^(2n-1))^2 there). ... Moreover Theta = f g with f the product of the first two factors (a quadratic with positive leading coefficient) and g the product of the others (positive, non-decreasing, convex): Theta'' >= f'' g > 0.`
- **(c) Why it is wrong or unproved:** Two issues: (1) The $n$-th factor of the product on line 38 is $\Phi_n(u) = (1 - x^{2n})(1 + 2x^{2n-1}u + x^{4n-2})$, whose minimum on $[-1,1]$ (at $u=-1$) is $(1 - x^{2n})(1 - x^{2n-1})^2 < (1 - x^{2n-1})^2$ for $0 < x < 1$. (2) Writing $\Theta'' \ge f'' g > 0$ after taking the infinite-product limit omits why $g(u) > 0$ strictly (pointwise limits of positive numbers can be $0$) and why $g$ is $C^2$ (convex functions need not be $C^2$).
- **(d) Short derivation:** At $u=-1$, $\Phi_n(-1) = (1-x^{2n})(1-x^{2n-1})^2$. For $0 < x < 1$, $\sum_{n \ge 3} \sup_{|u| \le R} |\Phi_n(u) - 1| < \infty$ for every $R > 0$, so $g = \prod_{n \ge 3} \Phi_n$ converges locally uniformly on $\mathbb{C}$ to an entire ($C^\infty$) function, and $g(u) \ge g(-1) = \prod_{n \ge 3}(1-x^{2n})(1-x^{2n-1})^2 > 0$ because $\sum_{n \ge 3}(x^{2n} + 2x^{2n-1}) < \infty$ and every factor is in $(0,1)$. Since $f = \Phi_1 \Phi_2$ satisfies $f > 0$, $f' > 0$, and $f'' = 8x^4(1-x^2)(1-x^4) > 0$ on $[-1,1]$, $\Theta'' = f''g + 2f'g' + fg'' \ge f''g > 0$.
- **(e) Severity:** gap in the proof (easily closed).

#### Finding F1-3
- **(a) File and line/step:** `experiments/K_stacking_extremes/PROPOSITION.md`, Corollary, lines 70 & 77.
- **(b) Sentence or formula:** `tau the shift between two positions (3 tau in Lambda)` and `Poisson summation writes theta_v as a series with positive coefficients in the characters of v, so theta_0 > theta_tau (tier L).`
- **(c) Why it is wrong or unproved:** The condition $3\tau \in \Lambda$ alone does not exclude $\tau \in \Lambda$, for which all characters $e^{2\pi \mathrm{i} \xi \cdot \tau} = 1$ ($\xi \in \Lambda^*$) and $\theta_0(\alpha) = \theta_\tau(\alpha)$ (so strict inequality fails). One must state $\tau \notin \Lambda$ (satisfied by the triangular centroid shift $\tau = \frac{1}{3}(e_1 + e_2)$).
- **(d) Short derivation:** By 2D Poisson summation, $\theta_0(\alpha) - \theta_\tau(\alpha) = \frac{\pi}{\alpha \operatorname{covol}(\Lambda)} \sum_{\xi \in \Lambda^*} e^{-\pi^2 |\xi|^2/\alpha}(1 - \cos(2\pi \xi \cdot \tau))$. Since every coefficient is $> 0$ and $1 - \cos(2\pi \xi \cdot \tau) \ge 0$, the difference is $> 0$ iff $\exists \xi \in \Lambda^*$ with $\xi \cdot \tau \notin \mathbb{Z}$, i.e., iff $\tau \notin (\Lambda^*)^* = \Lambda$.
- **(e) Severity:** wording / minor gap in hypothesis statement.

#### Finding F1-4
- **(a) File and line/step:** `experiments/K_stacking_extremes/PROPOSITION.md`, Corollary, lines 81–83.
- **(b) Sentence or formula:** `The same holds for every positive mixture of Gaussians, so for every completely monotone function of the squared distance whose sums converge (Bernstein), and in particular for f_{a,u} of FOUNDATIONS with u > 0.`
- **(c) Why it is wrong or unproved:** Three omissions:
  1. *Positivity of the measure alone is not sufficient:* In *"The same holds for every positive mixture of Gaussians"*, convergence is not stated (unlike the second clause): a positive measure $\mu$ on $[0,\infty)$ requires $\phi(t) = \int_{[0,\infty)} e^{-\alpha t}\,d\mu(\alpha) < \infty$ ($\forall t > 0$) and $\int_{[0,1]} \alpha^{-3/2}\,d\mu(\alpha) < \infty$ (in particular $\mu(\{0\}) = 0$; e.g. $d\mu(\alpha) = d\alpha$, $\phi(r^2) = r^{-2}$, diverges in 3D).
  2. *Strict equality cases fail for the zero potential:* $\phi \equiv 0$ ($\mu = 0$) is completely monotone on $(0,\infty)$ and its lattice sums converge, yet $E^\phi(ABC) = E^\phi(s) = E^\phi(AB) = 0$ for every stacking $s$, contradicting *"The same holds [with equality only for the cubic, resp. hexagonal, stacking]"*. One must assume $\phi$ is non-zero / non-constant ($\mu((0,\infty)) > 0$).
  3. *Sum-integral exchange is unproved (and cannot be applied term-by-term to the displayed formula when $\mu((0,\infty)) = \infty$):* For completely monotone potentials singular at $0$ whose 3D sums converge (e.g. $\phi(r^2) = r^{-4}$, $d\mu(\alpha) = \alpha\,d\alpha$, $\mu((0,\infty)) = \infty$), integrating line 74 term-by-term produces $\infty - \infty$ from the $(k=0,\lambda=0)$ term in $\theta_0(\alpha)$ and the $-1$ self-term.
- **(d) Short derivation:** Assume $\phi(t) = \int_{[0,\infty)} e^{-\alpha t}\,d\mu(\alpha)$ with $\mu \ge 0$, $\phi(t) < \infty$ for $t > 0$, $\mu((0,\infty)) > 0$, and $E^\phi(AB) < \infty$. Then $\lim_{t \to \infty} \phi(t) = 0 \implies \mu(\{0\}) = 0$, and $\mu((0,N]) \le e^{Nt}\phi(t) < \infty$ ($\forall N \ge 1$), so $\mu$ is $\sigma$-finite on $(0,\infty)$. Writing the spatial sum *with $q = p_m$ already removed*, every integrand $e^{-\alpha |q - p_m|^2} > 0$, so Tonelli's theorem gives $E^\phi(s) = \frac{1}{L}\sum_{m \in \mathbb{Z}/L}\sum_{q \in \mathcal{P}_s \setminus \{p_m\}} \int_{(0,\infty)} e^{-\alpha |q - p_m|^2}\,d\mu(\alpha) = \int_{(0,\infty)} E_s(\alpha)\,d\mu(\alpha) \le E^\phi(AB) < \infty$. Subtracting finite integrals yields $E^\phi(s) - E^\phi(ABC) = \int_{(0,\infty)} (E_s(\alpha) - E_{ABC}(\alpha))\,d\mu(\alpha) \ge 0$ (and $\le 0$ against $AB$). Since $(0,\infty) = \bigcup_{n \ge 1} [1/n, n]$ and $\mu((0,\infty)) > 0$, some $[1/n, n]$ has $\mu([1/n, n]) > 0$; continuity and strict positivity of $\alpha \mapsto E_s(\alpha) - E_{ABC}(\alpha)$ on $[1/n, n]$ for non-cubic $s$ force a strictly positive integral. (For $f_{a,u}$ with $a>0, u>0$, $\mu = \delta_{\pi a} + u a^{-3/2}\delta_{\pi/a}$ is finite and supported in $(0,\infty)$, so finite linearity already suffices.)
- **(e) Severity:** gap in the proof (for the general mixture/Bernstein statement; does not affect $f_{a,u}$ with $a>0, u>0$).

---

## Step 2 — Independent exact-arithmetic recomputation (periods 2 to 8, plus 2 to 12 comparison)

Script: `$OUT/scripts/step2_exact_words.py`
Raw output: `$OUT/outputs/step2_exact_words.txt`

### Method and rigorous tail bound
- From the Proposition's definition, $\rho_k(s) = n_{k \bmod L}(s)/L$ where $n_r(s) = \#\{i \in \{0,\dots,L-1\} : s_i = s_{(i+r)\bmod L}\} \in \{0,\dots,L\}$.
- For $d \in \{2, 3\}$, $|c_k^{(d)}| := |\rho_k(s) - [d|k]| \le 1$ for every $k \ge 1$. Truncating at $K = 70$, write $k = K + 1 + m$ ($m \ge 0$); then $k^2 = (K+1)^2 + 2(K+1)m + m^2 \ge (K+1)^2 + (2K+3)m$, so for $0 < x < 1$:
  $$\left|\sum_{k = K+1}^{\infty} (\rho_k(s) - [d|k]) x^{k^2}\right| \le \sum_{m=0}^{\infty} x^{(K+1)^2 + (2K+3)m} = \frac{x^{(K+1)^2}}{1 - x^{2K+3}} =: B_K(x).$$
  At $K = 70$ and the largest test point $x = 19/20$, $B_{70}(19/20) = \frac{(19/20)^{5041}}{1 - (19/20)^{143}} < 5.069646 \times 10^{-113}$.
- Every partial sum $\sum_{k=1}^{70} (\rho_k(s) - [d|k])(j/20)^{k^2}$ and ceiling tail bound was evaluated in 100% exact Python arbitrary-precision integers over the common denominator $L \cdot 20^{70^2}$. Equality to $0$ for all $k \ge 1$ was checked algebraically over the full period $1 \le k \le \operatorname{lcm}(L, d)$.

### Results on all periodic words of period $L = 2..8$ over $\{A, B, C\}$ ($s_i \ne s_{i+1}$ cyclically)
- **Word counts:** $6 + 6 + 18 + 30 + 66 + 126 + 258 = 510$ words ($= 2^L + 2(-1)^L$, or $85$ canonical `AB...` words), tested at $x = j/20$, $j = 1,\dots,19$ ($9,690$ `(word, x)` pairs per inequality).
- **Inequality 1 ($\sum_{k \ge 1} (\rho_k(s) - [3|k]) x^{k^2} \ge 0$):** **0 violations.**
  - **Exact equality ($= 0$):** Holds on **12 words** (`ABC, ACB, BAC, BCA, CAB, CBA` at $L=3$ and their squares `ABCABC, ACBACB, BACBAC, BCABCA, CABCAB, CBACBA` at $L=6$), which are **precisely** the words satisfying $s_{i+3} = s_i$ for all $i \in \mathbb{Z}/L$, and nowhere else (all other $498 \times 19 = 9,462$ pairs are certified strictly $> 0$).
  - **Least positive value (divided by $x^4$):** **`0.002547608392...`** (matches producer's `0.002548 x^4`), attained at **`ABACBC`** (and its 17 cyclic shifts / letter permutations, 18 symmetry-equivalent words of period $L = 6$) at **$x = 19/20$**.
- **Inequality 2 ($\sum_{k \ge 1} (\rho_k(s) - [2|k]) x^{k^2} \le 0$):** **0 violations.**
  - **Exact equality ($= 0$):** Holds on **24 words** (`AB, AC, BA, BC, CA, CB` at $L=2$ and their repetitions at $L=4, 6, 8$), which are **precisely** the words satisfying $s_{i+2} = s_i$ for all $i \in \mathbb{Z}/L$, and nowhere else (all other $486 \times 19 = 9,234$ pairs are certified strictly $< 0$).
  - **Least positive magnitude $-\sum_{k \ge 1} (\rho_k(s) - [2|k]) x^{k^2} / x^4$:**
    - **For periods $L = 2..8$:** **`0.250000000000...`** ($= \frac{1}{4} + \frac{1}{4}(1/20)^{12} + \dots$, i.e. $x^4 / 4$), attained at **`ABABABAC`** ($L = 8$, plus its 47 cyclic shifts / letter permutations) at **$x = 1/20$**, because $1 - \rho_2(s) = 2/L_{\max,\text{even}} = 2/8 = 1/4$.
    - **Comparison on periods $L = 2..12$ (1,365 canonical `AB...` words, $25,935$ pairs):** Re-running the same exact check up to $L = 12$ reproduces **0 violations**, minimum of `sum1 / x^4` still **`0.002547608392...`** at `ABACBC` ($x = 19/20$), and minimum of `(-sum2) / x^4` equal to **`0.166666666667...`** ($= \frac{1}{6} + O((1/20)^{12})$, matching the producer's $x^4/6$), attained at $L = 12$, **`ABABABABABAC`** (where $1 - \rho_2 = 2/12 = 1/6$), at **$x = 1/20$**. (No finding against the producer here: the producer tested $L = 2..12$, where $2/L_{\max,\text{even}} = 1/6$, whereas restricting to $L = 2..8$ gives $2/8 = 1/4$.)

---

## Step 3 — Attempts to break the statement (direct 3D sums, dropped neighbour hypothesis, negative weight)

Script: `$OUT/scripts/step3_break_attempts.py`
Raw output: `$OUT/outputs/step3_break_attempts.txt`

### 3(a) Independent direct 3D spatial box enumeration of Gaussian energy per site
- **Geometry:** In-plane triangular lattice $\Lambda = \mathbb{Z}(1,0) \oplus \mathbb{Z}(\frac{1}{2}, \frac{\sqrt{3}}{2})$ (nearest-neighbour distance $1$), shifts $A \mapsto (0,0)$, $B \mapsto \tau = (\frac{1}{2}, \frac{\sqrt{3}}{6})$, $C \mapsto 2\tau = (1, \frac{\sqrt{3}}{3})$, ideal spacing $h_{\text{ideal}} = \sqrt{2/3} \approx 0.81650$.
- **Rigorous 3D truncation bound:** Distinct sites in $\mathcal{P}_s$ have Euclidean distance $\ge \min(1, h)$, so open half-balls $B^-(q, r_0) = \{y \in B(q, r_0) : (y-q)\cdot(q-p_m) \le 0\}$ of radius $r_0 = \frac{1}{2}\min(1, h)$ and volume $\frac{2}{3}\pi r_0^3$ are pairwise disjoint and satisfy $|y - p_m|^2 \le |q - p_m|^2 + r_0^2$. Enumerating an explicit integer box $[-N_1, N_1] \times [-N_2, N_2] \times [-K, K]$ enclosing $\{|q - p_m| \le R\}$ gives
  $$0 < E_s(\alpha) - E_{\text{box}}(s, \alpha) \le \frac{6 e^{\alpha r_0^2}}{r_0^3}\left(\frac{R - r_0}{2\alpha} + \frac{1}{4\alpha^2(R - r_0)}\right)e^{-\alpha(R - r_0)^2},$$
  evaluated to $\le 7.73 \times 10^{-18}$ across all 9 runs, combined with a conservative outward float64 rounding bound ($\le 5.91 \times 10^{-10}$ at $\alpha = 0.6$, $\le 5.42 \times 10^{-11}$ at $\alpha = 1.5$, $\le 5.90 \times 10^{-12}$ at $\alpha = 3.0$).
- **Result across all 9 $(\alpha, h)$ combinations ($\alpha \in \{0.6, 1.5, 3.0\}$, $h/h_{\text{ideal}} \in \{0.8, 1.0, 1.3\}$):**
  In **every single case** (9/9), the interval-certified strict ordering
  $$E(ABC) < E(ABACBC) < E(ABAC) < E(AB)$$
  holds, so both $E(ABC) < E(ABAC) < E(AB)$ and $E(ABC) < E(ABACBC) < E(AB)$ hold every time:
  - $\alpha = 0.6$: $h/h_{\text{id}} = 0.8 \implies E = (20.179853135608, \, 20.179853137515, \, 20.179853138736, \, 20.179853144570)$; $h/h_{\text{id}} = 1.0 \implies (15.943882510677, \, \dots, \, 15.943882516401)$; $h/h_{\text{id}} = 1.3 \implies (12.033767675981, \, \dots, \, 12.033767678082)$.
  - $\alpha = 1.5$: $h/h_{\text{id}} = 0.8 \implies (4.359030853944, \, 4.359190483691, \, 4.359270418940, \, 4.359530985741)$; $h/h_{\text{id}} = 1.0 \implies (3.288324146776, \, 3.288364749407, \, 3.288385051102, \, 3.288446786610)$; $h/h_{\text{id}} = 1.3 \implies (2.318320889665, \, 2.318323493450, \, 2.318324795343, \, 2.318328702692)$.
  - $\alpha = 3.0$: $h/h_{\text{id}} = 0.8 \implies (0.960748596039, \, 0.961286355471, \, 0.961555235360, \, 0.962364563827)$; $h/h_{\text{id}} = 1.0 \implies (0.615360399509, \, 0.615390684400, \, 0.615405826845, \, 0.615451258307)$; $h/h_{\text{id}} = 1.3 \implies (0.378770144946, \, 0.378770266273, \, 0.378770326937, \, 0.378770508929)$.

### 3(b) Dropping the hypothesis "consecutive layers differ" ($s_i \ne s_{i+1}$)
- **Inequality 2 ($\sum_{k \ge 1}(\rho_k(s) - [2|k]) x^{k^2} \le 0$) FAILS immediately:**
  - For $s = \mathtt{AA}$ ($L=2$, $\rho_k \equiv 1$) at $x = 1/2$: $\sum_{k \ge 1}(\rho_k - [2|k])(1/2)^{k^2} = \sum_{k \text{ odd}} 2^{-k^2} = 0.501953154802\dots > 0$.
  - For non-constant $s = \mathtt{AAB}$ ($L=3$, $\rho_1 = \rho_2 = 1/3, \rho_3 = 1$) at $x = 1/2$: $\sum_{k \ge 1}(\rho_k - [2|k])(1/2)^{k^2} = 0.126942962408\dots > 0$.
  - In fact, among all $3^2 + \dots + 3^8 = 9,837$ unrestricted words over $\{A, B, C\}$, **all $9,327$ words** with at least one equal adjacent pair fail Inequality 2 at $x = 1/20$.
- **Crucial mathematical finding on Inequality 1 ($\sum_{k \ge 1}(\rho_k(s) - [3|k]) x^{k^2} \ge 0$):**
  - Dropping $s_i \ne s_{i+1}$ **alone** while keeping the 3-letter alphabet $\{A, B, C\}$ **CANNOT make Inequality 1 (`>= 0`) fail for any periodic word $s$ or any $0 < x < 1$**!
  - *Proof:* Without $s_i \ne s_{i+1}$, we still have $w_0 \ge 1/3$ (from 3 letters) and $\int u \, d\mu_w = \rho_1(s) \in [0, 1]$, so $\nu = \frac{3}{2}(\mu_w - \frac{1}{3}\delta_1)$ is still a probability measure on $[-1, 1]$ with mean $-\frac{1}{2} + \frac{3}{2}\rho_1(s) \in [-\frac{1}{2}, 1]$. By Jensen's inequality and the fact that $\Theta'(u) > 0$ on $[-1, 1]$ (every factor in Step 2 is positive with positive slope),
    $$S(s) \ge \frac{1}{3}\Theta(1) + \frac{2}{3}\Theta\!\left(-\frac{1}{2} + \frac{3}{2}\rho_1(s)\right) \ge \frac{1}{3}\Theta(1) + \frac{2}{3}\Theta(-1/2) = S(ABC),$$
    with strict inequality whenever $\rho_1(s) > 0$. Exhaustive exact evaluation across all $9,837$ unrestricted 3-letter words of length $2..8$ confirms **0 failures** of Inequality 1.
  - *What DOES fail in the first statement when dropping $s_i \ne s_{i+1}$ over $\{A, B, C\}$:* the **converse equality characterization** (*"The first is an equality exactly when $s_{i+3} = s_i$ for every $i$"*). For $s = \mathtt{AAA}$, $s_{i+3} = s_i$ holds for every $i$, yet at $x = 1/2$, $\sum_{k \ge 1}(\rho_k(\mathtt{AAA}) - [3|k])(1/2)^{k^2} = 0.562515288591\dots > 0 \ne 0$.
  - *To break Inequality 1 (`>= 0`) itself:* one must drop the 3-letter alphabet constraint (which breaks $w_0 \ge 1/3$): over 4 letters $\{A, B, C, D\}$, the valid word $s = \mathtt{ABCD}$ ($s_i \ne s_{i+1}$, $\rho_k = [4|k]$) gives at $x = 1/2$:
    $$\sum_{k \ge 1}(\rho_k(\mathtt{ABCD}) - [3|k])(1/2)^{k^2} = -2^{-9} + 2^{-16} - \dots = -0.001937866225\dots < 0.$$

### 3(c) One negative weight in a Gaussian mixture produces a certified reversal
- Using the FOUNDATIONS two-Gaussian form $f_{a,u}(r^2) = e^{-\pi a r^2} + u a^{-3/2} e^{-\pi r^2/a}$ at covolume-1 ideal close-packed density ($h = h_{\text{ideal}}$, $r^2$ scaled by $2^{1/3}$) with $a = 3$ and **one negative weight $u = -1$** ($w_2 = -3^{-3/2} \approx -0.192450$), direct 3D box enumeration certifies a **complete order reversal**:
  - $E_f(AB) = -0.807588379006 \pm 1.28 \times 10^{-11}$
  - $E_f(ABAC) = -0.807581799743 \pm 1.28 \times 10^{-11}$
  - $E_f(ABACBC) = -0.807579660388 \pm 1.28 \times 10^{-11}$
  - $E_f(ABC) = -0.807575382020 \pm 1.28 \times 10^{-11}$
  Here $E_f(AB) < E_f(ABAC) < E_f(ABACBC) < E_f(ABC)$ with $E_f(AB) - E_f(ABC) = -1.299699 \times 10^{-5} < 0$.

---

## Step 4 — Line-by-line audit of `RESULT.md` against `k_output.txt` and `k_faults_output.txt`

### Line-by-line verification of copied numbers and counts
- **Header & preregistration hash (`RESULT.md` lines 3–5):** `sha256sum -c experiments/K_stacking_extremes/PREREG.sha256` passes (`prereg/K_stacking_extremes.md: OK`), and `git log` confirms commit `a59b8d6` (`tag: prereg/K`) precedes the run commit `5afa097`.
- **Frozen predictions table (`RESULT.md` lines 22–32) vs `k_output.txt` & `k_faults_output.txt`:**
  - `K1 count` (`1365 words, 25935 cases`): matches `k_output.txt` line 1 (`1365 * 19 = 25935`).
  - `K1a` (`violations 0; cubic cases 76; least value / x^4 >= 0.002548 (word ABACBC, x = 19/20)`): matches `k_output.txt` line 2 verbatim (`4` cubic words starting `AB` in periods `2..12` $\times 19 = 76$). See Finding F4-2 on the upward rounding in `>= 0.002548`.
  - `K1b` (`violations 0; hexagonal cases 114; least absolute value / x^4 >= 0.166667 (word ABABABABABAC, x = 1/20)`): matches `k_output.txt` line 3 (`|value|` written `absolute value` to avoid Markdown table pipe collision; `6` hexagonal words $\times 19 = 114$). See Finding F4-2 on the upward rounding in `>= 0.166667`.
  - `K2` (`9 of 9 lines pass`): matches `k_output.txt` lines 4–12 (3 `K2a` + 3 `K2b` + 3 `K2c` = 9 `PASS` lines).
  - `K3` (`17 intermediate words x 108 points = 1836 cases; not certified: 0; least gap / (E(AB) - E(ABC)) = 0.03491 at ('ABACBC', 16, '2', '2', '0.92')`): matches `k_output.txt` line 13 verbatim ($21 - 3 - 2 + 1 = 17$ words $\times 108 = 1836$).
  - `K5` (`4.453e-6 (P6 VERIFY prints 4.453e-6); 3.555e-10 (P6 VERIFY prints 3.555e-10)`): matches `k_output.txt` lines 14–17 verbatim.
  - `K4` (`12 of 12 points: [(3, '0.9', '-0.5', '-4.63e-6'), (3, '0.9', '-1', '-9.26e-6'), (3, '0.9', '-2', '-1.85e-5'), (3, '1.1', '-0.5', '-2.23e-6')]`): matches `k_output.txt` line 18 verbatim.
  - `planted faults` (`5 caught, 0 missed, of 5`) and summary block (`RESULT.md` lines 34–41): `18 PASS, 0 FAIL, exit 0` matches `k_output.txt` lines 1–20; the 6 indented fault summary lines match `k_faults_output.txt` lines 1, 2, 6, 10, 12, 15 character-for-character.
- **Remarks (`RESULT.md` lines 44–54):**
  - `K1` remark (`0.002548 x^4 at ABACBC, x = 19/20, and x^4/6`): consistent as rounded values.
  - `K4` remark (`-4.63e-6, -9.26e-6, -1.85e-5 at a = 3, 0.9 rho*`, proportional to $u$): matches `k_output.txt` line 18.
  - `Least gap in K3` (`0.0349` at `a = 16, 2 rho*, u = 2, spacing 0.92 x ideal` for `ABACBC`): matches `0.03491` rounded to 3 significant digits.
  - `K1 fault k1_no_neighbour_rule` (`RESULT.md` lines 50–51): **FALSE interpretation** — see Finding F4-1 below.

### Step 4 Findings (in required format)

#### Finding F4-1
- **(a) File and line/step:** `experiments/K_stacking_extremes/RESULT.md`, Remarks, lines 50–51.
- **(b) Sentence or formula:** `- **K1 fault k1_no_neighbour_rule.** Both inequalities fail when equal consecutive letters are allowed (323 and 5137 violations among words of period 2..6): the hypothesis "consecutive layers differ" is used.`
- **(c) Why it is wrong or unproved:** The claim *"Both inequalities fail when equal consecutive letters are allowed (323 and 5137 violations...)"* is **mathematically false** for the first inequality. As proved in Step 3(b), $\sum_{k \ge 1}(\rho_k(s) - [3|k]) x^{k^2} \ge 0$ holds for **every** periodic word over $\{A, B, C\}$ even when equal consecutive letters are allowed (**0** inequality failures!). In `kcheck.py` lines 77 & 81–83 (`cubic = all(w[i] == w[(i + 3) % period] ...); if cubic: bad1 += 0 if d1 == 0 else 1`), the `323` violations reported by `K1a` in `k_faults_output.txt` line 13 are $17 \text{ words} \times 19 \text{ x-values} = 323$ cases where $s_{i+3} = s_i$ holds on a non-cubic word with equal neighbours (`AA`; `AAA, AAB, AAC, ABA, ABB, ACA, ACC`; `AAAA`; `AAAAA`; and 7 words at $L=6$) and the sum is **strictly positive** ($d_1 > 0 \ne 0$) — i.e., failures of the **converse equality characterization** ($s_{i+3}=s_i \implies \text{sum}=0$), not of the inequality $\ge 0$.
- **(d) Short derivation:** Among the $\sum_{L=2}^6 3^{L-1} = 363$ words starting with `A` ($6,897$ cases), $21$ satisfy $s_{i+3} = s_i$ (`cubic cases 399` $= 21 \times 19$ in `k_faults_output.txt` line 13): $4$ genuine cubic words (`ABC, ACB, ABCABC, ACBACB`, $76$ cases) give $d_1 = 0$, while the other $17$ ($323$ cases) give $d_1 > 0$; all remaining $342$ words ($6,498$ cases) pass `d1 - period * t_int > 0`.
- **(e) Severity:** error (misstatement of what `K1a` failed on in `RESULT.md`; the Proposition itself remains true because the Proposition asserts both the inequalities and the exact equality conditions).

#### Finding F4-2
- **(a) File and line/step:** `experiments/K_stacking_extremes/RESULT.md`, lines 25–26 (copied from `k_output.txt`, lines 2–3, formatted by `kcheck.py`, lines 105 & 107).
- **(b) Sentence or formula:** `least value / x^4 >= 0.002548 (word ABACBC, x = 19/20)` and `least absolute value / x^4 >= 0.166667 (word ABABABABABAC, x = 1/20)`.
- **(c) Why it is wrong or unproved:** Both printed inequalities use `>=` in front of a number rounded **upward** by `{float(c[0]):.6f}`, making the literal `>=` statements false by $\sim 4 \times 10^{-7}$ and $\sim 3.3 \times 10^{-7}$: the exact minima on the tested set are `0.002547608392... < 0.002548` and `0.166666666666666707... < 0.166667`. A printed lower bound after `>=` should be rounded downward (`>= 0.002547` and `>= 0.166666`) or printed with `approx` / `=`.
- **(d) Command / derivation:** `python3 $OUT/scripts/step2_exact_words.py` certifies `sum1 / x^4 in [0.002547608392, 0.002547608392]` at `ABACBC`, $x=19/20$, and `-sum2 / x^4 in [0.166666666667, 0.166666666667]` ($= \frac{1}{6} + \frac{1}{6}(1/20)^{12} + \dots < 0.166667$) at `ABABABABABAC`, $x=1/20$.
- **(e) Severity:** wording.

#### Finding F4-3
- **(a) File and line/step:** `experiments/K_stacking_extremes/RESULT.md`, Statement, lines 10–11 and 16–18.
- **(b) Sentence or formula:** `for every alpha, every layer spacing and every in-plane scale ... By positivity the same holds for every positive mixture of Gaussians` (lines 10–11); `So hexagonal close packing, at any c/a, and every other stacking of triangular layers, lies strictly above a lattice, for all a, u > 0 and densities. P6-10 ("hcp lies above the lower of FCC and BCC", tier X, four points) then holds in sign for all parameters;` (lines 16–18).
- **(c) Why it is wrong or unproved:**
  1. Line 10 drops `> 0` on `alpha`, layer spacing, and in-plane scale (`PROPOSITION.md` line 78 correctly requires `alpha > 0, h > 0`); line 11 repeats `every positive mixture of Gaussians` without summability or non-triviality ($\mu((0,\infty)) > 0$, Finding F1-4).
  2. Lines 16–17: *"hexagonal close packing, at any c/a, and every other stacking of triangular layers, lies strictly above a lattice"* omits **"non-cubic"** (*"every other stacking"* includes cubic `ABC`, which *is* that lattice rather than lying strictly above it).
  3. Lines 17–18: *"P6-10 ('hcp lies above the lower of FCC and BCC'...) then holds in sign for all parameters"* drops the qualifier **"at the ideal spacing"** (which was stated in `prereg/K_stacking_extremes.md` line 31): at non-ideal $c/a \ne \sqrt{8/3}$, the `ABC` stacking of the same layers is rhombohedral, not FCC, so Track K alone does not compare non-ideal-spacing $\text{hcp}(c/a)$ against $\min(\text{FCC}, \text{BCC})$.
- **(d) Short derivation:** At $c/a \ne \sqrt{8/3}$, Corollary gives $E(\text{hcp}(c/a)) > E(L_{\text{rhomb}}(c/a))$; only at $c/a = \sqrt{8/3}$ is $L_{\text{rhomb}} = \text{FCC}$, giving $E(\text{hcp}_{\text{ideal}}) > E(\text{FCC}) \ge \min(E(\text{FCC}), E(\text{BCC}))$.
- **(e) Severity:** wording.

---

## Step 5 — Re-run of `kcheck.py` and independent mutant test

### 5(a) Exact re-run of `experiments/K_stacking_extremes/kcheck.py`
- Command run:
  `taskset -c 2,3 nice -n 10 $PY -I experiments/K_stacking_extremes/kcheck.py`
- Raw output saved to: `$OUT/outputs/step5_kcheck_rerun.txt`
- Comparison with `experiments/K_stacking_extremes/k_output.txt`: **`diff -u` is empty (byte-for-byte identical, 18 PASS, 0 FAIL, exit 0, runtime 12 s).**
- Code audit of `klib.py` against `p6lib.py`: `klib.shifted`, `klib.theta_stack` (rectangular two-sublattice decomposition of the triangular layer, centroid shift `1/3` along the $\sqrt{3}d$ axis, period-$L$ layer sum `shifted(sz, j/n)`), and `klib.energy` (unit-covolume scaling $d = (2/(\sqrt{3}\gamma))^{1/3}$ and density scaling $c = r^{2/3}$ dividing both Gaussian exponents) are algebraically exact.

### 5(b) Verifier mutant of `kcheck.py`
- Mutant script: `$OUT/scripts/kcheck_mutant_xk.py`
- Raw output: `$OUT/outputs/step5_kcheck_mutant_xk.txt`
- **Mutation (`k1_linear_exponent`):** On line 65 of `kcheck.py`, replaced the Gaussian exponent `k * k` ($x^{k^2}$) with linear `k` ($x^k$):
  `pw = [j ** k * DEN ** (KMAX * KMAX - k) for k in range(KMAX + 1)]`.
- **Result: CAUGHT (`17 PASS, 1 FAIL`, `exit 1`).** `K1a` fails with `violations 21` (`FAIL K1a ... | violations 21; cubic cases 76; least value / x^4 >= 0.002484 (word ABACBACBACBC, x = 19/20)`), because although the infinite series $\sum_{k \ge 1}(\rho_k - [3|k])x^k$ is still positive (the Poisson kernel $\frac{1-x^2}{1 - 2xu + x^2}$ is also convex on $[-1,1]$), truncating $x^k$ at $KMAX = 60$ ($3 \mid 60$, $(19/20)^{60} \approx 0.046$) makes the partial sum dip negative on 21 high-$x$ cases.
- **Coverage note exposed by the mutant (`Finding F5-1`):** On that same mutant run, `K1b` printed `PASS K1b ... | least |value| / x^4 >= 0.657191 (word ABABABABABAC, x = 7/10)` — passing despite `0.657191` violating the preregistered `1/6 within 1e-4` prediction!

#### Finding F5-1
- **(a) File and line/step:** `experiments/K_stacking_extremes/kcheck.py`, lines 104–107 (and lines 155–186).
- **(b) Sentence or formula:** `check("K1a ...", bad1 == 0, ...)` and `check("K1b ...", bad2 == 0, ...)`; `k5()` testing `K.energy` only at default `u = 1` and `IDEAL` spacing.
- **(c) Why it is wrong or unproved:** Two minor test-harness blind spots (not errors in `klib.py`, whose formulas were verified directly by hand): (1) `K1a` and `K1b` only assert `bad1 == 0` and `bad2 == 0` in `check(...)` without asserting the preregistered quantitative bounds `0.0025 <= c[0] <= 0.0026` and `abs(h[0] - Fraction(1,6)) < Fraction(1, 10000)` (unlike `K5`, which asserts the printed value); (2) `K3`, `K5`, and `K4` only ever evaluate energy *differences* between stackings (`K5` only at `u = 1`, while `K3`/`K4` only check signs for `u != 1`), so a hypothetical mutation in `K.energy` altering the `u != 1` magnitude while preserving `sign(u)` and `u = 1` (e.g. `u**3`) or altering the `- 1` self-term would not fail `kcheck.py`.
- **(d) Command:** `$PY -I $OUT/scripts/kcheck_mutant_xk.py` (passes `K1b` with `0.657191` instead of `0.166667`, though caught by `K1a`).
- **(e) Severity:** note.

---

VERDICT: accept_with_notes
NOT CHECKED: External literature (Betermin-Petrache arXiv:1607.08716, Coulangeon-Schurmann arXiv:1802.02072) and upstream round9.tex; end-to-end execution of `kcheck.py --all` (fault counts were audited analytically and against `k_faults_output.txt`); independent verification of `p6lib.py` beyond inspecting its definitions; non-periodic stackings (outside the Proposition's periodic statement).
