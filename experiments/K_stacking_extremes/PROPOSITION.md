# Track K — statement and proof (producer text, read by nobody else yet)

Transcribed from the round-9 text of the public repository `SocrateAI-Scientific-Agora-RamanujanNeuroSymbolic`
(`docs/elenchus/autoresearch/paper_principles/round9.tex`, H103 and H104 there). **Tier C.** Not in Lean; read by no
human and by no model of another family. Not claimed to be new (see the preregistration, section 0).

## Setting
A stacking of triangular layers is a word in the letters A, B, C (the three positions of a layer) in which consecutive
letters differ; ABC repeated is the cubic stacking, AB repeated the hexagonal one. For a periodic stacking write s for
one period, a map from Z/L to {A, B, C}, and

    rho_k(s) = #{ i in Z/L : s_i = s_{i+k} } / L        (k in Z),

the proportion of layers that have a layer of the same letter k steps above. [d|k] is 1 when d divides k, else 0.

## Proposition
Let L >= 2, s: Z/L -> {A, B, C} with s_i != s_{i+1} for every i, and 0 < x < 1. Then

    sum_{k>=1} (rho_k(s) - [3|k]) x^(k^2) >= 0      and      sum_{k>=1} (rho_k(s) - [2|k]) x^(k^2) <= 0.

The first is an equality exactly when s_{i+3} = s_i for every i (cubic), the second exactly when s_{i+2} = s_i for
every i (hexagonal).

## Proof
**1. A spectral measure.** For a letter a let f_a be the indicator of {i : s_i = a} on Z/L and
F_a(j) = sum_i f_a(i) e^(-2 pi i ij/L). Fourier inversion on Z/L gives
sum_i f_a(i) f_a(i+k) = (1/L) sum_j |F_a(j)|^2 e^(2 pi i jk/L). With w_j = L^(-2) sum_a |F_a(j)|^2 >= 0, w_{-j} = w_j:

    rho_k(s) = sum_{j in Z/L} w_j cos(2 pi jk/L).

Three facts: the total mass is sum_j w_j = rho_0 = 1; the mass at j = 0 is w_0 = sum_a (#{i : s_i = a}/L)^2 >= 1/3
(Cauchy-Schwarz for three numbers of sum 1); and sum_j w_j cos(2 pi j/L) = rho_1 = 0 because consecutive letters differ.

**2. A convex function.** By Jacobi's triple product, for u = cos(theta),

    sum_{k in Z} x^(k^2) cos(k theta) = Theta(u),   Theta(u) = prod_{n>=1} (1 - x^(2n)) (1 + 2 x^(2n-1) u + x^(4n-2)).

Each factor is an affine function of u with positive slope, positive on [-1, 1] (at least (1 - x^(2n-1))^2 there). A
product of two positive, non-decreasing, convex functions is positive, non-decreasing and convex
((fg)'' = f''g + 2f'g' + fg''), so every partial product is convex on [-1, 1], and so is the limit Theta. Moreover
Theta = f g with f the product of the first two factors (a quadratic with positive leading coefficient) and g the
product of the others (positive, non-decreasing, convex): Theta'' >= f'' g > 0. Theta is strictly convex.

**3. The sum as an integral.** With u_j = cos(2 pi j/L) and S(s) = sum_{k in Z} rho_k(s) x^(k^2), steps 1 and 2 give
S(s) = sum_j w_j Theta(u_j): the integral of Theta against a probability measure w on [-1, 1] of mean 0, with mass at
least 1/3 at the point 1 (only j = 0 has u_j = 1).

**4. Lower bound.** Write w = (1/3) delta_1 + (2/3) nu. Then nu is a probability measure on [-1, 1] (non-negative
because w_0 >= 1/3) of mean (3/2)(0 - 1/3) = -1/2. Jensen: the integral of Theta against nu is at least Theta(-1/2),
so S(s) >= (1/3) Theta(1) + (2/3) Theta(-1/2), which is S(ABC) (there L = 3, w_0 = w_1 = w_2 = 1/3,
u_1 = u_2 = -1/2, and rho_k(ABC) = [3|k]). Since rho_0 = 1 for every word and rho_{-k} = rho_k, the difference of the
two sides is twice the first sum of the statement. Equality: strict convexity forces nu = delta_{-1/2}, so w is
carried by j = 0 and j = +-L/3 with masses 1/3 and 2/3; then rho_k = 1/3 + (2/3) cos(2 pi k/3) = [3|k], and rho_3 = 1
says s_{i+3} = s_i. Conversely, if s_{i+3} = s_i for every i then s_1, s_2, s_3 are distinct (s_3 != s_4 = s_1), so
rho_k = [3|k] and the sum is zero.

**5. Upper bound.** For a convex function, Theta(u) <= ((1+u)/2) Theta(1) + ((1-u)/2) Theta(-1) on [-1, 1]. Integrating
against w, of mean 0: S(s) <= (1/2) Theta(1) + (1/2) Theta(-1) = sum over even k of x^(k^2) = S(AB). Equality: strict
convexity forces w to be carried by u = +-1, with masses 1/2 and 1/2 (mean 0); then L is even, rho_k = [2|k], and
rho_2 = 1 says s_{i+2} = s_i. The converse is immediate. QED

## Corollary (energies)
Let Lambda be the triangular lattice of a layer, tau the shift between two positions (3 tau in Lambda), h the distance
between layers, theta_v(alpha) = sum over lambda in Lambda of exp(-alpha |lambda + v|^2), and x = exp(-alpha h^2).
Averaged over the layers of a period, the energy per particle of the stacking s for the pair potential
exp(-alpha r^2) is

    E_s(alpha) = theta_tau(alpha) sum_{k in Z} x^(k^2) + (theta_0(alpha) - theta_tau(alpha)) sum_{k in Z} rho_k(s) x^(k^2) - 1,

because the layer k steps above is in the same position with frequency rho_k and shifted by +-tau otherwise, and
theta_tau = theta_{-tau}. Poisson summation writes theta_v as a series with positive coefficients in the characters
of v, so theta_0 > theta_tau (tier L). Hence, for every alpha > 0, every h > 0 and every scale of Lambda:

    E(ABC) <= E(s) <= E(AB),   with equality only for the cubic, resp. hexagonal, stacking.

The same holds for every positive mixture of Gaussians, so for every completely monotone function of the squared
distance whose sums converge (Bernstein), and in particular for f_{a,u} of FOUNDATIONS with u > 0.

## What each step rests on
| step | rests on | checked in this folder |
|---|---|---|
| 1, 3, 4, 5 | elementary (finite Fourier analysis, Jensen, chord bound) | K1: both inequalities and both equality cases, exact, 1365 words, 19 values of x |
| 2 | Jacobi triple product (tier L) | not separately; K1 would see a wrong sign |
| corollary | Poisson summation (tier L) | K2: the layer formula against p6lib and plain enumeration; K3: the order on a grid, certified |

## Complements after the cross-family reading (27 Dec 2026)
The reading by a model of another family (`VERIFY.md`, `V2_agy/REPORT.md`) found no error in the statement and asked
for the fills below. The text above is left as it was. **These complements are producer text again: the verifier
has not read them.**

**Step 1, notation.** In F_a(j) the sum runs over the positions m in Z/L and the exponent is -2 pi sqrt(-1) m j / L.

**Step 2, strict convexity without differentiating an infinite product.** Write Phi_n(u) = (1 - x^(2n)) (1 + 2
x^(2n-1) u + x^(4n-2)). On [-1, 1] its least value is Phi_n(-1) = (1 - x^(2n)) (1 - x^(2n-1))^2, a number of (0, 1)
(the text above gave (1 - x^(2n-1))^2, which forgets the first bracket; positivity is not affected). Let
f = Phi_1 Phi_2 and g_N = Phi_3 ... Phi_N. On [-1, 1]: f > 0 and f' > 0 (a product of two positive increasing affine
functions), f'' = 8 x^4 (1 - x^2)(1 - x^4) > 0 (a constant); g_N > 0, g_N' >= 0, g_N'' >= 0 (a product of positive,
non-decreasing, convex polynomials). Since every Phi_n(-1) is in (0, 1) and sum_n (x^(2n) + 2 x^(2n-1)) converges,
the numbers g_N(-1) decrease to a limit gamma > 0. So, with c = f'' gamma > 0,

    (f g_N)'' = f'' g_N + 2 f' g_N' + f g_N'' >= f'' g_N(-1) >= c     on [-1, 1], for every N.

Hence u -> f(u) g_N(u) - c u^2 / 2 is convex on [-1, 1] for every N, and so is its pointwise limit Theta(u) - c u^2/2.
Theta is strictly convex. (The partial products converge to Theta at every u of [-1, 1] because sum_n x^n converges.)

**Corollary, the shift.** tau is the shift between two *different* positions: 3 tau is in Lambda and tau is not.
Poisson summation gives, with Lambda* the dual lattice,

    theta_0(alpha) - theta_tau(alpha) = (pi / (alpha covol Lambda)) sum_{xi in Lambda*} exp(-pi^2 |xi|^2 / alpha) (1 - cos(2 pi xi.tau)),

a sum of non-negative terms, and one of them is positive because tau is not in Lambda (some xi has xi.tau not an
integer). The statement is for alpha > 0, h > 0 and a positive scale.

**Corollary, mixtures.** The precise statement is: let mu be a positive measure on (0, infinity), not zero, let
phi(r^2) = integral of exp(-alpha r^2) d mu(alpha), and suppose the energy of the stacking AB for phi is finite. Then
E(ABC) <= E(s) <= E(AB) for phi, with equality only for the cubic, resp. hexagonal, stacking. Proof: write the energy
per particle as a sum over the *other* particles, so that every term exp(-alpha |q - p|^2) is positive; by Tonelli
the sum and the integral may be exchanged, E^phi(s) = integral of E_s(alpha) d mu(alpha), where E_s(alpha) > 0 is
the Gaussian energy above. Since E_s(alpha) <= E_AB(alpha) for every alpha, all these integrals are finite, and the
differences E^phi(s) - E^phi(ABC), E^phi(AB) - E^phi(s) are integrals of functions that are >= 0, and > 0 at every
alpha when s is not cubic, resp. not hexagonal; mu is not zero, so they are > 0. Without "not zero" the equality
cases fail (phi = 0), and without convergence the statement has no meaning (phi(r^2) = r^(-2) has divergent sums in
dimension 3). For f_{a,u} with a > 0 and u > 0 the measure has two atoms and only finite sums are exchanged.
