# Track Q — the charged honeycomb sum is a single Euler-type product: certificate, and quarantine as a test of sigma* > 1 (frozen 27 Dec 2026, before any run)

Written with AI assistance (Claude, Anthropic): producer of chantier 1 of the owner's H61 & H76 programme (owner order of
27 Dec 2026). Tiers are proposed only; none is set by an AI. FOUNDATIONS ids used: none (two-dimensional lattice sums lie
outside T1-T9). Related: the frontier sigma* of tracks B, C and D.

## 0. What exists already (disclosed before freezing)
- An independent verifier (27 Dec 2026; script `numeric_checks.py` and output `numeric_checks.json`, not in this
  repository) compared both sides of (F) below by an mpmath Ewald summation at 50 digits. Its script states "mpmath, no
  certified error bounds". Absolute differences it reports: 3.74e-50 (s = 2), 2.14e-50 (s = 2.5), 4.28e-50 (s = 3),
  6.95e-50 (s = 1.5), 2.67e-51 (s = 0.5); with 3^(-s) in place of 3^(1-s): 0.857, 0.434, 0.236 at s = 2, 2.5, 3.
  So the agreement is "about 1e-50", not "better than 1e-50", and it is not certified.
- Its printed values, known to me before freezing (so no value below is out of sample):
  s = 2: -2.5703819109682988058350235973991; s = 2.5: -2.7302852733169301941827456253861;
  s = 3: -2.8337251345910430696316013679326.
- What this track adds: rigorous error balls (Arb), exact shell counts, controls that must fail, and a Lean statement.
- Literature: not searched for (F). It is very probably classical (the Dedekind zeta function of Q(sqrt -3) and its
  sublattice sums). Nothing is called new.

## 1. Definitions
w = exp(2 pi i/3). Z[w] is the triangular lattice with nearest-neighbour distance 1; for x = a + b w (a, b integers),
|x|^2 = N(a, b) = a^2 - ab + b^2.
- A = (1 - w) Z[w] = {a + b = 0 mod 3}: index 3, nearest-neighbour distance sqrt 3, contains the origin, charge +1.
- B = 1 + A = {a + b = 1 mod 3}: charge -1. A union B is the honeycomb with nearest-neighbour distance 1 (the neighbours
  of the origin are 1, w, w^2, all in B).
- C = -1 + A = {a + b = 2 mod 3}: the hexagon centres, empty.
M(s) = sum' over x in A of |x|^(-2s) - sum over x in B of |x|^(-2s), absolutely convergent for Re s > 1.
Shell counts: c(n) = #{x in A : N = n} - #{x in B : N = n}; r(n) = #{x in Z[w] : N = n}. So M(s) = sum_{n>=1} c(n) n^(-s).

## 2. Statement and proof (hand proof [C]; one classical input [L])
**(F)** M(s) = 3 (3^(1-s) - 1) zeta(s) L(s, chi_-3), where chi_-3(n) = 0, 1, -1 for n = 0, 1, 2 mod 3.
1. [L] sum' over Z[w] of |x|^(-2s) = 6 zeta(s) L(s, chi_-3) (Dedekind zeta of Q(sqrt -3), six units), that is
   r(n) = 6 R(n) with R(n) = sum over d | n of chi_-3(d).
2. Multiplication by 1 - w maps Z[w] onto A and multiplies N by 3: the A-sum is 3^(-s) 6 zeta L, and
   #{x in A : N = n} = r(n/3) if 3 | n, 0 otherwise.
3. x -> -x maps B onto C and keeps N: the B-sum equals the C-sum.
4. The three cosets partition Z[w]: 6 zeta L = 3^(-s) 6 zeta L + 2 (B-sum), so the B-sum is 3 (1 - 3^(-s)) zeta L.
5. M = 6 3^(-s) zeta L - 3 (1 - 3^(-s)) zeta L = 3 (3^(1-s) - 1) zeta L.
On shells, steps 2-4 alone give, for every n >= 1, **(S) 2 c(n) = 3 r(n/3) [3 | n] - r(n)**, with no use of step 1.
With step 1: **(S') c(n) = 9 R(n/3) [3 | n] - 3 R(n)**.

## 3. Why the charged honeycomb is quarantined as a test case for sigma* > 1
sigma* is the supremum of the real parts of the zeros, as in track B. For Re s > 1, zeta and L(., chi_-3) are absolutely
convergent Euler products, hence non-zero, and |3^(1-s)| < 1, so 3^(1-s) != 1: **M has no zero with Re s > 1**.
On Re s = 1, 3^(1-s) = 1 at s_k = 1 + 2 pi i k / log 3. For k != 0, zeta and L are finite at s_k, so M(s_k) = 0.
**k = 0 is not a zero**: the zero of the factor cancels the pole of zeta, and M(1) = -3 log 3 L(1, chi_-3) = -pi log 3 / sqrt 3
(analytic continuation; L(1, chi_-3) = pi/(3 sqrt 3) [L]).
Hence **sigma* = 1 exactly**, the abscissa of absolute convergence: there are zeros on Re s = 1 and none to its right.
Equivalently, -c(n)/3 is multiplicative; for every completely multiplicative chi with |chi(p)| = 1 the Bohr-equivalent
series sum c(n) chi(n) n^(-s) = -3 (1 - 3 chi(3) 3^(-s)) times an absolutely convergent Euler product, again without zeros
for Re s > 1. So the Bohr torus of tracks B and C has nothing to find here. The charged honeycomb cannot witness a frontier
sigma* > 1 and must not be used as such a test case. It could serve as an exact negative control (sigma* = 1) for the
Bohr-torus tools; that is not done in this track. Tier proposed for this section: C + L.

## 4. Hypothesis, route, metric
Hypothesis (one sentence): the certified enclosures of both sides of (F) overlap at s = 2, 5/2, 3 with radii below 1e-60,
and (S) holds for every n.
Route:
1. `experiments/Q_honeycomb_euler/honeycomb_euler_check.py`, python-flint, working precision 320 bits (>= 256).
   Left side by Ewald's split on exact integer shells (no floating-point norm anywhere):
   pi^(-s) Gamma(s) M(s) = -1/s + sum_{n>=1} c(n) (pi n)^(-s) Gamma(s, pi n)
                           + (1/sqrt 3) sum_{m>=1, 3 not | m} r(m) x_m^(s-1) Gamma(1-s, x_m),   x_m = 4 pi m / 9.
   (Dual of A: |k|^2 = (4/9)(m1^2 + m1 m2 + m2^2); the phase factor 1 - cos(2 pi k.1) is 3/2 when 3 does not divide that
   form and 0 otherwise; covolume of A is 3 sqrt 3 / 2; the 1/(s-1) terms of A and B cancel by neutrality.) c(n) and r(m)
   by enumeration of a box that provably contains the shell (4N = (2a - b)^2 + 3b^2).
   Rigorous tails, for real s >= 1, added to the radius: r(n) <= 2(2 floor(sqrt(4n/3)) + 1) <= 7n (at most two a for each
   b); Gamma(s, x) <= x^(s-1) e^(-x) / (1 - (s-1)/x) for x > s - 1; Gamma(1-s, x) <= x^(-s) e^(-x) for s >= 1. Each tail is
   then dominated by a geometric series. Cut-offs: n <= 80, m <= 190 (tails below 1e-100).
   Right side: arb zeta; L(s, chi_-3) by acb.dirichlet_l and, independently, by 3^(-s)(zeta(s, 1/3) - zeta(s, 2/3)).
2. Exact integer check of (S) and (S') for n <= 10^5.
3. Lean 4 (Mathlib, the toolchain of an existing v4.34.0-rc2 checkout reused, no Mathlib build): (S) for every n.
Metric: max over s in {2, 5/2, 3} of the radius of LHS - RHS; target < 1e-60; baseline: uncertified agreement about 1e-50.

## 5. Frozen predictions
- **Q1 (certified agreement).** At s = 2, 5/2, 3 (primary) and 3/2 (secondary): the balls of LHS and RHS overlap, both
  radii < 1e-60, and the ball of LHS - RHS contains 0. Fails: disjoint balls, or a radius >= 1e-60.
- **Q2 (digits).** The midpoints agree with the verifier's 32 printed digits at s = 2, 2.5, 3 within 1e-31.
- **Q3 (s = 1, analytic continuation, secondary).** The Ewald ball at s = 1 contains -pi log 3 / sqrt 3, radius < 1e-60.
- **Q4 (exact shells).** (S) and (S') hold for every 1 <= n <= 10^5 (enumeration against the divisor sum).
- **L1 (Lean).** (S) for every n, zero sorry, `#print axioms` giving only propext, Classical.choice, Quot.sound.
  Fallback, in this order: a `decide` check for n up to a stated bound, labelled as bounded; or no Lean, said so.
- **L2 (Lean, bounded).** (S') for n up to a stated bound by `decide` (the divisor formula is not proved in Lean).

## 6. Controls (a control that does not behave as stated is logged and blocks the claim it protects)
- K1 wrong factor (must fail): the LHS ball and the ball of 3(3^(-s) - 1) zeta L are disjoint at every s of Q1.
- K2 uncharged (must fail): the Ewald ball of sum'_A + sum_B (charge +1 on B) is disjoint from 3(3^(1-s) - 1) zeta L; and
  it overlaps 3(1 + 3^(-s)) zeta L (positive half; same coset argument).
- K3 machinery (positive): Ewald for sum' over Z[w] overlaps 6 zeta L.
- K4 tail: with cut-offs n <= 8, m <= 20 the ball (tail included) contains the high-precision LHS; the same run with the tail
  set to zero does not.
- K5 two evaluations of L(s, chi_-3) overlap.
- K6 exact mutants (must fail): the coefficients 3 R(n/3)[3 | n] - 3 R(n) of the 3^(-s) form, and the uncharged count, differ
  from c(n) for some n <= 100. Positive: counting C instead of B gives the same numbers (step 3).
- K7 cross-check, not a certificate: the verifier's mpmath Ewald method (Cartesian basis vectors, explicit dual basis,
  cos phases; cited, re-typed) agrees with the Arb midpoints within 1e-45 at s = 2, 2.5, 3.
- K8 Lean: a mutant statement (3^(-s) form, or B replaced by C with a sign error) must be refused by `decide` at a small n.

## 7. Out of scope and blocked: the "dyadic 4A2 crystal"
The formula M_4A2(s) = 3(12 16^(-s) + 4^(-s) - 1) zeta(s) L(s, chi_-3) - 3 L(s, chi_-4) L(s, chi_12) was proposed as the
lattice sum of a "dyadic 4A2 crystal". No lattice definition of such a crystal (point set, charges, normalisation) exists in
any source available to this track. Its Dirichlet coefficient a(16) = 36 exceeds r_A2(16) = 6, the number of points of A2 on
that shell, so it is not a +-1 (or 0) decoration of A2 read at the same norms. Nothing about it is implemented, computed or
claimed here. It stays blocked until a definition is given.

## 8. Physics readings: motivation only
Bohr frontier, frustration index, Madelung constant: in the programme's wording these readings are tier X, motivation only.
In this repository's table [X] means a floating-point result, so here they carry no tier and no claim. The value of M at
s = 1/2 (the 1/r interaction) is an analytic continuation; no Madelung energy of any material is claimed.

## 9. Kill criterion, budget, tiers
Kill: Q1 fails at any primary s with K4 passing; then (F) as stated, or the definition of section 1, is wrong, and the
quarantine note is withdrawn. If K1 or K2 does not fail, the test has no power and Q1 is not claimed.
Budget: CPU only, under 1 CPU-hour of Python; Lean at most 12 proof iterations. Every heavy command in a scope capped at
6 GB, cores 1, 6, 7, nice 15 (shared machine; this replaces the repo default `taskset -c 2,3 nice -n 10` for this session).
Tiers expected (proposed only): (F) C + L; enclosures B; (S) for every n A (if L1); bounded checks A on their range only;
sigma* = 1: C + L.

## 10. What a positive result would NOT show
- No frontier and no zero-free region for any other sum: nothing about rock salt, CsCl, cubic lattices or 3D.
- The numerics do not prove (F); the proof is section 2. The Lean theorem does not formalise step 1 (r(n) = 6 R(n)).
- No physics: no energy of a real material, no finite temperature, no statement about non-lattice configurations.
