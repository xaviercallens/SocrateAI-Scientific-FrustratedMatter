# P0_bridge result: the dictionary and the weighted tropical limit

Producer report, 2026-12-16. NOT verified (producer != verifier: needs an independent VERIFY.md). Every tier below is
PROPOSED. Preregistration: ../../prereg/P0_bridge.md (commit 93a1395, unchanged). Log: LOG.md (4 iterations + 2 dev
runs, about 21 min CPU of 120 allowed). Uses FOUNDATIONS T4, T5 (and Gauss [L] through T5). Lattices only, T = 0.

Notation. L a lattice of covolume one in R^3, L* its dual, N(L) the minimal squared norm, N*(L) := N(L*),
theta_L(t) = sum_{y in L} e^{-pi t |y|^2}. Bain arc: BCT(tau), (c/a)^2 = tau in [1, 2] (BCC, m.c.c. at sqrt2, FCC),
with N(tau) = ((2+tau)^3/(16 tau))^(1/3) increasing and N*(tau) = ((tau+1)^3/(4 tau^2))^(1/3) decreasing (F13-T3).
N(FCC) = N*(BCC) = 2^(1/3); N(BCC) = N*(FCC) = (27/16)^(1/3).

## 1. Statements and proposed tiers

| id | statement | proposed tier |
|---|---|---|
| P0-D | Dictionary (section 2): exact map from v = A1 e^{-r^2/s1^2} + A2 e^{-r^2/s2^2} at density rho to (L, scales alpha, q = 1/beta, amplitude u_eff), including the u = 1 curve and the Poisson constant | [C] derivation; [B] identities certified at 13 lattices x 3 densities (it01) |
| P0-T | Two-sided bound (Theorem T): e^{-pi a m_a} < W_{a,lam,u}(L) <= e^{E(L)} e^{-pi a m_a}, m_a = min(N, lam N* - log(u)/(pi a)), for a >= 1, lam a >= 1, explicit E(L). Hence -log W/(pi a) -> min(N, lam N* - s), uniformly on compacta, rate O(1/a) | [C]; [B] at 900 sample points (it02) |
| P0-W | Weighted max-min (Theorem W): for every lam > 0, s real, max_L min(N, lam N* - s) is attained at exactly one lattice, BCT(tau*(lam, s)) on the Bain arc | [C] given T5 [B] and Gauss [L] -> inherits [B]; [X] search (it03) |
| P0-G | Ground states (Theorem G): near-minimisers of W_{a,lam,u_a} over all lattices converge to BCT(tau*(lam, s)) as a -> infinity (log(u_a)/(pi a) -> s) | [C] + P0-W -> inherits [B]; arc convergence [X] (it04) |
| P0-P | Physical corollary (section 5): two-Gaussian potential with A2/A1 = c0 (s1/s2)^(3/2) at density rho = lam^(3/4) rho*: as s2/s1 -> infinity the lattice ground state (lattices only) tends to BCC for rho <= (27/32)^(1/4) rho* = 0.9584 rho*, to FCC for rho >= (32/27)^(1/4) rho* = 1.0434 rho*, and slides continuously along the Bain arc from BCC to FCC in between | inherits [B]; limit statement only |

Kill criterion: NOT triggered. Theorem W proves the weighted optimum is on the Bain arc for every weight. The float search
(it03) found nothing above F* in 21 (lam, s) pairs. T5's hypotheses were checked: d = 3, covolume one, all lattices,
domination as defined in F13-T3, Gauss [L]. Metric: 0 certified violations; worst certified relative difference
6.8e-48 (dictionary) and max (m - Phi)/bound = 0.925 < 1 (tropical bound), every enclosure decided. Baseline: float
agreement 3.2e-15 (tools/check_dictionary.py), with no tail bound and no L* check. Secondary metric: best F - F* = 0
(within 4.4e-16).

**Discrepancy with docs/DICTIONARY.md (conjecture D1).** D1 says the ground state slides "from FCC to BCC" as the
density increases. In the tropical limit (P0-P) the slide goes the other way: BCC at lower density, FCC at higher
density. Sign check: lam = (rho/rho*)^(4/3) increases with rho. A large lam makes the dual (wide-Gaussian) term
negligible, so the narrow Gaussian dominates, which favours large N(L), i.e. FCC. This agrees with physical intuition:
at higher density the wide Gaussian becomes a nearly constant background, and the narrow one is in its low-density,
FCC-favouring regime. it04 confirms the direction on the arc at finite a. DICTIONARY.md was NOT edited; the correction
is proposed for review.

## 2. Dictionary [C] (checked [B] in it01)
Lattice Lambda of number density rho: Lambda = rho^(-1/3) L, L of covolume one. The lattice energy (sum over nonzero
vectors; the energy per particle is half of it, the same on both sides) is
  E(rho, L) = sum_{y in L\0} [A1 e^{-rho^(-2/3)|y|^2/s1^2} + A2 e^{-rho^(-2/3)|y|^2/s2^2}]
            = A1 (theta_L(alpha) - 1) + A2 (theta_L(beta) - 1),   alpha = rho^(-2/3)/(pi s1^2), beta = rho^(-2/3)/(pi s2^2).
Poisson on L (covolume one): theta_L(beta) = beta^(-3/2) theta_{L*}(1/beta). With q := 1/beta = pi s2^2 rho^(2/3):
  E = A1 [ (theta_L(alpha) - 1) + u_eff (theta_{L*}(q) - 1) ] + A2 (q^(3/2) - 1),   u_eff = (A2/A1) q^(3/2).   (*)
The last term does not depend on L. Weight: lam := q/alpha = 1/(alpha beta) = pi^2 s1^2 s2^2 rho^(4/3) = (rho/rho*)^(4/3),
rho* := (pi s1 s2)^(-3/2). Also alpha/beta = (s2/s1)^2, so alpha = a lam^(-1/2), q = a lam^(1/2) with a := s2/s1.
Self-dual curve rho = rho*: lam = 1, alpha = q = a, u_eff = (A2/A1) a^(3/2) = u, and directly
  E(rho*, L) = A1 sum_{L\0} f_{a,u}(|y|^2),   f_{a,u}(r^2) = e^{-pi a r^2} + u a^(-3/2) e^{-pi r^2/a},
  sum_{L\0} f_{a,u} = V_{a,u}(L) + u (1 - a^(-3/2)),   V_{a,u}(L) = (theta_L(a) - 1) + u (theta_{L*}(a) - 1).
This confirms every formula of docs/DICTIONARY.md sections 1-2, including u = 1 <=> A2/A1 = (s1/s2)^(3/2), and the
weight lam = pi^2 s1^2 s2^2 rho^(4/3) of its last section. The only correction is to the direction of D1 (above).
"Up to a constant" in FOUNDATIONS means the constant u (1 - a^(-3/2)) (at rho*), resp. A2 (q^(3/2) - 1)/A1 (general rho).

Arb check (it01_dictionary.py, python-flint 0.9.0, 200 bits): rational random (s1, s2, A1, A2), 3 BCT + 10 random
lattices with exact rational Gram matrices. E_phys is computed by an independent, ungrouped enumeration of physical
vectors. Tails are rigorous through a certified lower bound mu0 on lambda_min(G0) (exact Sylvester test):
sum_{|x|_inf > K} e^{-c|x|^2} <= 6 e^{-c(K+1)^2}/(1 - e^{-c(K+1)}) (1 + sqrt(pi/c))^2. Identities (i) rho*,
(ii) Poisson with L*, (iii) rho*/2 and 2 rho* with the lam formula: all enclosures contain 0, and the worst
relative width is 6.8e-48. Planted controls (wrong exponent u = (A2/A1) a^(-3/2); density 1.01 rho*; Poisson
without the constant) are certified nonzero in 39/39 cases.

## 3. Theorem T and its proof [C]
**Lemma 1.** For t >= t0 > 0: theta_L(t) - 1 <= e^{-pi (t - t0) N(L)} (theta_L(t0) - 1).
Proof. Termwise, e^{-pi t|y|^2} = e^{-pi (t-t0)|y|^2} e^{-pi t0|y|^2} <= e^{-pi (t-t0) N} e^{-pi t0 |y|^2} for y != 0.

**Theorem T.** Let a >= 1, lam > 0 with lam a >= 1, u > 0, W(L) := (theta_L(a) - 1) + u (theta_{L*}(lam a) - 1),
s_a := log(u)/(pi a), m_a(L) := min(N(L), lam N*(L) - s_a), K(L) := max(theta_L(1) - 1, theta_{L*}(1) - 1),
E(L) := log(2 K(L)) + pi max(N(L), N*(L)). Then
  e^{-pi a m_a(L)} < W(L) <= e^{E(L)} e^{-pi a m_a(L)},   i.e.   0 < m_a(L) - Phi_a(L) <= E(L)/(pi a),
where Phi_a := -log W/(pi a).
Proof. Lower: the minimal vectors come in pairs +-y, so W >= 2 e^{-pi a N} + 2 u e^{-pi lam a N*} >
max(e^{-pi a N}, e^{-pi a (lam N* - s_a)}) = e^{-pi a m_a}. Upper: Lemma 1 with t0 = 1 (t = a, resp. t = lam a) gives
theta_L(a) - 1 <= K e^{pi N} e^{-pi a N} and u (theta_{L*}(lam a) - 1) <= K e^{pi N*} e^{-pi a (lam N* - s_a)}; the sum
is <= 2 K e^{pi max(N, N*)} e^{-pi a m_a}. QED

**Corollary T'.** If s_a -> s, then Phi_a(L) -> F_{lam,s}(L) := min(N(L), lam N*(L) - s) for every L, with
|Phi_a - F| <= E(L)/(pi a) + |s_a - s|. The convergence is uniform on every set where E is bounded, e.g.
{N >= c, N* >= c}: there N, N* <= 2^(1/3) (Hermite), and theta_L(1) - 1 is bounded by a constant C(c) (disjoint
balls of radius sqrt(c)/2 around lattice points give #{y: |y| <= r} <= (1 + 2r/sqrt c)^3).

Arb check (it02): 15 lattices (7 Bain-arc points, 8 random), a in {10, 20, 40, 80, 160}, lam in {0.9, 1, 1.03, 1.1},
u in {1/10, 1, 10}: 900/900 cases certified, none undecided, and max (m - Phi)/bound = 0.925. Planted control: with the
unweighted min(N, N* - s_a), the inequality is certified violated in 339/675 cases with lam != 1, so the check is
sensitive to the weight. Diagnostic [X]: pi a (m_a - Phi_a) -> log(number of minimal vectors on the active side):
log 8 on the open arc, log 16 at the near-tie tau = 99/70, log 2 for random lattices.

## 4. Theorems W and G [C, inherit B from T5]
**Theorem W.** Let lam > 0, s in R, F(L) := min(N(L), lam N*(L) - s), h(tau) := N(tau) - lam N*(tau) + s (strictly
increasing on [1, 2]). Define tau* = 2 if h(2) <= 0 (lam (27/16)^(1/3) - s >= 2^(1/3)), tau* = 1 if h(1) >= 0
(lam 2^(1/3) - s <= (27/16)^(1/3)), and otherwise the unique root of h in (1, 2). Then F(L) <= F* := F(BCT(tau*)) for
every covolume-one lattice L, with equality only if L is isometric to BCT(tau*).
Proof. On the arc, F(tau) = N(tau) for tau <= tau* (increasing) and lam N*(tau) - s for tau >= tau* (decreasing), so
tau* is the unique maximiser on the arc. Let L be off the arc with F(L) >= F*.
(i) Interior case, 1 < tau* < 2: F* = N(tau*) = lam N*(tau*) - s, so N(L) >= N(tau*) and N*(L) >= N*(tau*). By T5
there is an arc lattice A with N(A) >= N(L), N*(A) >= N*(L), at least one inequality strict. Then N(A) >= N(tau*) gives
tau_A >= tau*, and N*(A) >= N*(tau*) gives tau_A <= tau*. So A = BCT(tau*) and both inequalities are equalities, which
contradicts the strict one.
(ii) tau* = 2: F* = N(FCC) = 2^(1/3), and F(L) >= F* forces N(L) >= 2^(1/3); by Gauss [L], L is FCC (on the arc).
(iii) tau* = 1: F* = lam 2^(1/3) - s, and F(L) >= F* forces N(L*) >= 2^(1/3); by Gauss, L* is FCC, so L is BCC.
Cases (i)-(iii) cover all (lam, s) (if h(2) <= 0 and h(1) >= 0, h is constant zero, which is impossible because h is
strictly increasing). QED
Remark: lam = 1, s = 0 gives tau* = sqrt2 (N = N* at m.c.c.), i.e. T4. Thresholds at s = 0: BCC iff
lam <= (27/32)^(1/3) = 0.944941, FCC iff lam >= (32/27)^(1/3) = 1.058267.

**Theorem G.** Fix lam > 0 and u_a > 0 with s_a = log(u_a)/(pi a) -> s. Let L_a be covolume-one lattices with
W_a(L_a) <= e^{o(a)} inf_L W_a(L) (for example exact minimisers). Then L_a -> BCT(tau*(lam, s)) up to isometry.
Proof. Put L0 = BCT(tau*). By Theorem T, F(L_a) + |s_a - s| >= m_a(L_a) > Phi_a(L_a) >= Phi_a(L0) - o(1)
>= m_a(L0) - E(L0)/(pi a) - o(1) >= F* - o(1). Hence N(L_a) >= F* - o(1) and N*(L_a) >= (F* + s)/lam - o(1).
At least one of F* and F* + s is positive: if s < 0, F* >= min(N(tau), lam N*(tau) - s) > 0; if s >= 0,
F* + s = max_tau min(N + s, lam N*) > 0. So N(L_a) or N(L_a*) is eventually bounded below by a positive constant. By
Mahler's compactness theorem [L] (applied to L_a or to L_a*; duality is a homeomorphism), every subsequence has a
convergent sub-subsequence L_a -> L_inf. Since F is continuous, F(L_inf) >= F*, and Theorem W gives
L_inf = BCT(tau*). QED

Kill search (it03, [X]): 21 pairs (lam, s), 10 000 random lattices + 40 SLSQP ascents each, minimal norms by LLL +
certified enumeration radius. In every case the best F equals F* to 4.4e-16 and is attained at the arc's (N, N*).
Arc convergence (it04, [X]): argmin over the arc of W at a = 40 ... 1280 approaches tau* with a (tau_a - tau*)
bounded (between -5.2 and +8.0 across lam in {0.93, ..., 1.07}, settling to a constant), so the approach is O(1/a)
and slow: at a = 40 and lam = 1.04 the arc minimiser is still FCC, while tau* = 1.80.

## 5. Physical corollary P0-P (lattices only, T = 0, limit statement)
Take the amplitude rule A2/A1 = c0 (s1/s2)^(3/2) with c0 > 0 fixed and density rho = lam^(3/4) rho*. By (*), with
a = s2/s1: E = A1 [W_{p, lam, u_eff}(L) + const], p = alpha = a lam^(-1/2), lam p = q, and u_eff = c0 lam^(3/4) is
fixed, so s = 0. Theorem G (with p -> infinity) gives: as s2/s1 -> infinity at fixed rho/rho*, the lattice
minimisers of the two-Gaussian energy converge to BCT(tau*(lam, 0)). This is BCC for rho/rho* <= (27/32)^(1/4) =
0.95843, FCC for rho/rho* >= (32/27)^(1/4) = 1.04339, and the arc lattice with N(tau) = lam N*(tau) in between
(m.c.c. at rho*). The whole BCT window is a density window of relative width about 9%. Uses T5 (hence Gauss [L]) and
Mahler [L]. NOT shown: anything at finite s2/s1 (C4; it04 shows O(1/a) corrections), non-lattice states (C8), T > 0,
real materials.

## 6. What is NOT shown
- No result at finite a: Theorem T gives the error E(L)/(pi a), but which lattice wins at a given a is open (C4).
  Conjecture D1 (a continuous slide at finite a) is not proved, only its a -> infinity limit, and its stated direction
  is reversed (section 1).
- The [B] checks are at sample points (13 lattices for the dictionary, 15 x 60 for the bound), not for all lattices.
  The theorems themselves are hand proofs [C], plus T5 [B] and Gauss and Mahler [L].
- Not verified by a second agent. No novelty claim: tropical (large-scale) limits of theta functions are classical in
  spirit. The weighted max-min statement relies on FO results that are not peer reviewed.
- Lattices only; T = 0.

## 7. Commands a verifier must re-run (cores 2,3; one at a time)
    cd experiments/P0_bridge
    PYA="taskset -c 2,3 nice -n 19 /mnt/data/xdev-cache/venv-arb/bin/python -I"      # python-flint (Arb)
    PYN="taskset -c 2,3 nice -n 19 /mnt/data/xdev-cache/venv-jax-uv/bin/python -I"   # numpy/scipy
    $PYA it01_dictionary.py 1 10        # ~9.5 min, expect VERDICT PASS, worst 6.83e-48, controls 0/39 failed
    $PYA it02_tropical_bounds.py 2 8    # ~5 s, expect 900/900, control 339/675, VERDICT PASS
    $PYN it03_kill_search.py 3 10000 40 # ~7.5 min, expect max excess <= 1e-15, not triggered
    $PYN it04_bain_argmin.py            # ~1.5 min, table of tau_a vs tau*
Verifier should also re-derive by hand: (*) and lam = (rho/rho*)^(4/3); Lemma 1 and Theorem T; Theorem W cases
(i)-(iii) against the exact wording of T5 (F13-T3 section 1); the positivity step and Mahler in Theorem G; and the
direction of the density slide (section 1).
