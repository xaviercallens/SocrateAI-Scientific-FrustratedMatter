# P2_nonlattice result: m.c.c. is mechanically stable on the whole Brillouin zone at a = 16; cluster phases excluded
Producer report (Claude Code session, 2026-12-16), NOT verified. Prereg: ../../prereg/P2_nonlattice.md (commit d351f4f).
All tiers below are PROPOSED; none is accepted until an independent verifier re-runs section 7.
Setting: f_16(r^2) = e^{-16 pi r^2} + 16^{-3/2} e^{-pi r^2/16}, density one, u = 1. N = (1 + sqrt2)/2, scale e^{-pi a N} = 4.45e-27.
Uses FOUNDATIONS T1/T2 (m.c.c. is the lattice ground state, only for context) and the F15-N energy formula (section 2 of
FO F15_night/N/RESULT.md, [C], checked by its verifier V2). C8/N stays OPEN.

## 1. Statements and proposed tiers
- **P2-BZ.** For every wave vector q not in the dual lattice, the dynamical matrix D(q) of m.c.c. for f_16 is positive
  definite. This includes the acoustic region q -> 0 and the whole continuum of q. Proposed tier: [B] (Arb boxes covering
  the reciprocal cell, volume fraction 1.0, 0 undecided) + [C] (Lemmas S, Q, Q', the bounds in p2arb.py/p2fun.py).
  This replaces F15-N N1 ([B] at 4095 + 240 sampled q only).
- **P2-strain.** The Hessian of the lattice energy of m.c.c. at a = 16 on the 5-dimensional space of covolume-one
  homogeneous strains (symmetric traceless X, L -> e^X L) is positive definite; the gradient there is a ball around 0.
  Proposed tier: [B] (5 Sylvester minors in Arb, rigorous tails). Smallest diagonal entry: the c/a mode, 430.67 e^{-pi a N}.
- **P2-local (corollary).** At a = 16, density one, m.c.c. is a strict local minimum of the energy per particle,
  modulo translations and rotations, against every periodic perturbation of every supercell (cell shape at fixed density
  and positions both free). Proposed tier: [C] reduction + [B] inputs (P2-BZ, P2-strain). Reduction [C]: for a homogeneous
  strain of a Bravais lattice every site stays an inversion centre, so all forces vanish at every strain; hence the mixed
  strain-displacement second derivatives vanish, and the Hessian is block diagonal: the strain block (P2-strain) and the
  blocks D(q) for q in (supercell dual)/L*, q != 0 (P2-BZ); q = 0 is the translation zero mode, rotations are excluded by
  taking X symmetric. A positive definite Hessian (modulo these symmetries) gives a strict local minimum.
- **P2-cluster.** For f_{a,1} at density one and ANY periodic configuration (any number k of points per cell): if every
  particle has a neighbour (another particle or its own periodic image) at squared distance d_i^2 < delta_c(a), its energy
  is strictly above m.c.c. Certified constants: delta_c(16) = 1.15194758154, delta_c(24) = 1.17033418006,
  delta_c(40) = 1.18504322117 (+- 5e-12). Pair form: a single pair at squared distance below
  (log(2/k) - log m_mcc)/(pi a) already loses (a = 16: 1.1657 for k = 1, 1.1244 for k = 8; table in it12b).
  Proposed tier: [C] + [B] constants. In particular every cluster crystal (each lattice site occupied by n >= 2 particles,
  intra-cluster squared distances below delta_c, i.e. clusters smaller than about the m.c.c. nearest-neighbour distance
  sqrt(1.207)) is excluded at density one, at every a computed. Literature context only, not used in the proof: cluster
  phases need a Fourier transform with negative parts (Likos et al. criterion, pointer in docs/LITERATURE.md, NOT read here).
- **Kill (PROGRAMME P2): NOT fired.** Nothing in this track can lower the energy below m.c.c.; no certified negative
  eigenvalue was met for m.c.c.

## 2. Proof of P2-cluster [C]
F15-N section 2: E = 1 - a^{-3/2} + m with m = (1/k) sum_{i,j} sum'_l e^{-pi a |p_j - p_i + l|^2}
+ (1/k^2) sum_{xi != 0} e^{-pi a |xi|^2} |S(xi)|^2, and the second sum is >= 0 (positive Fourier transform of the wide
Gaussian: this is exactly where u > 0 and the sign of f-hat enter). Keeping, for each i, only its nearest term:
m >= (1/k) sum_i e^{-pi a d_i^2}. If every d_i^2 < delta_c = -log(m_mcc)/(pi a), then m > m_mcc, i.e. E > E_mcc. Pair
form: the nearest pair is counted twice ((i, j, l) and (j, i, -l)), so m >= (2/k) e^{-pi a d^2}. m_mcc = 2 (theta_mcc(a) - 1)
(isodual) is certified in Arb (strain_cluster.py; a = 16 value 7.12786297123e-26 agrees with F15-N's 7.1279e-26).

## 3. Proof structure of P2-BZ [C], with certified inputs [B]
D(q) = sum_{l != 0} Phi(l)(1 - cos 2 pi q.l), narrow part in real space, wide part by Poisson (as FO phonon.py, copied
in from_FO/). Periodic and even in q, so q in the half-cell t in [0,1/2] x [0,1]^2 (q = t B*) suffices.
- Lemma S (exact): D(q) = 4 pi^2 e^{-pi a |q|^2} q q^T + R(q), R given by pairing +-xi (cosh/sinh closed form,
  p2arb.py docstring). For w perp q: w^T R w = sum_l e_l (1 - cos 2 pi q.l)(4 pi^2 a^2 (l.w)^2 - 2 pi a)
  + 4 pi^2 sum_{xi != 0} e_xi (xi.w)^2 (e^{-pi a |q|^2} cosh(2 pi a xi.q) - 1).
- Lemma Q / Q' (2x2 Schur): with u = q_hat, D > 0 if (Lam + u^T R u) w^T R w > (w^T R u)^2 for every unit w perp u.
- Region B, inner ball 0 < |q| <= 0.15: w^T R w >= |q|^2 Psi(q_hat, w) (Taylor-type lower bounds: 1 - cos x >= x^2/2 - x^4/24,
  c cosh s - 1 >= c s^2/2 - pi a |q|^2), Psi a quadratic form in w; certified lambda_min > 0 of its 2x2 transverse matrix on
  q_hat boxes (1130 boxes, min 4.48e-25 = 100 e^{-pi a N}), and the crude Schur test with ||R|| <= |q|^2 K_in
  (K_in = 8.4e-14) passes.
- Region B, shells [0.15, 0.175, 0.2, 0.225, 0.25, 0.275]: transverse block >= P + M with P = sum W_xi p p^T
  (W_xi = 4 pi^2 e_xi e^{-pi a r2^2} cosh(2 pi a r1 xi.q_hat), PSD), M small; 2x2 determinant expanded as
  det P + tr(adj(P) M) + det M, each a sum without cancellation of large terms; then Lemma Q' with the exact cross term
  (r as an Arb ball). 5350 to 89 976 q_hat boxes per shell.
- Region A (every box not inside a closed 0.275-ball around a dual point): D(q) >= 4 pi^2 sum_{xi in F} h(xi - q) - eps(q) I,
  eps(q) = 2 pi a sum_l e_l (1 - cos 2 pi q.l) + 4 pi^2 lambda_max(S_0) (Gershgorin) + tails, and
  lambda_min(sum_F w y y^T) >= det/e2 by Cauchy-Binet (sums of nonnegative terms), with F an angularly separated subset
  of the dual points near q. 129 511 t-boxes, 62 447 certified by this bound, 2 309 inside region-B balls, 0 undecided.
- Symmetry: the q_hat domain of region B is the 4/mmm fundamental domain (th in [0, pi/2], ph in [0, pi/4]); every bound
  is a sum over L and L*, invariant under the point group of m.c.c.
- Tails: truncation at |x|^2 < 3.5 (region B) and the region-A candidate list |xi|^2 < 11, bounded by a packing count with
  the certified minimal norm 1.2071; all added as rigorous radii.

## 4. Metric (prereg)
Covered fraction of the reciprocal half-cell: **1.0** (target 1.0; baseline F15-N: isolated points, volume 0). Secondary:
smallest certified margins: inner lambda_min 100 e^{-pi a N}; shells min muT 0.32 e^{-pi a N} (shell [0.175, 0.2], thin
but positive); region A min log10 margin 5.9e-5 (thin, positive). Planted controls failing as required: 3 of 3 (narrow-part
sign flip, inner radius 0.3, simple cubic).

## 5. Planted controls (it12_output.txt)
- Narrow-part sign flip (Phi_n -> -Phi_n; F15-N V9 found D < 0 near Gamma then): inner ball NOT certified, the transverse
  lower bound is certified negative at box centres.
- Inner radius 0.3 (float Psi_min < 0 there): NOT certified.
- Simple cubic (D(q) has certified negative points, F15-N V9): NOT certified in region A nor B. This control is weak: the
  pipeline stops early and does not by itself exhibit the negative eigenvalue (that is F15-N V9).
- Strain Hessian formula: second difference of the Arb lattice energy at t = 1e-8 equals 2Q(X) to 8 digits for
  X = E2 and X = E1 + E3 + E5 (it12b).

## 6. What is NOT shown
- Not that m.c.c. is the ground state among periodic configurations (C8/N stays OPEN): P2-local is LOCAL. A distant
  lower configuration is not excluded. The F15-N search stays [X] evidence, weak for k >= 5; this track adds no search.
- Only a = 16 for P2-BZ and P2-strain. a = 24, 40, other u, other densities: not done (follow-up; at a = 40 the precision
  must be raised). The F15-N stalled points stay stalled points (verifier note), nothing new about them.
- P2-cluster excludes only configurations where EVERY particle has a close partner (or, in the pair form, a pair below the
  k-dependent threshold). It does not exclude non-cluster structures. It is a statement at density one and u = 1.
- The reduction in P2-local is a hand argument [C], not formalised. T > 0 is untouched (rule 5): local stability at T = 0
  is necessary, not sufficient, for a stable crystal phase.
- Two margins are thin (shell [0.175, 0.2], region A). They are rigorous lower bounds, but a verifier should look at them.

## 7. Commands a verifier must re-run (from this directory; one at a time)
Prefix: `ulimit -v 4000000; OMP_NUM_THREADS=1 taskset -c 2,3 nice -n 19`; ARB=/mnt/data/xdev-cache/venv-arb/bin/python.
1. `$ARB -I cert_bz.py mcc 16 0.15 0.275 0.025 B` (about 9 min) -> it11_regionB_output.txt
2. `P2_TLIM=540 $ARB -I cert_bz.py mcc 16 0.15 0.275 0.025 A` (about 3 min; delete or move the checkpoint
   scratch/regionA_mcc_a16.0_rB0.275.pkl first, or the run resumes from it) -> it09_regionA_output.txt
3. `./it12_controls.sh` and `$ARB -I strain_cluster.py` -> it12_output.txt, it12b_strain_cluster_output.txt
4. Suggested independent checks (not done by the producer): direct eigenvalues of D(q) (from_FO/phonon.py) at random q
   compared with the region-A and region-B lower bounds; a hand check of Lemmas S, Q', the shell bounds and the
   det(P + M) expansion; the inversion-symmetry reduction of P2-local.
Float sizing (not part of the proof): `$JAX -I it01_explore.py 16`, `$JAX -I it02_shells_explore.py 16`.
