# K preregistration: among stackings of triangular layers, the cubic one is lowest and the hexagonal one highest (27 Dec 2026)

Author: Claude Code session (written with AI assistance), at the owner's request to bring a result of another public
repository of the lab here. No tier is set by an AI. Frozen (hash in `experiments/K_stacking_extremes/PREREG.sha256`,
committed before any run of `kcheck.py`). FOUNDATIONS ids used: the Setting (f_{a,u}, completely monotone in r^2);
C8 / N (open) is the conjecture this track touches. No theorem T1-T9 is used.

## 0. What exists already
- P6-10 and the article (Section "Physical implications and tests"): hexagonal close packing lies above the lower of
  FCC and BCC at a = 3, 6 and 0.9, 1.1 rho* [X], by 4.453e-6 at a = 3, 1.1 rho*; VERIFY N3: with c/a free it stays
  above; "Other stackings were not computed". C8 / N in FOUNDATIONS: non-lattice competitors are open.
- Source of the statement below: public repository `SocrateAI-Scientific-Agora-RamanujanNeuroSymbolic`, round 9
  (`docs/elenchus/autoresearch/paper_principles/round9.tex`, hypotheses H103, H104, H105): the two inequalities were
  checked there in exact rationals for the 1365 words of period at most 12 at x = j/20 (least values 0.00255 x^4,
  word ABACBC at x = 19/20, and x^4/6), by another code. K1 below is therefore a **counter-verification**.
- Literature. Already in `docs/LITERATURE.md`: Coulangeon-Schurmann, arXiv:1802.02072 (Gaussian core model, d = 3).
  From the source repository: Betermin-Petrache, arXiv:1607.08716 (2017), six pages read there: for stackings of a
  general layer lattice it gives the minimiser among periodic stackings for large alpha, for every alpha among
  stackings of bounded period, and the cubic packing below the hexagonal one for every alpha. Whether the statement
  below (every period, every alpha, both extremes) follows from it was **not established**. Neither paper was re-read
  for this track. **Nothing is called new.**

## 1. The statement (hand proof, tier C until read by someone else)
A stacking is a periodic word s in A, B, C with consecutive letters different; rho_k(s) is the proportion of layers
with a layer of the same letter k steps above. Proposition (proof in `experiments/K_stacking_extremes/PROPOSITION.md`):
for every period and every 0 < x < 1,
    sum_{k>=1} (rho_k - [3|k]) x^(k^2) >= 0   and   sum_{k>=1} (rho_k - [2|k]) x^(k^2) <= 0,
with equality exactly for the cubic word (ABC) and the hexagonal word (AB).
Corollary. For the pair potential exp(-alpha r^2), triangular layers of any spacing h and any in-plane scale,
E_s = theta_tau S_0 + (theta_0 - theta_tau) sum_k rho_k x^(k^2) - 1 with x = exp(-alpha h^2) and theta_0 > theta_tau
(Poisson). So E(ABC) <= E(s) <= E(AB) for every stacking s, every alpha and every h; by positivity the same holds for
every positive mixture of Gaussians, in particular for f_{a,u} with u > 0 at every a and every density.
**Consequence for this repository.** The ABC stacking of given layers is a Bravais lattice (FCC at the ideal spacing,
rhombohedral otherwise). So for every a > 0, u > 0, density and c/a: hcp, and every other stacking of triangular
layers, has energy strictly above a lattice. P6-10 ("hcp above the lower of FCC and BCC") then holds in sign for all
parameters, since E(hcp) > E(FCC) >= min(E(FCC), E(BCC)) at the ideal spacing; and no stacking of triangular layers
can be the missing non-lattice competitor of C8 / N.

## 2. Route
1. Port the layer formula to Arb with the conventions of `P6_physical_implications/verify/p6lib.py` (`klib.py`).
2. `kcheck.py`: K1 (exact integers), K2 (formula against three independent computations), K3 (order of energies on a
   grid, certified), K5 (regression on the P6 value), K4 (negative control), then `--all` (planted faults).

## 3. Frozen predictions
- **K1 (counter-verification, exact).** For the 1365 words of period 2..12 starting AB and x = j/20, j = 1..19
  (25 935 cases), sums cut at k = 60 with the tail bound x^(61^2)/(1 - x^123): the first sum is > 0 for every word
  that is not 3-periodic and exactly 0 otherwise; the second is < 0 for every word that is not 2-periodic and exactly 0
  otherwise. Least values, divided by x^4: 0.0025 to 0.0026 (word ABACBC or a renaming/rotation of it, x = 19/20) and
  1/6 = 0.16667 within 1e-4.
- **K2 (assembly).** theta of AB = `th_hcp` of p6lib; theta of ABC at the ideal spacing = theta of FCC (`th_direct`);
  both to 1e-100 at t = 1, 0.7, 2.5. theta of ABAC, ABCACB, ABCBCACAB against plain enumeration of points at
  non-ideal spacings, to 1e-11.
- **K3 (the order, certified).** For a in {3, 6, 16}, density in {0.5, 0.9, 1.1, 2} rho*, u in {0.5, 1, 2}, spacing in
  {0.92, 1, 1.08} x ideal (108 points), and every word of period at most 6 that is neither 2- nor 3-periodic, plus
  ABCBCACAB: E(ABC) < E(s) < E(AB), each inequality certified by Arb balls at 500 bits. Fails: one case not certified.
- **K5 (regression).** E(AB) - E(ABC) at the ideal spacing equals `w_hcp - w(FCC)` of p6lib to a relative 1e-30 and
  prints 4.453e-6 (a = 3, 1.1 rho*) and 3.555e-10 (a = 6, 1.1 rho*), the values of P6 VERIFY.
- **K4 (negative control, may be uninformative).** With u in {-0.5, -1, -2} (not completely monotone, outside the
  hypothesis), a in {3, 6}, density 0.9, 1.1 rho*: at least one point has E(AB) < E(ABC). Producer's guess, made
  without computing: the reversal appears at a = 3. If no point reverses, the control says nothing and this is
  written as such; it does not affect K1-K3.
- **Planted faults (`--all`), each must be caught:** `no_shift` (layers not shifted), `rho_swapped` (rho_k and 1 - rho_k
  exchanged), `k1_two_for_three` (the hexagonal word claimed lowest), `k1_no_neighbour_rule` (equal consecutive letters
  allowed, periods 2..6), `k1_strict_everywhere` (strict inequality claimed for the cubic words too).

Dry run seen before freezing (one item, to test the port): theta of AB at t = 1 equals `th_hcp` (1.231551737444...);
the numbers of words of period 2..6 are 1, 1, 3, 5, 11. Nothing else was computed.

## 4. Metric and kill criterion
Metric: number of failed lines of `kcheck.py` (target 0), and "MISSED" lines of `kcheck.py --all` (target 0).
Kill: a K1 violation or a K3 case with the opposite inequality certified refutes the proposition or the corollary;
the track stops and the source repository is told. A K2 or K5 failure means the port is wrong: no verdict.

## 5. Budget and tiers expected
Under 10 CPU minutes, `taskset -c 2,3 nice -n 10`, python-flint. Expected: proposition and corollary [C] (hand proof,
read by nobody else, not in Lean); K1 exact [B]; K3 [B] on its grid only; nothing promoted by the producer.

## 6. What a positive result would NOT show
- Nothing about BCC against FCC, nor about m.c.c.: only stackings of triangular layers are compared.
- Nothing among all non-lattice configurations (C8 / N stays open); only this one family is excluded.
- Nothing at T > 0, where hcp and FCC differ by entropy; nothing about real materials.
- Nothing about charged structures (SiC polytypes of article 3, draft C): the proof needs positive weights. In the
  source repository, H105 shows that between the two extremes the order of two stackings depends on the scale.
- K3 is a finite grid. The claim for all parameters rests on the hand proof, which is owed an independent reading.
