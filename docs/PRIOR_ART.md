# Prior-art review for the article on two-Gaussian lattice ground states

Date: 2026-12-16. Author: an AI agent (literature search only). No computation was run, no tier is changed, and no
result of this repository was re-verified here. All statements about our results concern **lattices at T = 0** only.

## 0. How to read this file

Verdicts: **KNOWN**, **PARTIALLY KNOWN**, **NOT FOUND**. "Not found" means not found by the searches of section 4.
It does not mean new.

Reading levels:
- **full**: the text of the paper was read.
- **pages**: only the listed pages or sections, or targeted page excerpts.
- **abstract**: abstract, listing or search summary only.
- **not accessed**: cited through another paper (named), or a pointer only. Do not quote such a source as read.
- **memory**: statement from the agent's background knowledge, not checked. Verify before use.
- **FO**: read by an earlier session in SocrateAI-Scientific-FrustratedOptimality
  (`experiments/LIT_REVIEW_2026-12/`), not re-read for this file.

## 1. Verdicts

| # | claim of this repository | verdict |
|---|---|---|
| 1 | Dictionary: two repulsive Gaussians <-> family (a, u) by rescaling and Poisson summation | KNOWN |
| 2 | Weighted tropical limit (two-sided bound; BCC -> FCC slide along the Bain arc) | PARTIALLY KNOWN |
| 3 | m.c.c. is the unique lattice ground state for a > a_c (and a < 1/a_c) | NOT FOUND |
| 4 | Max-min of (N(L), N(L*)) in d = 3 equals (1+sqrt2)/2, attained only at m.c.c. | PARTIALLY KNOWN |
| 5 | Pareto front of (N(L), N(L*)) = Bain arc | NOT FOUND |
| 6 | Phonon stability of m.c.c. at a = 16 on the whole Brillouin zone | NOT FOUND |
| 7 | BCT strip in the lattice phase diagram between FCC and BCC | PARTIALLY KNOWN |
| 8 | m.c.c. below every FCC/BCC coexistence, compared with Torquato-Stillinger 2008 | method KNOWN, comparison NOT FOUND |

## 2. Claim by claim

### Claim 1. Dictionary - KNOWN

- Torquato, Zachary, Stillinger, "Duality relations for the classical ground states of soft-matter systems",
  arXiv:1009.1601v1 (Soft Matter, 2011). Read: **pages** (excerpts of pp. 1-29, including section V.B,
  eqs. (54)-(68)). The "poly-Gaussian" potential v(r) = A1 exp(-(r/s1)^2) + A2 exp(-(r/s2)^2) is self-similar under
  Fourier transform when s2 = 2 mu / s1 and A2 = A1 s1^3 / (2 mu)^{3/2}. With 2 mu = s1 s2 this is
  A2/A1 = (s1/s2)^{3/2}, the amplitude rule of our case u = 1 (the identification 2 mu = s1 s2 is ours, by direct
  substitution). The paper gives the duality relations for such pairs. It does not compute the ground states of this
  example, and its section VI says that little is known about ground states of self-similar functions other than the
  Gaussian core model.
- Torquato, Stillinger, PRL 100 (2008) 020602, arXiv:0710.5315v3. Read: **full**. Theorem 1 (eqs. (3)-(6)) is the
  duality between a potential and its Fourier transform.

Consequence for the article: cite 1009.1601 for the self-dual two-Gaussian potential. The parameters (a, u) are our
notation, not a result. Poisson summation is textbook material.

### Claim 2. Weighted tropical limit - PARTIALLY KNOWN

Known part: at one scale, the large-scale limit of a Gaussian lattice sum is governed by the shortest vectors, so
low-density minimisation becomes a packing problem.
- Cohn, Kumar, "Counterintuitive ground states in soft-core models", arXiv:0811.1236v2. Read: **full** (7 pages
  through page excerpts). Section II states this for the Gaussian core model.
- Betermin, Petrache, arXiv:1607.08716v3. Read: **pages** (1-3, 5, 6, 8-10, 20, 24, 25, 27, 28, 37, 40).
  Theorem 1.7: among a body-centred orthorhombic family, BCC is not a local minimiser of the theta function for
  large alpha and FCC is not one for small alpha (numerical value alpha_1 about 2.38).

Not found: a two-scale problem max_L min(N(L), lambda N(L*) - s), the two-sided bound of P0 with its constants, and
the resulting continuous passage from BCC to FCC along the Bain arc as density increases.

Note for the owner: `docs/DICTIONARY.md`, conjecture D1, gives the direction "FCC to BCC". The P0 verification and
P1 give **BCC to FCC** with increasing density. The dictionary file has not been corrected here.

### Claim 3. Unique lattice ground state for a > a_c - NOT FOUND

Context found:
- Luo, Wei, "On Sarnak-Strombergsson conjecture", arXiv:2609.17356v1 (preprint 2026, computer-assisted, not peer
  reviewed). Read: **pages** (1, 2, 5, 13, 19, 20, 27, 29, 47, 55, 56). Theorem 1.1: FCC minimises for alpha > 1,
  BCC for alpha < 1. Section 9.3: positive Gaussian mixtures supported on one side of 1 keep FCC or BCC; the authors
  state that no conclusion follows when the support crosses the transition. Our f_a has its two scales a and 1/a on
  opposite sides, so it is in the case left open there. Bravais lattices only.
- arXiv:0710.5315v3 (**full**), Conjecture pp. 8-9, for completely monotone potentials: densest lattice at low
  density, its reciprocal at high density, coexistence between. A m.c.c. ground state among lattices is compatible
  with our lattices-only scope, but see claim 8.
- arXiv:1009.1601v1 (**pages**): no counterexample to that conjecture known to the authors in 2010.
- Cohn, Kumar, Schurmann, PRE 80 (2009) 061116, arXiv:0911.2169v2. Read: **full**. Gaussian core model in d = 3:
  FCC, BCC and a narrow coexistence; no BCT phase.

The lattice m.c.c. (BCT with c/a = 2^{1/4}) is classical (claim 4). Only the ground-state statement is ours.

### Claim 4. Max-min theorem - PARTIALLY KNOWN

- Conway, Sloane, J. Number Theory 48 (1994) 373-382, "On lattices equivalent to their duals": **not accessed**. Its content is taken from two readings below.
- Conway, Sloane, Adv. Math. Commun. 1 (2007) 257, arXiv:math/0701080. Read: **full**. m.c.c. is the densest isodual
  lattice in dimension 3 (and best isodual covering and quantiser); minimal norm (1+sqrt2)/2, kissing number 8.
- Cooper, Schwerdtfeger, arXiv:2501.05746. Read: **full**. Cites m.c.c. as the unique densest isodual 3D lattice
  (their reference to Conway-Sloane 1994, Theorem 2).
- Hohn, "The conformal packing problem", arXiv:1909.05745v1. Read: **pages** (1-10, 14, 22, 23). Formulates the
  "dual packing problem", maximise min(mu(L), mu(L*)) over lattices, and gives semidefinite upper bounds in
  dimensions 5, 7, 8, 16, 23, 24, 32, 48. No value or theorem for dimension 3 was seen in the pages read. It cites
  Hartman, Mazac, Rastelli, arXiv:1905.01319 (**not accessed**).
- Berge-Martinet constant: Oggier, Liu, Liu, arXiv:2501.08105 (**full**), Table 1: in d = 3 the maximum of
  sqrt(N(L) N(L*)) is sqrt(3/2), attained by D3. This gives min(N, N*) <= 1.2247, weaker than 1.2071, so it does not
  imply our theorem.
- Berge, Martinet, J. Number Theory 32 (1989) 14-42, and Martinet, "Perfect lattices in Euclidean spaces":
  **not accessed**.

Known: the problem itself; the value and the optimiser among **isodual** lattices. Not found: a theorem for all 3D
lattices. Residual risk is real: three sources that could contain it were not accessed, and a referee may consider
the unrestricted statement folklore. Suggested wording: "we give a computer-assisted proof that the isodual optimum
of Conway and Sloane remains optimal for min(N(L), N(L*)) without the isoduality assumption; we did not find this
statement in the literature we could access". Do not write "new".

### Claim 5. Pareto front = Bain arc - NOT FOUND

The family itself is classical: the Bain path and the cuboidal lattices (arXiv:2501.05746, **full**;
arXiv:2504.07338, **FO** and listing). Neither states a Pareto or bi-objective property. No search returned a
description of the primal-dual minimal-norm front in dimension 3.

### Claim 6. Phonon stability at a = 16 - NOT FOUND

The method (dynamical matrix, strain Hessian) is standard lattice dynamics (memory). No phonon analysis of m.c.c.
with this or a similar pair potential was found. Related but different: local optimality of lattices whose shells
are spherical 4-designs (Coulangeon and Schurmann; **memory** and the FO review, not re-read; whether the m.c.c.
shells fail that condition must be checked before writing it). The repository statement is local: strict local minimum; it says nothing on global
minimality. The P2 verifier's warning on the heading "cluster phases excluded" must be respected.

### Claim 7. BCT strip in the phase diagram - PARTIALLY KNOWN

Body-centred tetragonal or orthorhombic ground states or stable phases from **radial repulsive** potentials are known:
- Prestipino, Saija, Malescio, arXiv:0905.1224. Read: **pages** (1-7, 10-16, 19-26). T = 0 lattice-sum phase
  diagrams of soft repulsive potentials: a bct phase for the Fomin core-softened potential, several bct phases for
  the Hertz potential; only fcc and bcc for the single Gaussian. Finite candidate list, not proofs.
- Pamies, Cacciuto, Frenkel, arXiv:0811.2227. Read: **pages** (1-9). Hertzian spheres: a stable bct phase at
  finite T with density-dependent c/a.
- Watzlawek, Likos, Lowen, PRL 82 (1999) 5289, cond-mat/9905206. Read: **full**. Star polymers: fcc, bcc,
  body-centred orthorhombic and diamond.
- Gottwald, Likos, Kahl, Lowen, PRL 92 (2004) 068301. Read: **abstract** (summary). Ionic microgels:
  body-centred orthogonal among others.
- Luo, Wei, arXiv:2611.19696 (preprint). Read: **abstract** here, parts by **FO**. Lennard-Jones: FCC, then BCT,
  then simple hexagonal, proved among lattices; the potential is not completely monotone.
- Ziherl, Kamien, PRL 85 (2000) 3528, and Fomin, Ryzhov and coauthors on shoulder potentials: **not accessed**.

Not found: an intermediate BCT strip for a sum of two repulsive Gaussians, or for any completely monotone potential.
The article must not claim that BCT ground states from soft repulsion are new. The defensible statement is narrower:
a completely monotone two-Gaussian potential shows a BCT strip among lattices at T = 0 (tier X for the map, with 5
certified points [B], per P1; the verifier requires "on the 41 sampled rows" and states the resolution limit).

### Claim 8. FCC/BCC coexistence compared with Torquato-Stillinger 2008 - method KNOWN, comparison NOT FOUND

- Method (common tangent / Maxwell construction with duality): arXiv:0710.5315v3, Theorem 2 (**full**);
  arXiv:0911.2169 (**full**, Gaussian core: coexistence between 0.99899854 and 1.00100312); arXiv:1009.1601
  (**pages**, also a second potential with FCC, BCC and narrow coexistence).
- Not found: an example where a lattice outside {FCC, BCC} lies strictly below all FCC/BCC coexistence states at the
  self-dual density for a completely monotone two-Gaussian.
- Known counterexamples to Torquato-Stillinger conjectures on Gaussian cores are in dimensions 5 and 7, with
  non-Bravais packings (arXiv:0811.1236, **full**; arXiv:0911.2169, **full**). No three-dimensional counterexample
  was found.

Wording: do **not** call our result a counterexample. The ground state among all configurations is unknown
(conjecture C8 open). The excluded set is as written in P5 (with its narrow window where coexistence wins). Whether
to mention the tension with the conjecture at all is a decision for the owner and a verifier.

## 3. Also close, to cite or to distinguish

- Betermin, Faulhuber, Steinerberger, arXiv:2110.06008. Read: **pages**. A max-min for Gaussian sums in **d = 2**
  over points and lattices (polarisation). Different quantity from claim 4.
- Luo, Wei, Zou, arXiv:2110.08728: two-component completely monotone energies in 2D (**abstract**; FO pp. 1-8).
- Luo, Wei, arXiv:2610.31456 (Yukawa, BCC/FCC) and arXiv:2612.01679 (Epstein, BCC/FCC); Muratov, Novaga,
  arXiv:2610.29732 (Coulomb, BCC). All **abstract**.
- Prestipino et al., arXiv:1403.0725: double Gaussian **with attraction** (not completely monotone), **FO** pp. 1-16.
- Likos, Lang, Watzlawek, Lowen, PRE 63 (2001) 031206, clustering criterion: **not accessed**.

## 4. Searches and limits

Searched (alphaXiv tools and web search): lattice minimisation for sums and differences of Gaussians or theta
functions; two-Gaussian and self-dual double-Gaussian ground states; core-softened, core-corona, Hertzian and
star-polymer phases with bct; Gaussian core model and FCC/BCC coexistence; Torquato-Stillinger duality and
counterexamples; max-min of minimal norms of a lattice and its dual, dual packing, isodual lattices,
Berge-Martinet; phonon stability of m.c.c.

Limits:
- MathSciNet and Google Scholar were not used. zbMATH only through the earlier FO review.
- No forward-citation search on Conway-Sloane 1994, Berge-Martinet 1989 or arXiv:1009.1601. **Do this before
  submission**, and have a person check the three sources not accessed for claim 4.
- Physics literature before arXiv, and the soft-matter literature on microgels, micelles and Rydberg-dressed
  crystals, is only sampled.
- Preprints of 2026 cited here are not peer reviewed.
- One attempt to download the 1994 Conway-Sloane paper returned a different paper; it is counted as not accessed.

`AGENTS.md` asks that a novelty claim rest on a review recorded in `docs/LITERATURE.md`. This file is that review's
detail; no novelty claim is made or authorised by it, and it has not been checked by a second agent.
