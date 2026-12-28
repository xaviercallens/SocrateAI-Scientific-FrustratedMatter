# Literature pointers (from FO experiments/LIT_REVIEW_2026-12/PHYSICS.md; re-read before citing)
- Gaussian core model: Stillinger (1976) [not read]; Cohn-Kumar-Schurmann, PRE 80 (2009) 061116, arXiv:0911.2169 [read in FO].
- Duality: Torquato-Stillinger, PRL 100 (2008) 020602, arXiv:0710.5315 [read in FO].
- Soft-core counterexamples: Cohn-Kumar, PRE 78 (2008) 061113, arXiv:0811.1236 [abstract].
- Non-periodic minimisers in GCM d = 3: Coulangeon-Schurmann, CNTP 15 (2021) 489, arXiv:1802.02072 [read in FO].
- Bain/cuboidal path: Cooper-Schwerdtfeger arXiv:2501.05746; Robles-Navarro et al. arXiv:2504.07338 [read in FO].
- BCT phase for Lennard-Jones: Luo-Wei arXiv:2611.19696 [read in part in FO].
- Two-Gaussian with an attractive part (excluded, not CM): Prestipino et al., J. Chem. Phys. 140 (2014) 084906, arXiv:1403.0725.
- Cluster crystals / GEM-n: Likos, Mladek et al.; Lang-Likos-Watzlawek-Lowen cond-mat/0007229 [listing only].
- m.c.c. as isodual lattice: Conway-Sloane, Adv. Math. Commun. 1 (2007) 257, math/0701080 [read in FO].
Not yet searched: martensitic Landau theory, microgel and star-polymer effective potentials, Rydberg-dressed crystals.
- (P2, 2026-12-16) Q+/Q± clustering criterion: Likos, Lang, Watzlawek, Lowen, PRE 63 (2001) 031206 [pointer from memory,
  NOT read, not found in the alphaXiv index; not used in any proof]. Zero-temperature sufficient criterion for cluster
  phases: arXiv:2010.04631 [title/abstract only]. P2-cluster (experiments/P2_nonlattice) is a self-contained [C] argument.
- (P5, 2026-12-16) Torquato-Stillinger, arXiv:0710.5315v3, re-read in full by the P5 session (alphaXiv full text): exact
  statements quoted in experiments/P5_duality/RESULT.md section 1 (definition of U and ground state p. 2, admissible p. 2,
  eqs. (3)-(6), Theorem 2 p. 4, note [16], Conjecture pp. 8-9). The paper has no numbered sections. No new search for
  prior art on mixtures beyond the F12-H3 verifier's pointer arXiv:2609.17356 (Luo-Wei, section 9.3); no novelty claim.
- (B, 2026-12-26) Right-most zeros of the rock-salt sum: search recorded in experiments/B_bohr_frontier/LOG.md. No earlier
  value of the supremum of real parts found. Södergren–Strömbergsson, arXiv:1305.1333 [full text]: same supremum defined
  for Epstein zeta functions; rational lattices said to be hard. Method precedent: Platt–Trudgian, arXiv:1507.01340
  [full text]. Bohr's equivalence theorem: Apostol, Modular Functions and Dirichlet Series, ch. 8 [cited from the book;
  theorem number given by the reviewer as 8.16, not re-read by me]. Bombieri–Mueller, Bombieri–Ghosh: NOT read in full.
- (U, 2026-12-26) Ligand-budget models and Th3P4: search recorded in experiments/U_unequal_sharing/LOG.md. Xia et al.,
  Soft Matter 18, 2176 (2022) [full text] already explain Th3P4 by the osmotic pressure of like neighbours;
  Angioletti-Uberti et al., arXiv:1406.2870 [full text] is the closest budget model. No lattice model with unequal
  sharing found. No novelty is claimed beyond the three thresholds and their Lean arithmetic.
- (K, 2026-12-27) Stackings of triangular layers under Gaussian and completely monotone potentials: Betermin-Petrache,
  arXiv:1607.08716 (2017) [six pages read in the source repository of track K, NOT re-read here]: minimiser among
  periodic stackings for large alpha, for every alpha among stackings of bounded period, FCC below hcp for every alpha.
  Coulangeon-Schurmann, arXiv:1802.02072 [read in FO, not re-read]. Whether "ABC lowest and AB highest among all
  periodic stackings, for every alpha" follows from them was not established. No novelty is claimed for track K.

## Tracks C, D, H (26 Dec 2026) — primary sources read by a sub-agent, not by the producer

Status of each text: FULL = full text opened; ABSTRACT; SNIPPET; NOT OBTAINED.
- Chen, Phys. Rev. Lett. 64, 1193 (1990), FULL. Convergence is secured by a growth condition on the function
  (|B(x)| <= c x^(1+eps)); the zeta function appears only as zeta(2i) in a phonon formula; nothing on zeros.
- Chen and Ren, Phys. Rev. B 45, 8177 (1992), FULL. "provided that the related sums converge"; fast convergence argued
  by counting terms, no theorem; lattices that are not multiplicative are treated by a perturbation series.
- Chen, Chen and Wei, Phys. Rev. E 55, R5 (1997), FULL. Formal interchange of sums on a multiplicative semigroup of shell
  distances ("modified Dirichlet inverse"); the word convergence does not occur.
- Hughes, Frankel and Ninham, Phys. Rev. A 42, 3643 (1990), FULL. Mellin transform: the inverse is the expansion of the
  reciprocal of the Riemann zeta function, valid in a strip of absolute convergence; lattice sums without Euler product
  are not treated.
- Ninham, Hughes, Frankel and Glasser, Physica A 186, 441 (1992): ABSTRACT only. Chen, "Möbius Inversion in Physics"
  (2010): SNIPPET only. Carlsson, Gelatt and Ehrenreich (1980): NOT OBTAINED; quoted second-hand by Zhang and Chen
  (a sufficient decay condition |E(r)| < A/r^3 in three dimensions).
- Xie, Zhang and Chen, cond-mat/9610183, FULL: "should be convergent". No later paper on convergence or divergence of
  the lattice inversion series was found; no source links it to zeros of a lattice zeta function.
- Bombieri and Ghosh, Russian Math. Surveys 66 (2011) 221, FULL (Russian). f(s, xi) with a(n, xi) = 1, xi, -xi, -1, 0;
  Theorem 7: for real xi the supremum of the real parts of zeros solves
  sum over p = 2, 3 mod 5 of arctan(p^(-sigma)) = pi/2 - |theta|, xi = tan theta. Values: 2.3822861089 (tau_-, the second
  function), 1.120362 (tau_+, the Davenport–Heilbronn function). Used as the exact control of track D.
- Bombieri and Mueller, Forum Math. 20 (2008) 359: NOT OBTAINED. Second-hand (Lee, arXiv:1204.6297; Bombieri–Ghosh):
  for the forms m^2 + 5n^2 and 2m^2 + 2mn + 3n^2 (class number 2) the supremum is "evaluated numerically" and the zeros
  near that line are studied. **This is prior art for binary forms: the question of tracks B and C is not new in
  kind; what was not found is a value for a three-dimensional lattice.** The text must be read before any claim.
- Track H: Mantovanelli, arXiv:2609.04993 (density profile for the Fibonacci zeta function), read in part. Nothing
  found for a lattice sum.
No novelty is claimed on the strength of this list: three texts are missing and none was read by the producer.

## Article 4 (isotropic baseline): oppositely charged colloids — read 26 December 2026

Written with AI assistance. Read by a reading sub-agent (same model family as the producer); the two quotations marked
(checked) were verified by the producer against the text files. Not reviewed by a second family or by a human.

- Hynninen, PhD thesis, Utrecht 2005, ch. 8 FULL. §8.4, Fig. 8.6 (Madelung energies "assuming contact between neighboring
  spheres", zero pressure, NaCl and CsCl only, kappa*sigma up to 20): "At Q = 1, the CsCl phase is stable for all values
  of κσ" (checked). **This is the first result of article 4.** Also: "entropy favors the NaCl phase with respect to the
  CsCl phase"; NaCl stable only when fractionation is allowed.
- Leunissen et al., Nature 437 (2005) 235, FULL (no SI). Fig. 5a: T = 0 Madelung diagram at contact; NiAs, CuAu and ZnS
  "which we also evaluated, are un- or metastable" (checked). Finite temperature moves the NaCl–CsCl line to more screening.
- Hynninen, Leunissen, van Blaaderen, Dijkstra, PRL 96 (2006) 018303, FULL: free energies at kappa*sigma = 6 and for the
  RPM; CsCl below packing fraction 0.68, then CuAu, then tetragonal above about 0.73. No contact threshold for CuAu.
- Hynninen et al., PRL 96 (2006) 138308, FULL: size ratio 0.31 only (fluorite, AlB2 appear there). Nothing at equal size.
- Bier, van Roij, Dijkstra, J. Chem. Phys. 133 (2010) 124501, FULL (arXiv, figures as text): CsCl → CuAu → NbP-type with
  pressure; consistent with the above at kappa*sigma = 6 and 20.
- Bartlett and Campbell, PRL 95 (2005) 128302, FULL: experimental, no screened Madelung calculation.
- Maskaly, PhD thesis (MIT 2005) and Maskaly et al., Phys. Rev. E 73 (2006) 011402: NOT OBTAINED (a patent of the same
  group was skimmed: screened Madelung sums at contact, convergence failure at very weak screening).
- Not found in what was read: an equal-density comparison of CsCl, NaCl, zinc blende; Th3P4; a statement on three-shell
  truncation (only general cut-off warnings).

- (EPR_born_chsh, 2026-12-28) Weighted CHSH, Born geometry, exclusivity graphs, and frustrated XY/Josephson rings: recorded in `docs/LITERATURE_2026-12-28_born_chsh_epr.md`. Lawson–Linden–Popescu (arXiv:1011.6245 [ABSTRACT + PDF SNIPPETS]) already establish the exact 4-cycle threshold `1/P00 + 1/P01 + 1/P10 - 1/P11 <= 0`; Cabello–Severini–Winter (PRL 112, 040401 / arXiv:1401.7081 [ABSTRACT + SNIPPETS]) establish the exclusivity-graph / Lovász theta framework; Freidel–Leigh–Minic (arXiv:1307.7080, arXiv:1405.3949 [ABSTRACT + SNIPPETS]) introduce Born geometry; Mathlib `Mathlib/Algebra/Star/CHSH.lean` already formalizes unweighted CHSH and Tsirelson's bound; and Bulaevskii–Kuzii–Sobyanin (1977) / Mooij–Orlando (1999) Josephson $\pi$-junction loops establish the $U(1)$ frustrated ring inductance threshold $\sum_{j \ne m} 1/w_j > 1/w_m$ (confirming P5). No novelty is claimed for those thresholds; originality is scoped to the unified Lean 4 formalization (Born geometry + exact iff resistance criterion + $\vartheta(Ci_8[1,4]) = 2 + \sqrt{2}$ SOS certificate + symplectic-floor bound $8/3 - \delta^4/6$).
