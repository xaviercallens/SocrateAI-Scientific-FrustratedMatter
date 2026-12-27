# Literature check before tracks M, E, F, S (brief of 23 Dec 2026, section 1) — done 25 Dec 2026

One line per reference: how much was read, and what it establishes. "Read" means by an AI model through a web fetch; nothing here
was read by a person. Search: two web searches per item at most, half a day in total as the brief asks. A reference "not found"
means not found in that time, not that it does not exist.

## 1. Möbius inversion on lattices (track M)
- N.-X. Chen, Phys. Rev. Lett. 64 (1990) 1193 — **not read** (cited from the reference list of the next item).
- Y. Shen, S. Zhang, N.-X. Chen, *Theoretical study on RbCl crystal with Möbius inverse potentials*, arXiv:cond-mat/0308189 —
  **read in full (HTML)**. Defines the inversion coefficients by the Dirichlet-inverse relation of the shell-count sequence on a
  multiplicatively closed re-indexing of the shell radii. For ionic crystals the Coulomb energy is removed first (Ewald sum,
  effective charges fixed by Madelung constants) and only short-range parts are inverted. Convergence: no condition is stated,
  only that "a quickly convergent E(x) is demanded" and that this is why the Coulomb part is removed. Dirichlet series, zeta
  functions, zeros of lattice sums, Wiener-type theorems, half-planes: **not mentioned**.
- S. Zhang, N.-X. Chen, *Lattice inversion for interionic pair potentials* (an AIP journal, 2003 or earlier) — **not readable**
  (scanned PDF). A search snippet says it states "a sufficient condition for convergence"; the condition itself was not seen.
- Answer to the question of the brief (has anyone tied the convergence of the inversion to the zeros of the Dirichlet series of
  the lattice?): **not found** in what was read. The kill criterion of track M is not met on this evidence; the Zhang–Chen
  condition remains to be read by a person, and it could change this.

## 2. Inverse of an absolutely convergent Dirichlet series (track M)
- E. Hewitt, J. H. Williamson, *Note on absolutely convergent Dirichlet series*, Proc. Amer. Math. Soc. 8 (1957) 863–868 —
  **not read** (the publisher's page refuses automated access).
- P. A. Dabhi, *On inversion of absolutely convergent weighted Dirichlet series in two variables*, arXiv:2407.19982 — **introduction
  read (HTML)**. It states the theorem and attributes it to Hewitt–Williamson: with H the *closed* half-plane Re z >= 0 and
  sum |a(n)| finite, "1/ã has absolutely convergent Dirichlet series if and only if ã is bounded away from zero on H".
- Consequence used here (our deduction, by the substitution s = sigma + w; not a quotation): if sum |a(n)| n^(-sigma) is finite,
  then 1/Z has an absolutely convergent Dirichlet series at sigma if and only if |Z| is bounded below by a positive constant on
  Re s >= sigma. **The reading in the brief is confirmed**, from a secondary source. Two points to keep in mind:
  (a) "no zero" is weaker than "bounded away from zero"; the article's certificates give the latter, since they bound |Z| below on
  the compact Bohr torus. (b) The statement needs a(1) != 0 for the inverse to be an ordinary Dirichlet series; see section 6.
- D. A. Edwards, Proc. Amer. Math. Soc. 8 (1957) 1067–1074 (general Dirichlet series); Goodman–Newman, Proc. Amer. Math. Soc. 92
  (1984) 521–527 — **not read**.

## 3. Sign of the alternating sum of rock salt on the real axis (track E)
- A. Burrows, S. Cooper, P. Schwerdtfeger, *The Madelung constant in N dimensions*, arXiv:2202.01392 (related DOI
  10.1098/rspa.2022.0334) — **first two thirds read (HTML)**. Gives M_3(s) by a Bessel series; values M_3(1/2) =
  -1.74756459463318, M_3(3/2) = -3.23862476605177, M_3(3) = -4.78844371389142, M_3(0) = -1, limit -6 for large s; real zeros at the
  negative integers; "smooth functions without any singularities for all real s". **No statement on the sign for s > 0, none on
  monotonicity in s, none on complex zeros.**
- D. Borwein, J. M. Borwein, K. F. Taylor, J. Math. Phys. 26 (1985) 2999 — **not read** (access refused). Borwein, Glasser,
  McPhedran, Wan, Zucker, *Lattice Sums Then and Now* (2013) — **not read**.
- Answer: a sign statement on ]1/2 ; 2.24] was **not found**. The tabulated values are all negative, which is consistent with E1
  and is not a proof. Track E stays a computation of its own, not yet a counter-check of a known result.

## 4. Fisher / Lee–Yang zeros for energies log n (track F)
- Wikipedia, *Primon gas* — **read (summary)**: the model is attributed to B. Julia and, independently, D. Spector; its partition
  function is the Riemann zeta function; the pole at s = 1 is read as a Hagedorn temperature.
- J. G. Dueñas, N. F. Svaiter, *Thermodynamics of the bosonic randomized Riemann gas*, arXiv:1401.8190 — **abstract only**: zeros of
  the partition function in the complex beta plane are called Fisher zeros, and those coming from the nontrivial zeros of zeta are
  discussed.
- arXiv:2102.13445 (*Phase operator on L^2(Q_p) and the zeroes of Fisher and Riemann*) — **abstract only**: recalls that the primon
  gas proposals identify zeta zeros with Yang–Lee or Fisher zeros.
- Julia (1990), Spector (1990), Bost–Connes (1995) — **not read**.
- Sorting of `docs/FISHER_ZEROS.md` (each sentence of its dictionary; nothing is deleted from the file by this check):

| Sentence of the dictionary | Verdict | Reason |
|---|---|---|
| Z(s) has the form of a partition function with energies log n | kept (reference: primon gas) | this is the primon-gas form |
| signed degeneracies a(n) | **reworded** | negative weights are not degeneracies; the primon gas has weights 1. Say "signed weights; no physical ensemble known" |
| its zeros would be Fisher zeros | kept as vocabulary (reference: arXiv:1401.8190, abstract) | the name is used for zeta in that literature; for a signed sum it is an analogy |
| two-level model, zeros on a line with spacing 2 pi/(E2-E1) | kept | elementary, proved in the source repository (Lean) |
| "the Dirichlet-series gases are the nearest known objects — to be checked" | **reworded** | checked only at the level of abstracts: nearest object confirmed, no signed version found |
| no zero for beta above the dominance bound; "phase-coexistence reading" below it | first half kept, **second half removed** | no reference supports a coexistence reading, and a signed sum has no free energy |
| Bohr torus: "last Fisher-zero temperature" | **reworded** | keep the mathematics, drop the name until an ensemble exists |

## 5. Born stability along the Bain path (track S)
- G. Grimvall, B. Magyari-Köpe, V. Ozoliņš, K. A. Persson, *Lattice instabilities in metallic elements*, Rev. Mod. Phys. 84 (2012)
  945 — **search summary only**: Born criteria, Bain path, crystals with imaginary phonon frequencies.
- arXiv:cond-mat/0401370 (*Absence of metastable states in strained monatomic cubic crystals*) — **abstract only**: the Bain path of
  an elemental f.c.c. or b.c.c. solid is unstable with respect to an orthorhombic shear.
- Milstein's papers on pair potentials (Morse, Lennard-Jones) along the Bain path — **not found** in the time allowed.
- Answer: stability ranges for r^(-n), Lennard-Jones or Gauss along the body-centred tetragonal family were **not found**. Track S
  has no known answer to compare with; the search is owed before any claim.

## 6. What the literature and a re-reading of article 1 change in the brief
- Item 2 is confirmed, so predictions M1–M3 stand as frozen.
- **M4 cannot be run as written.** Article 1 states that a(1) = 0 for CsCl and zinc blende (first shells at n = 3). A series
  whose first coefficient vanishes has no Dirichlet inverse in the sense of the brief (b_1 = 1/c_1). The reciprocal exists as a
  general Dirichlet series over the numbers m/3^k, and the theorem for that case is Edwards's (not read). M4 is therefore reported
  "not executable as preregistered"; an amendment with a new definition is for the owner to decide.
