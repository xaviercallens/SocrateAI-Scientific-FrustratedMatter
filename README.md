# Frustrated Matter

Article (EN, FR): [10.5281/zenodo.25293463](https://doi.org/10.5281/zenodo.25293463), preprint, not peer reviewed.

Born geometry and frustrated CHSH (`paper/born_symplectic_frustration.tex`, release `v1.1.0-epr-born-chsh`): [10.5281/zenodo.25753771](https://doi.org/10.5281/zenodo.25753771), preprint, not peer reviewed, reviewed by a second model family.

Articles 3 and 4: [10.5281/zenodo.25684611](https://doi.org/10.5281/zenodo.25684611) (charged crystals after the half-plane, v1.2), [10.5281/zenodo.25684612](https://doi.org/10.5281/zenodo.25684612) (isotropic baseline, v1.3).

**From certified lattice theorems to soft-matter physics.**
Physics side of the *frustrated optimality* research programme of SocrateAI Lab.

> Status: open research notebook, work in progress, **not peer reviewed**. Every claim carries a proof tier
> (see below). Nothing here is a claim about a real material yet.

[Version française plus bas](#en-français)

## The idea

Consider particles that repel through two Gaussians: a narrow, strong core and a wide, weak corona. At large width
ratios, the energy of a crystal lattice becomes a geometry problem. The lattice must keep its own nearest neighbours
apart, and also those of its dual lattice. FCC wins the first objective and BCC the second. The best compromise is a
body-centred tetragonal lattice between them, the **m.c.c.** lattice (axial ratio c/a = 2^{1/4}).

The companion mathematics repository proves this with computer-assisted certificates, for lattices at zero
temperature. This repository asks what it means for physics.

## Start here

| file | content |
|---|---|
| [FOUNDATIONS.md](FOUNDATIONS.md) | what is proved (theorems T1-T9, with proof tiers and sources), numerical facts, and the open conjectures |
| [docs/DICTIONARY.md](docs/DICTIONARY.md) | the bridge: any repulsive two-Gaussian potential, at one specific density, belongs to the mathematical family |
| [PROGRAMME.md](PROGRAMME.md) | the physics tracks P0-P7, each with its hypothesis, the theorems it uses, its test and its kill criterion |
| [AGENTS.md](AGENTS.md) | working rules: preregistration, independent verification, proof tiers |
| [docs/LITERATURE.md](docs/LITERATURE.md) | literature pointers |

## Main results imported from the mathematics

All results below are among lattices of density one at zero temperature, and each was checked by an independent
verifier. Proof tiers are given in FOUNDATIONS.md.

- **The ground state above the scale threshold.** For the self-dual two-scale Gaussian, m.c.c. is the unique lattice
  ground state for every scale parameter a > a_c = 10.7445…; for 1/a_c < a < a_c it is not, because FCC or BCC is strictly lower. That FCC or BCC is
  the best of all lattices there is not proved.
- **The max-min theorem.** Among all lattices, m.c.c. maximises min(N(L), N(L\*)), the smaller of the minimal norms of
  the lattice and of its dual. The maximum is a strict cone.
- **The Pareto front.** The best trade-offs between the two objectives are exactly the body-centred tetragonal lattices
  of the Bain arc, from BCC to FCC.
- **The transitions.** Along the Bain path, for a >= 1, the path ground state never detaches continuously from FCC or BCC,
  and there is no tricritical point.

## The bridge to real potentials

A potential A1·exp(−r²/s1²) + A2·exp(−r²/s2²), with s2 > s1, at density ρ\* = (π s1 s2)^(−3/2), maps exactly onto the
mathematical family, with scale parameter a = s2/s1. Status: hand derivation, checked numerically to 3·10⁻¹⁵ by
[tools/check_dictionary.py](tools/check_dictionary.py), then verified by an independent AI agent session, which accepted it
with notes ([experiments/P0_bridge/VERIFY.md](experiments/P0_bridge/VERIFY.md)): [C], and [B] at sample points. Not yet
reviewed by a human.

**Prediction.** Take a narrow, strong core plus a corona more than 10.75 times wider, with the matching amplitude ratio.
Its lattice ground state at that density is m.c.c., neither FCC nor BCC.

## Shared with the other repositories

The frustrated-cycle threshold is proved here with vectors ([experiments/EPR_born_chsh](experiments/EPR_born_chsh)) and in
FrustratedOptimality with a dual certificate. One Lean theorem joins the two, proposed and not yet verified independently:
[experiments/CONV_bridge](experiments/CONV_bridge/RESULT.md). The list of what the repositories really reuse from each other
is proposed in DualScale-OptDL, file `docs/CONVERGENCE.md`.

## What is open

- Non-lattice competitors: periodic configurations with several particles per cell. This is the first prerequisite.
- Finite temperature. Order of magnitude first: the largest gain of m.c.c. found is 4.0e-20 A1 (table P6-7), so no measurable consequence is known; the m.c.c. result is a statement of lattice geometry.
- The phase diagram away from the self-dual line.
- Which real soft-matter systems fall in this regime: microgels, star polymers, coated colloids, Rydberg-dressed atoms.

## Statistical-physics reading (proposal, 2026-12-19)

Charged-lattice sums read as partition functions (energies log n, signed degeneracies, complex inverse temperature), their zeros as Fisher zeros; the two-shell beat is the two-level model. This is a **hypothesis to check in the literature**, not a result: [`docs/FISHER_ZEROS.md`](docs/FISHER_ZEROS.md). Plans: [`ROADMAP.md`](ROADMAP.md), [`TODO.md`](TODO.md). Upstream certified inputs (tier B proposed, verification due): dominance half-planes (NaCl 2.29, CsCl 2.363, ZnS 2.2065) and four `pent2` zeros, in `SocrateAI-Scientific-FrustratedOptimality` (`RESULTS_LOG.md`).

## Proof tiers

| tier | meaning |
|---|---|
| [A] | Lean 4 |
| [B] | certified in ball or interval arithmetic |
| [B\*] | certified in float64 outward-rounded intervals |
| [C] | proved by hand |
| [L] | cited from the literature |
| [X] | floating point |
| [S] | finite-temperature simulation |

## Related

- Mathematics: [SocrateAI-Scientific-FrustratedOptimality](https://github.com/xaviercallens/SocrateAI-Scientific-FrustratedOptimality),
  v3.6.0, DOI [10.5281/zenodo.25276092](https://doi.org/10.5281/zenodo.25276092).
- Corrections and discussion: GitHub issues are welcome.

License: MIT.

---

## En français

**Des théorèmes certifiés sur les réseaux à la physique de la matière molle.** Volet physique du programme
« optimisation frustrée » de SocrateAI Lab. Carnet de recherche ouvert, en cours, **non relu par des pairs**.

Prenons des particules qui se repoussent par deux gaussiennes : un cœur étroit et fort, plus une couronne large et faible.
Quand la couronne est beaucoup plus large que le cœur, l'énergie d'un cristal devient un problème de géométrie :
écarter à la fois les voisins du réseau et ceux de son dual. Le meilleur compromis n'est ni FCC ni BCC, mais un réseau
tétragonal centré intermédiaire, le réseau **m.c.c.**. Le dépôt mathématique le démontre pour les réseaux à température
nulle, avec des preuves assistées par ordinateur. Ici, on remonte vers la physique : d'abord rendre le pont rigoureux,
puis tester les configurations qui ne sont pas des réseaux, puis la température, et enfin chercher des systèmes réels.

Par où commencer : [FOUNDATIONS.md](FOUNDATIONS.md) (ce qui est démontré), [docs/DICTIONARY.md](docs/DICTIONARY.md)
(le pont), [PROGRAMME.md](PROGRAMME.md) (les pistes), [AGENTS.md](AGENTS.md) (les règles).
