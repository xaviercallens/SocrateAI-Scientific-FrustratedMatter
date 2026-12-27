# Statistical-physics reading of the charged-lattice zeros (proposal, tier X/L — not a result)

Status 2026-12-19. Source: `SocrateAI-Scientific-FrustratedOptimality` (experiments F22b, F22c-cert, F29-F32; `lean/Harmonic/TwoLayer.lean`). Nothing here is peer reviewed; the dictionary below is a **hypothesis to check in the literature before any claim**.

## Dictionary
A charged-lattice sum Z(s) = sum_n a(n) n^(-s) = sum_n a(n) exp(-s log n) has the form of a partition function: energy levels E_n = log n, signed degeneracies a(n) (shell charge sums), complex inverse temperature s = beta + i tau. Its zeros in the complex s-plane would then be **Fisher zeros** (zeros of Z in complex temperature); Re s is the real inverse temperature, Im s the imaginary part that drives the phase of each level.
- Two-level model: Z = g1 e^(-beta E1) + g2 e^(-beta E2). Zeros: Re beta = log|g2/g1| / (E2-E1), spacing 2 pi/(E2-E1) in Im beta, on a line (Lee-Yang/Fisher type). This is exactly the "beat" toy proved in Lean (`two_layer_zero_iff`, `beat_spacing`).
- Signs: a(n) < 0 is not a physical degeneracy. The physical reading needs a signed (charge-weighted) ensemble or a two-species gas; the Dirichlet-series gases (Julia's number-theoretic spin chain, Bost-Connes) are the nearest known objects — to be checked.
- "Rebel" zeros with Re s above the dominance bound sigma_dom cannot exist (F32): in physics language, no Fisher zero for beta > beta_dom because the ground-shell Boltzmann weight dominates. Zeros between 3/2 and sigma_dom would mark where excited shells compete with the ground shell: a *phase-coexistence* reading, to be tested.
- Bohr/Kronecker torus (F31): at fixed beta the phases p^(-i tau) are dense on a torus; zero of Z at beta is possible iff 0 is in the image of the torus map. This is the quenched-phase picture; sigma_B would be a "last Fisher-zero temperature".

## What to check before claiming (all open)
1. Literature: Fisher zeros of Dirichlet-series partition functions; Lee-Yang zeros of number-theoretic gases; charged-lattice (Madelung/Epstein) zeros. LL-20 section 4 search applies.
2. Is there a physically meaningful ensemble whose Z is the charged sum (ionic crystal with signed charge weights)? If not, keep the dictionary as analogy only.
3. Density of zeros per unit height (Jessen-Tornehave mean motion): compare with counts 10 (NaCl), 13 (zinc blende), 7 (CsCl) below t = 200 (F22b/c). A number out of a formula would be stronger than the alignment statistics of F29.

## Proposed experiments (preregister each, tag prereg/...)
- P-F1: Fisher-zero map of the two-level toy vs the NaCl shells 1,2 truncation: how many true zeros lie within 0.1 of the toy lines.
- P-F2: free-energy singularity: define F(beta) = -log|Z(beta)| along the real axis; locate the nearest zero in the complex plane and its crossing angle.
- P-F3: density from the torus integral (mean motion), then the hold-out.

## Addendum 2026-12-25: literature sorting
Each sentence of the dictionary above has a verdict (kept, reworded, removed) in `docs/LITERATURE_2026-12-23.md`, section 4.
The text above is left as written on 2026-12-19; read it with that table. Drafts for P-F1 to P-F3, not frozen, are in
`prereg/DRAFT_P-F*.md` and wait for the owner.
