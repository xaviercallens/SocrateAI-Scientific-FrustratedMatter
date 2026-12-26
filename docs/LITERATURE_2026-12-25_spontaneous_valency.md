# Reading note — "Breaking symmetry in nanoparticle superlattices via spontaneous valency" (25 Dec 2026)

Written with AI assistance (Claude Code). Requested by the owner from a press article. **The paper itself was not read**:
the publisher's page and the preprint page refused automated access. Everything below comes from two press texts
(a ScienceDaily release of 4 Nov 2026 reposting the MIT news item; the Phys.org copy of 2 Nov 2026) and from a search-engine
summary of the abstract. Nothing here is a result of ours, and nothing here enters an article.

## Reference (as given by the press pages)
N. Sbalbi, S. Kronenberger, H. Shinzawa, M. Ye, A. Jayaraman, R. J. Macfarlane, *Breaking symmetry in nanoparticle
superlattices via spontaneous valency*, Nature Materials (2026), doi:10.1038/s41563-026-02787-0; a preprint exists on
ChemRxiv (10.26434/chemrxiv.15000576, v2).

## What the press texts say
- The rule set aside: the ligands that connect nanoparticles had to be rigid, with controlled angles, or assembly failed.
- What was done: isotropic nanoparticles carrying very flexible polymer chains whose tips are charged, some positive and
  some negative. Chains bend towards tips of the opposite charge; this rearrangement limits how many neighbours a particle
  binds ("spontaneous valency"). Two knobs: particle size and chain length.
- What is claimed: fewer neighbours, hence more open lattices, including lattices "never seen before".
- According to the abstract summary: strong ligand attraction normally drives superlattices to dense packings; a deformable
  corona lets ligands align along the contacts between particles, which creates an effective valency.

## What the press texts do NOT say (so we do not know it)
Which lattices were obtained, their coordination numbers, which ones are new; the core material and the sizes; whether the
system is a mixture of two oppositely charged particle species or one species carrying both charges; whether a simulation
or a lattice-energy argument is given, and with which potential. Temperature and solvent conditions.

## Where it touches our work, and where it does not
1. **Article 1 of this repository (two-Gaussian repulsion, core and corona, T = 0).** Same family of objects (a hard core
   and a soft corona whose extent is a design knob) and the same theme (an isotropic particle that does not choose the
   densest lattice). The mechanism differs: ours is a purely repulsive, isotropic, pairwise potential and its exact lattice
   energy; theirs, as reported, is attraction between charged chain ends with a corona that deforms, i.e. not a fixed pair
   potential. Our theorem says nothing about their system. What can be said: both are examples where the softness of the
   corona, not the shape of the core, selects the lattice.
2. **Article 3 (charged lattice sums).** If, and only if, their crystals are ordered arrangements of two oppositely charged
   species, the electrostatic part of the lattice energy is a Madelung-type sum of the kind we certify, with screening.
   The press texts do not say this. No link is claimed.
3. Nothing in it concerns zeros of lattice sums.

## Leads this suggests (conjecture or dream level; none started, none frozen)
- L1. *Coordination by a valency cap.* For point charges, among CsCl (8 neighbours), rock salt (6) and zinc blende (4), the
  Madelung energy per ion at fixed nearest-neighbour distance is known; add a cap on the number of bonds per particle and
  ask which lattice wins as the cap goes from 8 to 4. This is a small exact computation with our certified constants, and
  very likely textbook material (Pauling's radius-ratio rules are the classical version): literature first.
- L2. *Screened sums.* Replace 1/r by a Yukawa tail and certify the sign and the ordering of the three lattice energies as
  a function of the screening length; the tools of track E (Arb enclosures) would apply. This would be the first contact
  of article 3 with an experimentally tunable parameter.
- L3. *Deformable corona in the two-Gaussian model.* Let the corona width depend on the number of neighbours and see
  whether open lattices appear. This leaves the frame of article 1 (no fixed pair potential): a new model, to be defined
  and frozen before any run.
Before any of these: read the paper (lattices obtained, binary or not, simulation model). The owner can supply the PDF.

## Sources read
- https://www.sciencedaily.com/releases/2026/11/261104012248.htm
- https://phys.org/news/2026-11-flexible-connectors-enable-materials-built.html
- not readable from here: the SciTechDaily page sent by the owner, the Nature Materials page, the ChemRxiv page.

## Addendum, 25 Dec 2026, late evening — the preprint was read (PDF supplied by the owner)
ChemRxiv v2, main text and SI section 7. What the press texts left open is now known:
- The system is a mixture of two oppositely charged species (gold cores 11.1 to 25.5 nm, PEG grafts of 3.5 or 10 kDa ending
  in COOH or NH2), assembled by slow dilution of NaCl (ionic strength of order 1 to 20 mM, Debye length below 10 nm).
- Lattices: CsCl-, Th3P4- and NaCl-type for equal particles of decreasing core size (coordination 8:8, 8:6, 6:6; equivalent
  hard-sphere packing 0.68, 0.58, 0.52); with unequal pairs, CaF2 and beta-UH3 types (claimed first realisations in
  nanoparticle superlattices) and an inverted Th3P4.
- Mechanism proposed: each contact recruits a fraction f of the chain ends (21 %, 17 %, 11 % in two-particle
  coarse-grained simulations), so the coordination is capped near 1/f.
- SI 7 computes Madelung energies of NaCl and CsCl with a screened Coulomb plus brush potential and finds CsCl lower in
  their conditions: this is exactly a charged lattice sum of the kind studied in this repository.
So the link with our charged-lattice work, left open above, exists, and it is their own baseline. Track V
(`experiments/V_spontaneous_valency/`) re-does that baseline with complete sums. The three leads L1 to L3 above are
superseded by the three leads of that track.
