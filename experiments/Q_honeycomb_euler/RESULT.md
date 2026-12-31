# Track Q — the charged honeycomb sum: result (27 Dec 2026)

Producer: Claude Code session (written with AI assistance), chantier 1 of the owner's H61 & H76 programme. Protocol:
`prereg/Q_honeycomb_euler_quarantine.md` (sha256 in `PREREG.sha256`, pushed in commit `ccfd1ef` before any run).
**No tier is set by an AI. Nothing here has been checked by a second model family yet (VERIFY.md owed).**
Numbers copied from `out/honeycomb_euler_check.txt` and `out/honeycomb_euler_check.json`; Lean output in `out/lean_check.txt`.
Errors and deviations: `LOG.md`.

## Statement
Honeycomb with nearest-neighbour distance 1: A = (1 - w) Z[w] with charge +1 (contains the origin), B = 1 + A with charge -1.
**(F) M(s) = sum' over A of |x|^(-2s) - sum over B of |x|^(-2s) = 3 (3^(1-s) - 1) zeta(s) L(s, chi_-3)**, Re s > 1.
Proof (PREREG section 2): the A-sum is 3^(-s) times the Z[w]-sum (multiplication by 1 - w); x -> -x maps B onto the hexagon
centres; the three cosets fill Z[w]; the Z[w]-sum is 6 zeta L (classical). Very probably classical as a whole; literature not
searched; nothing is called new.

## Frozen predictions
| Id | Prediction | Outcome | Verdict |
|---|---|---|---|
| Q1 | Arb balls of both sides overlap at s = 2, 5/2, 3 (and 3/2), radii < 1e-60 | overlap at all four; largest radius 1.03e-72 | **held** |
| Q2 | midpoints agree with the verifier's 32 printed digits | within 4.9e-32 | **held** |
| Q3 | Ewald ball at s = 1 contains -pi log 3 / sqrt 3, radius < 1e-60 | contains it, radius 2.0e-73 | **held** |
| Q4 | (S) 2c(n) = 3r(n/3)[3 \| n] - r(n) and (S') c(n) = 9R(n/3)[3 \| n] - 3R(n), all n <= 1e5 | 0 mismatches each | **held** |
| L1 | (S) in Lean for every n, no sorry, standard axioms | proved (`coset_identity`) | **held** |
| L2 | (S') in Lean for n up to a stated bound by decide | n <= 30 (bound lowered from a first try at 60, memory cap) | **held, bounded** |

## Certified values (Arb, 320 bits; ball = midpoint +- radius; tails below 1e-100 included in the radius)
| s | M(s), Ewald on exact integer shells (43 significant digits, truncated) | radius LHS | radius RHS | ball of LHS - RHS |
|---|---|---|---|---|
| 3/2 | -2.331795702038053823508977929669700567240725 | 4.35e-90 | 1.24e-95 | -7.8e-91 +- 4.3e-90 |
| 2 | -2.570381910968298805835023597399149207938356 | 6.40e-73 | 1.40e-95 | -4.1e-75 +- 6.4e-73 |
| 5/2 | -2.730285273316930194182745625386131095079716 | 3.30e-88 | 1.63e-95 | 5.8e-89 +- 3.3e-88 |
| 3 | -2.833725134591043069631601367932617986527375 | 1.03e-72 | 1.82e-95 | 8.0e-75 +- 1.0e-72 |
| 1 (continuation) | -1.992662270726116374223017773113075915652843 | 1.99e-73 | 5.4e-96 (closed form) | contains 0 |
So the two sides **agree within 1.1e-72** at the three frozen points (within 4.4e-90 at s = 3/2). This is a statement about
these values; the identity itself rests on the hand proof. The larger radii at s = 1, 2, 3 come from Arb's incomplete gamma at
the integer orders 0, -1, -2; the 60 printed digits are in the JSON.

## Controls
| Id | What | Outcome |
|---|---|---|
| K1 | wrong factor 3(3^(-s) - 1) zeta L: balls disjoint from the LHS | disjoint at all four s; gaps 2.124, 0.857, 0.434, 0.236 (s = 3/2, 2, 5/2, 3) |
| K2 | uncharged sum (charge +1 on B): disjoint from (F); overlaps 3(1 + 3^(-s)) zeta L | both, at all four s; gaps 8.9, 6.9, 6.3, 6.1 |
| K3 | Ewald over all of Z[w] overlaps 6 zeta L | pass at all four s |
| K4 | small cut-offs (n <= 8, m <= 20): with the tail the ball contains the reference; without it, not | pass; e.g. s = 2: truncation error 1.1e-12, tail bound 3.1e-11 |
| K5 | L(s, chi_-3) by `acb.dirichlet_l` and by Hurwitz zeta overlap | pass |
| K6 | exact mutants: the 3^(-s) coefficients and the uncharged count are refused | refused first at n = 3 and n = 1; C in place of B gives the same counts (positive) |
| K7 | the verifier's mpmath Ewald method (re-typed, cited), not a certificate | differences 2.2e-48 to 3.1e-48 from the Arb midpoints |
| K8 | Lean: the 3^(-s) coefficients refused | `mutant_refused` (fails at n = 3) |
Lean gate controls: a `sorry` mutant is caught by `sorry_grep.py` and by `#print axioms`; a mutated statement of
`coset_identity` is refused.

## Lean
`lean/HoneycombShells.lean` (Lean v4.34.0-rc2, Mathlib at the same tag; build notes in `lean/README.md`).
- `coset_identity`: for **every** n, 2 c(n) = 3 r(n/3) [3 | n] - r(n). This is the coset part of the proof (steps 2-4) at the
  level of shell counts, with c(n) = #A_n - #B_n and r(n) the count of all of Z[w].
- The link to zeta L, r(n) = 6 sum_{d | n} chi_-3(d), is **not** formalised (tier L). It enters only as an explicit hypothesis
  (`charged_coefficients_of_r_formula`), and as a **bounded check** for 1 <= n <= 30 (`r_formula_upto`,
  `charged_coefficients_upto`, by `decide +kernel`).
- `#print axioms`: propext, Classical.choice, Quot.sound for all six theorems; no sorry, no native_decide.
- Compiled with `lean` against an existing build of the same Mathlib revision; `lake` not run on this directory; not
  built by the CI. Producer = verifier for the Lean file.

## Quarantine (the point of the track)
For Re s > 1 no factor of (F) vanishes (Euler products; |3^(1-s)| < 1), and on Re s = 1 the factor 3^(1-s) - 1 vanishes at
s = 1 + 2 pi i k / log 3 with **k != 0** (at k = 0 it cancels the pole of zeta: M(1) = -pi log 3 / sqrt 3, certified above).
So sigma* = 1 exactly, the abscissa of absolute convergence; every Bohr-equivalent series factorises the same way. **The
charged honeycomb is not a valid test case for a frontier sigma* > 1** (the phenomenon of tracks B and C) and is quarantined
as such. It could serve as an exact negative control (sigma* = 1) for the Bohr-torus tools; not done here. Tier proposed for
this paragraph: C (one-line argument) + L (non-vanishing of Euler products, L(1, chi_-3) = pi/(3 sqrt 3)).

## Blocked: the "dyadic 4A2 crystal"
M_4A2(s) = 3(12 16^(-s) + 4^(-s) - 1) zeta L(chi_-3) - 3 L(chi_-4) L(chi_12) has no lattice definition in any source available
here, and its coefficient a(16) = 36 exceeds r_A2(16) = 6, so it is not a +-1 decoration of A2 at the same norms. Not
implemented, not computed, no claim. Blocked until a definition (point set, charges, normalisation) is given.

## Physics readings
Bohr frontier, frustration index, Madelung constant: motivation only, no claim (tier X in the programme's wording; this
repository's [X] means floating point). No energy of any material is computed.

## Tiers proposed (none set) and verification request
(F): C + L. Enclosures of the table: B (Arb, rigorous tails). (S) for every n: A proposed (Lean), once re-checked by someone
else. (S') beyond n <= 30: L (classical formula) plus the exact Python check to 1e5 (an integer computation). sigma* = 1: C + L.
**Request to a verifier of another family**: re-derive the Ewald formula and the two tail bounds in `honeycomb_euler_check.py`
(docstring of `ewald`), re-run the script, compile the Lean file with `lake`, and check the definitions in Lean (which coset is
A, B; the sign convention of c).

## What this does NOT show
No frontier or zero-free region for any other sum (rock salt, CsCl, cubic, 3D); no proof of (F) by numerics; no Lean proof
of r(n) = 6 R(n); no physics.
