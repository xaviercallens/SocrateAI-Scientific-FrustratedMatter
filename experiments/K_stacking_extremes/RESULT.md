# Track K — result (27 Dec 2026)

Producer: Claude Code session (written with AI assistance). Protocol: `prereg/K_stacking_extremes.md` (hash in
`PREREG.sha256`, committed before the run, commit a59b8d6). **No tier is set by an AI. Not verified by another model
family, and the hand proof has been read by nobody else.** Numbers below are copied from `k_output.txt` and
`k_faults_output.txt` by the script that wrote this file's tables. The first run is the only run.

## Statement
Among periodic stackings of triangular layers in which consecutive layers differ, and for the pair potential
exp(-alpha r^2), the cubic stacking ABC has the least energy and the hexagonal stacking AB the greatest, **for every
alpha, every layer spacing and every in-plane scale**; equality only for these two. By positivity the same holds for
every positive mixture of Gaussians, hence for f_{a,u} with u > 0 at every a and every density. Proof:
`PROPOSITION.md` (finite Fourier analysis, Jacobi's triple product, Jensen and a chord bound; hand proof, tier C).

**What it gives here.** The ABC stacking of given layers is a Bravais lattice (FCC at the ideal spacing, rhombohedral
otherwise). So hexagonal close packing, at any c/a, and every other periodic stacking of triangular layers, lies
strictly above a lattice, for all a, u > 0 and densities. P6-10 ("hcp lies above the lower of FCC and BCC", tier X, four
points) then holds **in sign** for all parameters; its sizes (4.453e-6 and so on) stay tier X/Arb as they are. And
no periodic stacking of triangular layers can be a non-lattice competitor in C8 / N.

## Frozen predictions
| Prediction | Outcome | Verdict |
|---|---|---|
| K1 count: 1365 words, 25 935 cases | 1365 words, 25935 cases | **held** |
| K1a: first sum > 0 off the cubic words, 0 on them; least value / x^4 in [0.0025, 0.0026] at ABACBC, x = 19/20 | violations 0; cubic cases 76; least value / x^4 >= 0.002548 (word ABACBC, x = 19/20) | **held** |
| K1b: second sum < 0 off the hexagonal words, 0 on them; least value / x^4 = 1/6 within 1e-4 | violations 0; hexagonal cases 114; least absolute value / x^4 >= 0.166667 (word ABABABABABAC, x = 1/20) | **held** |
| K2: layer formula = `th_hcp`, = FCC theta, = plain enumeration (9 lines) | 9 of 9 lines pass | **held** |
| K3: E(ABC) < E(s) < E(AB) certified on the grid | 17 intermediate words x 108 points = 1836 cases; not certified: 0; least gap / (E(AB) - E(ABC)) = 0.03491 at ('ABACBC', 16, '2', '2', '0.92') | **held** |
| K5: regression on the P6 values 4.453e-6 and 3.555e-10 | 4.453e-6 (P6 VERIFY prints 4.453e-6); 3.555e-10 (P6 VERIFY prints 3.555e-10) | **held** |
| K4: with u < 0 the order reverses at least once (guess: at a = 3) | 12 of 12 points: [(3, '0.9', '-0.5', '-4.63e-6'), (3, '0.9', '-1', '-9.26e-6'), (3, '0.9', '-2', '-1.85e-5'), (3, '1.1', '-0.5', '-2.23e-6')] | **held**; the guess was too narrow (see Remarks) |
| planted faults, each caught | 5 caught, 0 missed, of 5 | **held** |

`kcheck.py`: 18 PASS, 0 FAIL, exit 0. `kcheck.py --all`:

    none (positive control): control passes; 18 pass, 0 fail
    no_shift: caught; 3 pass, 15 fail
    rho_swapped: caught; 3 pass, 15 fail
    k1_two_for_three: caught; 17 pass, 1 fail
    k1_no_neighbour_rule: caught; 16 pass, 2 fail
    k1_strict_everywhere: caught; 17 pass, 1 fail

## Remarks
- **K1 is a counter-verification**, by a new code in exact integers, of H103/H104 of the source repository (same
  least values: 0.002548 x^4 at ABACBC, x = 19/20, and x^4/6). It adds no new case.
- **K4.** The order is reversed at all 12 control points, not only at a = 3, and the gap is proportional to u
  (-4.63e-6, -9.26e-6, -1.85e-5 at a = 3, 0.9 rho*): at these parameters the difference between stackings comes
  almost entirely from the wide Gaussian. The control shows that the sign of the weights matters; it is not a
  statement about any attractive model.
- **K1 fault `k1_no_neighbour_rule`** (corrected after the merge). When equal consecutive letters are allowed (363 words
  of period 2..6, 6897 cases), the second inequality fails in 5137 cases: the upper bound uses the hypothesis
  "consecutive layers differ". The first inequality does not fail: its sum is never negative. The 323 cases counted for
  K1a are 3-periodic words other than ABC (AAA, AAB, ...), whose sum is positive instead of zero. There the hypothesis
  is used for the equality case only.
- **Least gap in K3**: 0.0349 of E(AB) - E(ABC), for ABACBC at a = 16, 2 rho*, u = 2, spacing 0.92 x ideal. Between
  the two extremes the order of two stackings depends on the scale (H105 of the source repository; not re-run here).

## Tiers (proposed, none set)
| item | proposed | why |
|---|---|---|
| Proposition and corollary, all parameters | C | hand proof; steps 2 and the corollary use Jacobi's triple product and Poisson summation (L) |
| K1, 25 935 exact cases | B | exact integer arithmetic with a rigorous tail bound |
| K3, 1836 cases | B on the grid only | Arb balls at 500 bits |
| P6-10 "in sign for all parameters" | C | consequence of the corollary |

## What this does NOT show
Nothing on BCC against FCC or m.c.c.; nothing among all non-lattice configurations (C8 / N stays open: one family
is excluded); nothing at T > 0, where hcp and FCC differ by entropy; nothing for charged structures (SiC polytypes,
article 3 draft C: the proof needs positive weights); no real material. Not claimed to be new: Betermin-Petrache
(arXiv:1607.08716) and Coulangeon-Schurmann (arXiv:1802.02072) were not re-read for this track.

## Owed
1. VERIFY.md by an independent verifier (another model family): the proof of `PROPOSITION.md` line by line, and a
   re-run of `kcheck.py` with its own mutants.
2. A reading of the two papers above to decide whether the statement is in the literature.
3. Owner's decision: whether the article sentence on hexagonal close packing and the row P6-10 are reworded, and
   whether FOUNDATIONS gets an entry. **Nothing was changed in the article, in P6 or in FOUNDATIONS.**

## After the cross-family reading (27 Dec 2026)
`VERIFY.md` is now written: one run of `agy` (Gemini Carbon, High) on commit `5c1041a`, verdict `accept_with_notes`;
its full text is `V2_agy/REPORT.md`. Item 1 of "Owed" is done for the text as it was at that commit. No tier is set
or promoted. What the text above gets wrong or leaves out, apart from the remark already corrected:

- **Two printed bounds are rounded the wrong way.** "least value / x^4 >= 0.002548" and "least absolute value / x^4
  >= 0.166667" come from `k_output.txt`, where the number after ">=" is rounded to six decimals, upwards in both
  cases. The exact least values are 0.0025476083... (ABACBC, x = 19/20) and 1/6 + 2.6e-17 (ABABABABABAC, x = 1/20).
  Both lie in the registered windows ([0.0025, 0.0026]; 1/6 within 1e-4). `kcheck.py` and its outputs are those of
  the registered run and are not changed.
- **"P6-10 then holds in sign for all parameters"** needs "at the ideal spacing", as the preregistration says: at
  another c/a the ABC stacking of the same layers is rhombohedral, not FCC, and this track does not compare hcp at
  that c/a with FCC or BCC. And "every alpha, every layer spacing, every in-plane scale" means positive ones.
- **Mixtures of Gaussians.** The statement needs a measure that is not zero and convergent sums; the precise form
  and its proof are in the section added at the end of `PROPOSITION.md`. The two-Gaussian family f_{a,u}, u > 0, is
  not concerned.
- **Limits of the checks (verifier's finding F5-1, not re-run by the producer).** K1a and K1b pass when there is no
  violation; they do not test the registered values of the least sums (the values are printed and were read by
  hand). K3, K4 and K5 see only differences of energies between stackings, K5 at u = 1 only: an error in the
  energy that keeps these differences would not be seen by `kcheck.py`. The verifier checked the formulas of
  `klib.py` by reading them.
- **Still owed.** The reading of Betermin-Petrache and of Coulangeon-Schurmann; a second reading of the complements
  added to `PROPOSITION.md` after this one.

