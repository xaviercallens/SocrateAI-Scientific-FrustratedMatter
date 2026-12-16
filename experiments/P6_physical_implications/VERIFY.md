# P6_physical_implications verification (2026-12-17)

Verifier: a Claude Code session that wrote neither the section nor its scripts. An AI agent, not a human referee.
As asked, I read the article, tools/bct_diffraction.py, tools/energy_scale.py and paper/REFEREE_2026-12-17.md before writing my code, so I knew the
expected values. I opened paper/referee_check_2026-12-17.py only after my computations were finished.
I also wrote RESULT.md, from the article, because the producer had not.

**Verdict: accept_with_notes.** Three last digits in the article were wrong and are corrected in both languages. Everything else in the list of
RESULT.md is reproduced, and every physical direction is right. No tier is promoted. The study was not preregistered; verification does not repair that.

## 1. Method
verify/p6lib.py and verify/p6check.py (python-flint 0.9, 500 bits), written from the definitions in the article. They share no code with the scripts:
- theta series of BCT lattices by products of one-dimensional Jacobi theta functions (rigorous Arb balls); the dual lattice from its own description
  (h + k + l even), never by exchanging names. Checked by Poisson summation, by a direct sum of v(r), and by plain enumeration;
- rings from the inverse matrix of a primitive basis;
- hcp from a layer-by-layer theta series, checked by plain enumeration;
- printed numbers: the Arb ball must lie inside the rounding interval of the printed digits. Both tables are read from the two .tex files.

Run: `taskset -c 2,3 nice -n 19 /mnt/data/xdev-cache/venv-arb/bin/python3 -I verify/p6check.py none` (about 15 s) or `--all` (about 3 min).
Final result: 109 checks pass, 0 fail (verify/out_control.txt).

## 2. What was recomputed
| item | result | arithmetic |
|---|---|---|
| Table 2, c/a formula, mixture rings | agree after one correction; nearest mixture ring is 5.6% away from 7.47 or 8.89 | Arb |
| Illustration, densities, outer-transition formula | agree (70.898 nm, 2806 per cubic micrometre, 0.3582 nm) | Arb |
| Table 3: amplitudes, spacings, w, gain | agree | Arb |
| Table 3: windows | agree after one correction; csv edges within 8e-6 in log10 of mine | inside points Arb (a BCT lattice below BCC and FCC), outside X; Bain path only |
| Amplitude tolerance | a = 16: 0.549 to 1.822; a = 11: 0.982 to 1.018 | same |
| Maximum gain | 4.003e-20 A1 at a = 11.02; below 4.05e-20 on the whole of [10.7445, 12.75] (7816 boxes, monotonicity); below w(BCC) < 2.18e-20 beyond 12.5 | Arb |
| Temperatures | 4.64e-16 K, 4.0e-16 kB T, 4.64e-13 K (exact SI constants) | Arb |
| Ratios 3, 6, 10: BCC lower at 0.9, FCC lower at 1.1 | signs agree; sizes after one correction | Arb |
| hcp, ideal c/a | above the lower cubic lattice in the four cases; 4.45e-6 at a = 3, 1.1 rho* | Arb |
| Re-entrance | a = 3: FCC, BCC, FCC, BCC at 0.19245, 1, 5.1962; a = 16: FCC, BCC, BCT, FCC, BCC at 0.015625, 0.99244, 1.0076, 64 | X, Bain path |
| Double precision | BCC - m.c.c. = -1.1e-16 in two summation orders, true value +4.0e-20 | float, as intended |

Directions checked: compression turns BCC into FCC near rho* and FCC into BCC at both outer transitions; a stronger corona moves the strip to higher
density (both edges, all 41 rows, four ratios); c/a increases with density inside the strip and jumps at its edges (a = 16: 1.077 at the lower edge);
m.c.c. loses at a = 10 and wins above a sign change between 10.7445 and 10.7446; neighbours are beyond 6.38 core widths for a >= a_c.

## 3. Discrepancies, all corrected in English and French
| # | place | was | is | why |
|---|---|---|---|---|
| D1 | Table 2, BCC (211), q rho^(-1/3) | 12.215 | 12.216 | value 12.21553; rounded twice through the script's 12.2155 |
| D2 | Table 3, a = 16, lower window edge | 0.9925 | 0.9924 | edge 0.992443; at 0.992445 rho* a BCT lattice is certified below BCC and FCC. The csv gives 0.992451, within its step |
| D3 | Ratio 6, difference at 0.9 rho* | "about 1.5e-9" for both densities | 1.6e-9 at 0.9, 1.5e-9 at 1.1 | 1.561e-9 and 1.489e-9 |

None changes a conclusion. The referee report of 2026-12-17 did not detect them; it is left as it was written.

## 4. Planted faults (verify/out_faults.txt)
Positive control: passes (109 of 109). 13 of 13 faults caught:
| fault | checks that fail |
|---|---|
| amplitude exponent 1 instead of 3/2 | 10 |
| density exponent 1/3 instead of 2/3 | 18 |
| BCC and FCC exchanged | 20 |
| dual lattice not used | 53 |
| half of the reflections counted | 19 |
| Boltzmann constant in J/K instead of eV/K | 2 |
| length unit wrong by 10 | 6 |
| pi missing in the theta series | 46 |
| factor 1/2 per particle missing | 24 |
| hcp layers not shifted | 2 |
| wrong digit in Table 2 / in Table 3 / in the French table only | 1 / 1 / 1 |

## 5. Notes
- N1. Windows, tolerances and the sequence are checked on the Bain path only. That no other lattice wins there rests on the P1 search [X], not repeated here.
- N2. "At most 4.0e-20" is a rounded value: the maximum is 4.003e-20.
- N3. hcp was computed by the article at ideal c/a. With c/a free (scan of +-8%) it is slightly lower, but still above the lower cubic lattice:
  4.28e-6 instead of 4.45e-6 at a = 3, 1.1 rho*. The sentence stays true. Other stackings were not computed.
- N4. The strip width of 0.067% at a = 11 in the phase-diagram section (study P1) is 0.068% here, within the csv step. Not changed.
- N5. Not checked: numbers quoted from other papers (melting temperature 0.0087 at 0.24, microgel and nanoparticle ratios), and the literature statements.
  The entropy of 1e-3 kB is an illustration, not a computed value.
- N6. Recommendation only: Arb values would support [B] for Table 2, for A2/A1, spacings, w and gain in Table 3, for the bound on the gain, and for the
  FCC/BCC and ideal-hcp differences at ratios 3 and 6. The tiers stay [X] until the owner decides.
- N7. Producer, referee and verifier are sessions of AI agents and may share blind spots.

## 6. Publication
Nothing in the content of this section blocks publication. Two conditions for the owner: accept the missing preregistration, which the article states, and
push this directory before the DOI is minted, since the article cites it.
