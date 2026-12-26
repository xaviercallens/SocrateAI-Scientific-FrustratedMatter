# Track E — result (25 Dec 2026)

Tier proposed by the producer: **B proposed** for the three sign statements (Arb, every box certified), **L proposed** for the
two tail bounds and the monotonicity argument written below (short proofs, not read by anyone else). No tier is set by an AI.
Not verified by another model family yet: see `VERIFY.md`.

## Statements and verdicts

| Prediction | Statement | Outcome | Verdict under the prereg |
|---|---|---|---|
| E1 | no real zero of Z for rock salt on [0.55 ; 2.24] | Z < 0 on 170 boxes of width 0.0099; largest upper bound -1.7871 | **held** |
| E2 | the same for CsCl on [0.55 ; 2.310] | Z < 0 on 177 boxes; largest upper bound -0.3282 | **held** |
| E2 | the same for zinc blende on [0.55 ; 2.200] | Z < 0 on 166 boxes; largest upper bound -0.2660 | **held** |

No box had to be refined: the first subdivision (width about 0.01) was enough everywhere. Nothing is inconclusive.
Outside the prereg: [0.501 ; 0.55] is also certified negative for the three crystals. The open end 1/2 itself is covered by the
Madelung control (the value at 1/2 is a ball that excludes 0). The piece ]1/2 ; 0.501[ is not covered by a box.

Units. CsCl and zinc blende are written in doubled coordinates (n = |x|^2 with integer x), as in article 1; the values of Z
depend on that scale, the sign does not.

## What was computed

Z(s) = sum over x != 0 of q(x) |x|^(-2s), continued by cutting the Mellin integral of the theta series at 1:

pi^(-s) Gamma(s) Z(s) = sum_{n>=1} a(n) E(s, pi n) + P^(-3) sum_{m>=1} D(m) E(3/2 - s, pi m / P^2) - 1/s,
E(a, x) = x^(-a) Gamma(a, x) = int_1^inf u^(a-1) exp(-x u) du.

a(n) is the total charge on the shell |x|^2 = n; D(m) is the sum over |k|^2 = m of the structure factor of the cell of side P
(P = 2 for rock salt, 4 for the two others); the term with k = 0 is absent because the cell is neutral; -1/s comes from the
excluded origin. Both sums are cut (N = 60; M = 400 or 1600) and a bound on what is dropped is added to the ball.

## The three short proofs the certificate rests on (s real, 1/2 <= s <= 5/2)

1. **Enclosure on a box.** For x > 0, E(a, x) is increasing in a (the integrand u^(a-1) is, since u >= 1). So on a box
   [a1 ; a2] the value lies between E(a1, x) and E(a2, x), both computed at exact points.
2. **Tail of the first sum.** |a(n)| <= r_3(n) <= (2 sqrt n + 1)^3 <= 27 n^(3/2). For s <= 5/2, u^(s-1) <= u^(3/2) <=
   exp(3(u-1)/2), so E(s, x) <= exp(-x)/(x - 3/2). With x = pi n: each term is at most 27 n^(3/2) exp(-pi n)/((pi - 3/2) n)
   < 16.5 n^(1/2) exp(-pi n). Successive terms decrease by a factor below 0.062, so the sum over n > N is below
   1.07 x 16.5 x exp(-pi) (N+1)^(1/2) exp(-pi N) < 0.76 (N+1)^(1/2) exp(-pi N), which is below the bound used,
   2 (N+1)^(3/2) exp(-pi N).
3. **Tail of the second sum.** |D(m)| <= r_3(m) x (number of charged sites in the cell) <= 27 m^(3/2) P^3. For s >= 1/2,
   a = 3/2 - s <= 1, so u^(a-1) <= 1 and E(a, x) <= exp(-x)/x. Each term of P^(-3) sum is at most
   (27 P^2/pi) m^(1/2) exp(-pi m/P^2) <= 137.6 m^(1/2) exp(-pi m/16) for P <= 4. For m > 400 successive terms decrease by a
   factor below 0.823, so the sum over m > M is below 5.65 x 137.6 x exp(-pi/16) (M+1)^(1/2) exp(-pi M/16)
   < 640 (M+1)^(1/2) exp(-pi M/16), below the bound used, 1700 (M+1)^(1/2) exp(-pi M/16). This needs M >= 400.

Size of the two bounds in the runs: 1.3e-79 and 2.6e-30 (rock salt), 1.3e-79 and 2.5e-132 (the two others).

## Controls (all run, `out/run_all.txt`)

| Control | Kind | Outcome |
|---|---|---|
| -Z(1/2) against the Madelung constants 1.7475645946331822, 1.76267477307099, 1.63805505338879 | positive (threshold 1e-9) | gaps 9e-18, 1.6e-15, 5.8e-16 (the last two limited by the 15 digits of the reference) |
| formula against a direct sum over |x|^2 <= 4000 at s = 2.4 | positive, tests the assembly | gaps 1.1e-7, 2.2e-7, 3.4e-7 (see the note below) |
| c_2 flipped | negative on the value | value changes from -4.2843 to -4.3950 at s = 2.4: caught |
| pole term dropped | negative | -Z(1/2) becomes -0.2524: caught; the sign run gives "certified positive" boxes, exit 1 |
| planted zero at 1.3 (Z minus its value at 1.3) on [1.2 ; 1.4] | negative on the tool | 49 boxes negative, 49 positive, 6 undecided, all within 1.7e-6 of 1.3; exit 1 |
| the same function away from the zero, [1.31 ; 1.4] | positive on the tool | certified, 11 boxes |

Two things a reader should know.
- The control "c_2 flipped" changes the value but **not the sign**: the sign run on the flipped series still certifies
  "negative" on the whole interval (largest upper bound -1.7949). The sign statement is therefore not sensitive to an error
  of that kind; only the value controls are. I report it as observed; the prereg asked for "a different result", which holds
  for the value.
- The note printed by the direct-sum control ("direct tail ~ 4e-3") is a rough size I typed, not a bound; the observed gaps
  are far smaller. The control only shows agreement to about 1e-7.

## Is it known? (brief, §1.3)

`docs/LITERATURE_2026-12-23.md`, section 3: no statement of the sign on the whole interval was found in what could be read
(Burrows, Cooper, Schwerdtfeger, arXiv:2202.01392, give values at isolated points). The search was short. Until someone finds
it, this is a computation of its own and not a counter-check.

## Reading without prediction

For the three crystals the charged sum keeps the sign of its first shell for every power law |x|^(-2 sigma) with
1.1 <= 2 sigma up to the edge of the half-plane certified in article 1. Together with article 1 (no zero to the right of 2.24,
2.310, 2.200, where Z stays close to its first term, which is negative), this gives: **no real zero for sigma >= 0.55**
for the three crystals. That last sentence joins two certificates made by the same producer; it is not a third certificate.

Consequence for the "free energy" F = -log|Z| of `docs/FISHER_ZEROS.md`: it has no singularity on the real axis for
sigma >= 0.55, so the draft P-F2 has no object (see `prereg/DRAFT_P-F2_real_axis_free_energy.md`).

## What this does NOT show

- Nothing for sigma < 1/2, and nothing about complex zeros.
- Nothing about a physical system: a pair law in r^(-2 sigma) with sigma > 1/2 on a rigid lattice of point charges.
- Not that the sign is new.

Reproduce: `python3 -I controls.py`, then `python3 -I sign_real_axis.py nacl 0.55 2.24` (and `cscl 0.55 2.310`, `zns 0.55 2.200`)
with python-flint; about 50 seconds in all on one core.

## Addendum, 25 December 2026 — after the cross-family verification (`../VERIFY_agy_M_E_2026-12-25/`)
The text above is unchanged. Corrections:
- Proof 2, displayed step: 1.07 x 16.5 x exp(-pi) = 0.7629, not below 0.76. Read "< 0.77". The bound used by the code,
  2 (N+1)^(3/2) exp(-pi N), is unaffected.
- Planted zero: the six undecided boxes lie within 1.8e-6 of 1.3 (not 1.7e-6).
- When a run is not certified, the line "undecided at width 1e-6" also counts boxes that are certified positive, and
  "smallest certified box" is meaningless if no box was certified. The exit code and the RESULT line are right.
- **Limit of the controls** (verifier's mutants): `controls.py` does not test the enclosure on boxes, and its tolerances
  (1e-9, 5e-3) are far above the ball radius; two wrong versions of the evaluator pass it. An enclosure control is owed.
No tier is set.
