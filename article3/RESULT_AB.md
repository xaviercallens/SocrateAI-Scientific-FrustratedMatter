# Article 3 — RESULT of PREREG A+B, stage X (25 December 2026, night)

Producer: Claude Code (written with AI assistance). Protocol `PREREG_AB.md`, unchanged (hashes in `PREREG_AB.sha256`,
verified after the run). Floating point only, zero lists not certified complete: **proposed tier X**. No tier is set.
Not yet read by a second model family. Output: `ab_output.txt`; scans in `scans/`.

## Controls: pass
Zinc blende 11 kept, 11 in band; CsCl 9 kept, 6 in band: the F45 numbers, with a scanner rebuilt from the F45 source.
No zero was dropped by the re-evaluation at 4N in any case. Wrong period (golden ratio): P between 0.40 and 1 everywhere,
as expected.

## Verdicts, criteria as frozen
| case | rho | kept zeros n | in band x | P(Bin(n, 0.2) >= x) | verdict | my estimate beforehand |
|---|---|---|---|---|---|---|
| ideal wurtzite | 0.080 | 11 | 11 | 2.1e-8 | **supported** | supported (0.8): right |
| perovskite seen from A | 0.306 | 16 | 13 | 2.5e-7 | **supported** | supported (0.6): right |
| cuprite seen from O | 1.239 | 9 | 4 | 0.086 | **refuted** | refuted or inconclusive (0.6): right |
| perovskite seen from B | 1.391 | 2 | 2 | — | **inconclusive** (n < 8) | refuted (0.6): wrong |
| perovskite seen from O | 1.500 | 3 | 3 | — | **inconclusive** (n < 8) | supported (0.5): wrong |
- **Prediction A: inconclusive** by its own rule (3 cases with n >= 8, 4 needed). My estimate "held (0.55)" is therefore
  not borne out.
- Cuprite is the only case with equal signs (zeros expected at half-periods): it is the one that fails.

## Observations, not verdicts (seen after the run; they prove nothing)
- On the three cases that count, the in-band fraction decreases as rho increases (1.00, 0.81, 0.44 for rho = 0.08, 0.31,
  1.24), and the two in-sample crystals fit the same order (zinc blende 0.70: 1.00; CsCl 4.00: 0.67). Three points cannot
  carry a rank test; this would need more crystals, chosen and frozen beforehand.
- The five zeros of the two inconclusive cases are all in band.
- Wurtzite and zinc blende have the same T2 and both give 11 of 11, in different windows.
- The windows of perovskite B and O hold very few zeros below height 300 (2 and 3): their certified zero-free
  abscissas (1.97, 1.96) leave a thin strip. A taller window would be a new, separately frozen round.

## Limits
Floating point; completeness not certified (the certified count of F45 took 41 core-hours for two crystals); one window per
crystal; the index rho was defined by the producer the same day; a single scanner (the F45 one, extended).

## Verification requested
An independent recount of the zeros of the five cases in their windows with another evaluator, and a line-by-line check of
this file against `ab_output.txt`.

## Addendum of 25 December 2026, late evening — after the cross-family verification (`verify_agy_AB/`)
The text above is left as written. Corrections:
1. **Wurtzite has 12 zeros in its window, not 11**: the scan missed 1.55374 + 83.44026 i (grid edge). All seven windows
   were rescanned with a margin (`scans_padded/`, `ab_output_padded.txt`, same frozen analysis script): wurtzite 12 of 12,
   tail 4.1e-9, still **supported**; every other count unchanged; prediction A still undecided. The frozen run and its
   output are kept.
2. The sentence "the two in-sample crystals fit the same order" is **withdrawn**: pooled, the five fractions are not
   monotone in rho (1.00, 0.81, 1.00, 0.44, 0.67).
3. "It is the one that fails" should read: cuprite is the only new case refuted; the control CsCl is refuted as well.
4. The wrong-period control ignores the phase 1/2 for cuprite; with the phase the verifier finds 5 of 9 (P = 0.02).
5. "Wurtzite and zinc blende both give 11 of 11" becomes 12 of 12 and 11 of 11.
Status: zeros, counts and verdicts confirmed by a second model family with its own evaluator; completeness checked by it in
floating point only. Still proposed tier X; no tier set.
