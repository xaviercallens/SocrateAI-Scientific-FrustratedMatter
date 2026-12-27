# V3 — controls of the three Rouché checkers against the reviewer's two mutants (26 Dec 2026)

Producer: Claude (Anthropic), AI assistance declared. **Not reviewed.** No tier is set here; no certified statement
changes. PREREG: `../../prereg/V3_checker_controls.md`. Lines copied from `out/summary_B.txt`, `_C.txt`, `_D.txt`.

| checker | baseline (L, tail, least, margin, winding) | planted samples M_f | planted run | mutant M1 (right edge) | mutant M2 (arc / M^2) |
|---|---|---|---|---|---|
| B rock salt, `rouche_check.py` | 32.776384, 1.098463e-01, 1.364325e-01, 2.356955e-02, 1 | 52 | refused | refused by the edge control | certifies the planted run: separated |
| C simple cubic, `rouche_lattice.py` | 43.872261, 2.721610e-01, 3.089624e-01, 2.064963e-02, 1 | 101 | refused | refused by the edge control | certifies the planted run: separated |
| D exact control, `rouche_dh.py` | 1.122537, 1.660839e-07, 1.728785e-03, 1.618414e-03, 1 | 3 | refused | refused by the edge control | certifies the planted run: separated |

Predictions R1 to R4 **held** for the three checkers: the baselines print the stored values digit for digit, the
planted runs are refused, M1 is stopped, M2 is separated from the correct script by the planted run.

## Limits
- The edge control is one assertion; it stops the mutant as written, not every wrong abscissa (stated in the PREREG).
- The planted number of samples is computed from the baseline output of the same script; a mutant that also changes
  L would change M_f. An independent recomputation of L and of the tail is the stronger control, not done.
- The large runs of track B (N = 1e6 disc, the strips) were not re-run with the modified script; the change adds an
  exit path only and cannot turn a refusal into a certificate.
- Mutants written by the producer from the reviewer's description; the reviewer has not seen this round.
