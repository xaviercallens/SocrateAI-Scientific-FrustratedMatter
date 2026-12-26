# Cross-family verification of PREREG A+B (25 Dec 2026) — producer's reading

`REPORT.md`, the scripts, the Rust crate (sources only) and the raw outputs in this folder were written by agy (Google
Gemini, "Gemini Carbon (High)") in an isolated copy at commit e54c178, with no commit or push right. They are copied
unchanged (no absolute path had to be replaced). Its first run hit its time limit before a report; a second run finished.
This file is the producer's (Claude Code). No tier is set.

## What the verifier confirmed with its own code
Frozen hashes and commit order; the first shells of the seven cases from the crystal definitions; T2, phases, rho; every
zero of the producer (42-digit Arb values, winding 1); offsets, counts, binomial tails and verdicts; the number of zeros
in each window by the argument principle (float, smooth truncation) for six cases; truncation error at 1.55 (at most
2.2e-4 at N, 4.6e-6 at 4N); two crystal mutants caught.

## What it found, each confirmed by the producer with a separate command
| # | Finding | Producer's check | Effect on a verdict |
|---|---|---|---|
| 1 | **Wurtzite: one zero missed**, 1.55374 + 83.44026 i. The scanner keeps interior minima of the grid only and the grid started exactly at 1.55, so a zero just above the edge was dropped | Newton from that point with the producer's scanner: zero at 1.553750758 + 83.440246583 i, \|Z\| = 5e-16. Then all seven windows rescanned with a margin (`run_ab_padded.sh`, `scans_padded/`, `ab_output_padded.txt`): counts 11, 9, 9, 16, 2, 3, **12**, the verifier's numbers | none: wurtzite becomes 12 of 12 (tail 4.1e-9), still supported; prediction A still undecided |
| 2 | RESULT_AB says the two in-sample crystals "fit the same order": false when the five are pooled (in-band fractions 1.00, 0.81, 1.00, 0.44, 0.67 by increasing rho: two inversions) | read: confirmed | none (it was an observation); sentence withdrawn |
| 3 | The wrong-period control does not subtract the phase 1/2 for cuprite; with it, 5 of 9 and P = 0.0196 instead of 0.56 | line 54 of `ab_analyse.py` read: confirmed; the number 0.0196 not recomputed by the producer | none (the control has no threshold in the prereg), but "P between 0.40 and 1 everywhere" holds only as coded |
| 4 | "the one that fails" is loose: CsCl (control) is refuted too and two cases are undecided | read: confirmed | none; wording corrected |

## Not checked by the verifier
Rigorous (ball arithmetic) contour integrals on the full windows: the completeness check is in floating point. The
zero-free abscissas taken from the other repository. Anything outside the windows.

## What this teaches (producer)
A grid scan that keeps interior minima must start outside the window. The F45 scans of the first article used certified
counts and are not concerned; the float scans of other rounds should be re-read for the same defect before being quoted.
