# Track E — log (25 Dec 2026)

Prereg: `prereg/E_real_axis_sign.md` (frozen 23 Dec 2026, sha256 in `prereg/SHA256_2026-12-23.txt`). Producer: Claude (Claude Code).
Machine: one core (core 4), python-flint (Arb) at 110 bits. Float nowhere in the certified path.

| # | What | Outcome |
|---|---|---|
| 1 | Trial: rock salt on [0.55 ; 0.60] | 6 boxes certified negative, 0.9 s. |
| 2 | First full run, `out/run_all_v1_FAILED.txt` | **Failed, kept as is.** (a) `controls.py` stopped on an assertion: the direct-sum control was placed at s = 2.4 written as a decimal, whose ball sticks out of the range allowed by the code. (b) The three crystals came out NOT CERTIFIED: 12 or 13 boxes undecided, all within 4e-6 of s = 3/2, with balls of radius 1e8 and more. (c) The strip [0.5 ; 0.55] stopped on the same assertion. |
| 3 | Diagnosis of (b) | Not a zero. At s = 3/2 the second sum contains Gamma(a, x) with a = 3/2 - s = 0; Arb's `gamma_upper` evaluated on a ball of `a` that contains 0 returns an enormous ball (the function is regular there, the enclosure is not). Check: at the exact points a = 0, a = ±1e-9 the same call gives 20 digits. |
| 4 | Amendment of the evaluator (not of a threshold) | Each term is x^(-a) Gamma(a, x) = int_1^inf u^(a-1) exp(-x u) du, increasing in a because u >= 1. On a box of `a` it is therefore enclosed by its values at the two end points, which are exact numbers. The code now does this for both sums. The refinement limit 1e-6 and the intervals are unchanged. The range of validity was widened from [1/2 ; 2.4] to [1/2 ; 5/2] and the tail bounds were re-proved for it (RESULT.md); the constants 2 and 1700 are unchanged. |
| 5 | Amendment of the bisection | A box whose ball is entirely positive is now recorded as "certified positive" and not refined further (it already refutes "negative"). Before this, the planted-zero control spent minutes refining the positive side. This cannot turn a failure into a success: such a box still counts as not certified and the exit code is still 1. |
| 6 | Second run, `out/run_all_v2_INTERLEAVED.txt` | **Not usable as a record, kept as is.** Two of my own runs wrote into the same file at the same time (a first launch that I believed finished was still running). The numbers in it agree with item 7, but the file mixes two outputs. |
| 7 | Third run, clean, `out/run_all.txt` | Controls as expected (exit 0). Rock salt, CsCl, zinc blende: certified negative on their intervals. Planted zero: not certified (exit 1). Mutant without the pole term: not certified (exit 1). Mutant with c_2 flipped: **still certified negative** (see RESULT.md, controls). Strip [0.5 ; 0.55]: assertion, not run. |
| 8 | Extra, outside the prereg, `out/run_extra_low_strip.txt` | [0.501 ; 0.55] certified negative for the three crystals. |

Deviation from the brief: none on thresholds. The two code amendments (items 4 and 5) were made after a failed run and are
described above; the failed outputs are kept.

Edit to the archived outputs: the absolute path of the working copy in the Python tracebacks was replaced by `<repo>/`. Nothing else was changed in them.

## 25 December 2026, after the cross-family verification
7. `hull` moved from inside `Zfun.__call__` to module level, text unchanged, so that it can be tested. The three certificates
   and `controls.py` were re-run: same boxes, same bounds to every printed digit (`out/run_after_refactor.txt`).
8. `controls_enclosure.py` added (the enclosure control owed after the verifier's mutants): the box enclosure against point
   values, Z on boxes against Z at points, Madelung constants at tolerance 5e-15. Its two negative controls reproduce the
   verifier's mutants 2 and 3 in-process and both are now caught. Limit: in the first of the two, part of the detection is
   trivial (the point ball does not even contain its own end point after outward rounding); the points inside the box are
   the meaningful ones. Not re-verified by another model family.
