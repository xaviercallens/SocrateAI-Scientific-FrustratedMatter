# Cross-family review of track W — how the producer read it (26 Dec 2026)

`REPORT.md`, scripts, mutants and outputs were written by another model family (Gemini, Antigravity CLI), brief: "try to
refute it". Copied unchanged, except that a user name in a directory listing of `protocol_audit_output.txt` is replaced by
`<user>`. The reviewer ran out of time: sections 4 (Lean) and 5 (protocol, wording) of its report are **not written**;
its raw outputs for them exist (`lean_verify_output.txt`: the file compiles, same three axioms, two mutants fail;
`protocol_audit_output.txt`: hash and commit order) but carry no verdict. This file is the producer's. No tier is set.

| Finding | Producer's check | Consequence |
|---|---|---|
| W1 replayed; the six arguments (a)–(f) checked by hand; D recomputed at 7 points with mpmath (agreement 1e-44) | — | accepted |
| one CsCl shell at exactly r = 10 (56 points) is dropped by the ball test `r <= 10` | `arb(300).sqrt()/arb(3).sqrt() <= 10` is False: true. Harmless (the tail bound covers r >= 10; the shell is worth 6e-45) | fixed in `../w1_certificate_v2.py` (102 shells) |
| comments say `u h(u)` where the code integrates `u^2 h(u)` | true | fixed in version 2 |
| **two mutants survive my controls**: all tails set to zero; one NaCl shell dropped in pieces 2–3 | true: my controls stopped before pieces 2–3 and never tested a tail | version 2 adds C6 (shell sums against Ewald at x = 2, 5, 8) and C7 (each tail against an actual remainder); both mutants now fail (`../mutants_v2/`) |
| W2 coordinates re-derived from the space group; energies equal to 7 digits; ordering confirmed, crossing near x = 9.57 | — | accepted; the ordering is tested at grid points, not certified |
| W3: 0 of 47 672 confirmed under every tie rule; a `1e-12` tolerance in `winner()` mislabels 682 pairs (ZnS shown as NaCl) at x = 16 | line 79 of `w23.py`: true | the counts of the last two columns at x = 16 are wrong by that amount; the result 0/47 672 is unaffected |
| "never wins for any rho >= 0" is true only as "never the unique minimum": at rho = 0 and lambda f >= 1/6 the three structures tie | true; the Lean theorems say exactly this (`never_strictly_lowest` for rho >= 0, `strictly_above` for rho > 0) | wording corrected in the addendum of `../RESULT.md`; "never selected" in `../LEAN_EVALUATION.md` should read "never strictly lowest, and strictly above for rho > 0" |

Not covered by a verdict of the reviewer: the Lean statements, the protocol and the wording of RESULT.md and LEAN_EVALUATION.md.
Version 2 of the certificate was written after the review and is not covered by it.
