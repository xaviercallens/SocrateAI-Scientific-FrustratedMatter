# Track K — verification (27 Dec 2026)

Producer of track K: a Claude Code session. Verifier: `agy`, model "Gemini Carbon (High)" (another model family), run
non-interactively in an isolated git worktree at commit `5c1041a`, read-only on the repository, capped at 40 minutes.
**Verdict of the verifier: `accept_with_notes`.** No tier is set or promoted by either model.

This file is written by the producer. The verifier's own text is `V2_agy/REPORT.md`, with the brief it was given
(`V2_agy/BRIEF.md`), its scripts and its raw outputs. One edit was made to those files: machine paths are replaced
by the variables `$OUT` (its output folder), `$REPO` (its worktree) and `$PY` (the Python with python-flint), so
its scripts need these set before they run.

## What the verifier did
1. Read `PROPOSITION.md` line by line: steps 1, 3, 4, 5 proved; step 2 and the corollary have gaps (below).
2. Recomputed both inequalities with its own exact integer code: periods 2..8 (510 words) and 2..12 (1365 words,
   25 935 cases), 0 violation, the same least values (0.0025476 x^4 at ABACBC, x = 19/20; x^4/6), equality exactly
   on the cubic, resp. hexagonal, words.
3. Tried to break the statement: nine direct three-dimensional sums (three values of alpha, three layer spacings)
   give E(ABC) < E(ABACBC) < E(ABAC) < E(AB) every time; without "consecutive layers differ" the second inequality
   fails at once and the first does not; one negative weight reverses the order.
4. Compared `RESULT.md` with the outputs line by line.
5. Re-ran `kcheck.py`: output identical byte for byte. One mutant of its own (x^k in place of x^(k^2)): caught.

## Findings, and what the producer did with each
| finding | severity (verifier) | producer's check | outcome |
|---|---|---|---|
| F1-2: step 2 does not justify that the infinite product g is positive and twice differentiable; the stated minimum of a factor forgets (1 - x^(2n)) | gap, easily closed | read; the fill uses partial products only | `PROPOSITION.md` completed at its end |
| F1-3: the corollary needs tau not in Lambda | wording / gap | read | completed |
| F1-4: "every positive mixture of Gaussians" needs the measure to be non-zero and the sums to converge, and the exchange of sum and integral to be justified | gap for the general statement; f_{a,u} not concerned | read | completed, with the hypothesis stated |
| F4-1: "both inequalities fail without the neighbour rule" is false for the first | error in `RESULT.md` | 363 words of period 2..6, exact: first sum never negative, second positive in 5137 cases, 323 equality-case failures | already corrected on `main` by pull request 10 (another session of the producer family, same day); same numbers |
| F4-2: two ">=" are printed before values rounded upwards (0.002548 for 0.0025476; 0.166667 for 1/6 + 2.6e-17) | wording | exact rationals | recorded in `RESULT.md`; `kcheck.py` and its outputs are not changed (registered run) |
| F4-3: "P6-10 holds in sign for all parameters" drops "at the ideal spacing"; "every alpha" drops "> 0" | wording | read against the preregistration, which has the qualifier | recorded in `RESULT.md` |
| F5-1: K1a and K1b test "no violation" but not the registered values of the least sums; K3 to K5 see only differences of energies | note | not re-run by the producer | recorded in `RESULT.md` as a limit of the checks |
| F1-1: the letter i is used for an index and for sqrt(-1) in one formula | note | read | noted in `PROPOSITION.md` |

A remark of the verifier that is more than a correction: the first inequality (cubic lowest) does not need
"consecutive layers differ" at all, only the three-letter alphabet; with four letters it fails (ABCD, x = 1/2).
Its proof is in `V2_agy/REPORT.md`, step 3(b); the producer checked the numbers of that step for periods 2..6 only.

## Not covered
The two articles cited (Betermin-Petrache, Coulangeon-Schurmann) were not read (no network). `kcheck.py --all` was
not re-run by the verifier. `p6lib.py` was read, not recomputed. Everything the producer wrote after this reading
(the complements of `PROPOSITION.md`) has not been read by another family.
