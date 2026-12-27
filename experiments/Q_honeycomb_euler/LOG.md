# LOG — track Q

- PREREG frozen and pushed before any run (commit `ccfd1ef`; sha256 in `PREREG.sha256`). The verifier's uncertified values
  were known before freezing (PREREG section 0).
- Every heavy command (the script, pytest, every Lean compile) ran in a scope capped at 6 GB and 300 tasks, on cores 1, 6, 7, at nice 15: the session's instruction on a
  shared machine, in place of the repo default `taskset -c 2,3 nice -n 10` (AGENTS.md rule 8). CPU only.
- Before any run, on reading: one line of the mpmath cross-check called a function mpmath does not have (`mp.fraction`);
  replaced by a plain division.
- Dry run (`--nmax-exact 2000 --skip-mpmath`): every prediction and control passed. Not kept as an output; the code was not
  changed between the dry run and the full run.
- Full run (`python3 honeycomb_euler_check.py --json out/honeycomb_euler_check.json`, 6.2 s): ALL PASS
  (`out/honeycomb_euler_check.txt`, `out/honeycomb_euler_check.json`, timing in `out/time.txt`). python-flint 0.9.0,
  320 bits, shells n <= 80 and m <= 190.
- Observation, not a failure: the radii at s = 1, 2, 3 (about 1e-72) are larger than at s = 3/2, 5/2 (about 1e-88 to 1e-90).
  The tails are below 1e-100 in every case; the radius comes from Arb's incomplete gamma at the integer orders 0, -1, -2.
  All radii are below the frozen bound 1e-60.
- K4: the tail bound is about 27 times the actual truncation error at n <= 8, m <= 20 (3.1e-11 against 1.1e-12 at s = 2):
  rigorous and not grossly loose.
- K7 (mpmath, the verifier's method re-typed): differences 2.2e-48 to 3.1e-48 from the Arb midpoints, consistent with
  50-digit floating point; not a certificate.
- Tests: `python3 -m pytest tests/ -q`: 13 passed (4 existing, 9 new). CI now installs python-flint and mpmath and runs the
  check with `--nmax-exact 20000`.

## Lean (L1, L2, K8)
- First attempt used `Finset.Icc` on the integers; with these imports its order instance comes from a noncomputable
  instance and the definitions would not compile. Replaced by a computable box (`Finset.range` mapped by i -> i - n).
- Two small proof errors at the first compile (an unfolding of the embedding, and an existential witness left to
  unification); fixed; then three `<;>` chains rewritten to clear a linter warning. Statements unchanged.
- Bounded range: the first full compile with 1 <= n <= 60 was killed by the 6 GB memory cap (exit 137, after 3.6 min,
  78 s of CPU). An earlier test of the bounded check alone at 60 (2 min, 75 s of CPU) had its output piped, so its exit
  status was not read; its CPU time is close to that of the killed run, while the work grows like n^3 (31 s of CPU at 30),
  so it was probably killed as well. Range lowered to 1 <= n <= 30: 34 s, max RSS 5.9 GB, of which about 3.3 GB is
  loading Mathlib (measured with the range set to 4: 6 s, 3.3 GB). Python covers n <= 1e5 exactly.
- Final compile (`out/lean_check.txt`): exit 0, no error, no warning; `#print axioms` gives propext, Classical.choice,
  Quot.sound for all six theorems. Compiled with `lean` and LEAN_PATH pointing at an existing build of the same Mathlib
  revision (v4.34.0-rc2, rev 85e3a25); `lake` was not run on this directory: copying that build into a scratch Lake project for a `lake` test was refused by
  the session's permission check, so the committed lakefile and manifest are untested.
- Gates (lean-proof-gate): G1 compile exit 0. G2 `sorry_grep.py` exit 0. G3 from `#print axioms` (the standard three).
  Negative controls: an appended `theorem ... : (0 : Nat) = 1 := by sorry` compiles with exit 0 and a warning, makes
  G2 exit 1, and shows `sorryAx` in `#print axioms`; the statement of `coset_identity` mutated (- r n into + r n) is
  refused (exit 1, omega fails). G4 (statement lock): not available in this repository, not run. G5: producer = verifier
  for the Lean file; not checked by anyone else.
- K8 holds: `mutant_refused` proves that the 3^(-s) coefficients fail for some n <= 3 (they fail at n = 3).

## After review (same day)
- Q3 as frozen says the ball at s = 1 "contains" -pi log 3 / sqrt 3; the script tests only that the two balls overlap. The test
  `test_value_at_one_pole_cancels` now asserts containment; it passes (13 passed). Script and outputs unchanged.
- Wording corrected in this LOG (the n <= 60 test, the memory figure), in `lean/README.md` and in RESULT.md (digits shown).
