# LOG — track Q

- PREREG frozen and pushed before any run (commit `ccfd1ef`; sha256 in `PREREG.sha256`). The verifier's uncertified values
  were known before freezing (PREREG section 0).
- Every command ran in a scope capped at 6 GB and 300 tasks, on cores 1, 6, 7, at nice 15: the session's instruction on a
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
