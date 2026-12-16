# P6_physical_implications log

Not preregistered (see RESULT.md). Entries before the verification are reconstructed from git history, not from a log kept at the time.

| when | who | what |
|---|---|---|
| 2026-12-17 | writing session | section written, tools/bct_diffraction.py and tools/energy_scale.py (commit 29dbfa7) |
| 2026-12-17 | referee session | floating-point recomputation, paper/referee_check_2026-12-17.py; hcp and outer transitions added (commit 8249ea3) |
| 2026-12-17 | verifier session | this directory: own Arb code, planted faults, three last digits of the article corrected |

Errors and changes made by the verifier:
- First run: all rings of Table 2 failed. The error was in the verifier's code: in python-flint, `x ** 2` returns nan for a ball
  that contains 0. Replaced by `x * x`, with an assertion that the squared norm is finite and positive. That output was not kept.
- Second run (verify/out_before_fix.txt, article of commit 8249ea3): 3 failures, all real last-digit errors of the article (VERIFY.md section 3).
- After correcting the article, one check of the verifier was wrong in design: it asked boundaries.csv, whose edges have a step of about 1e-5 in
  log10(rho/rho*), to round to the printed four decimals. It now asks that the csv agrees with the recomputed edge within 1e-5, and the
  printed window is tested against the recomputed edge. The expected ratio-6 value at 0.9 rho* was changed to the corrected 1.6e-9,
  and a check of c/a inside the strip was added.
- Final runs: verify/out_control.txt, verify/out_faults.txt.
