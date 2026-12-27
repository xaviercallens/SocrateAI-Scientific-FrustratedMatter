# Track K — log

| date | what | note |
|---|---|---|
| 2026-12-27 | dry run of one item before freezing | theta of AB = th_hcp at t = 1; word counts for periods 2..6. Recorded in the preregistration. |
| 2026-12-27 | preregistration committed (a59b8d6) | hash in PREREG.sha256 |
| 2026-12-27 | `kcheck.py` | 18 PASS, 0 FAIL, 14 s. Output `k_output.txt`, stderr `k_err.txt` (empty). |
| 2026-12-27 | `kcheck.py --all` | positive control passes, five planted faults caught, 74 s. Output `k_faults_output.txt`. |

Errors: none in the registered runs. Before freezing, the first draft of K1 used rational numbers with denominators
20^3600 for every case; it was rewritten with integers on a common denominator before any run (speed, not result).
Environment: python-flint 0.9.0 (Arb), Python 3, `taskset -c 2,3 nice -n 10`.
