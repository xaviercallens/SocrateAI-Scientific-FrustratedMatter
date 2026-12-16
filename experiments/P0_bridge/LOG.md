# P0_bridge log
Prereg: ../../prereg/P0_bridge.md (commit 93a1395). Producer: Claude Code session. Cores 2,3, nice 19, ulimit -v 4 GB,
one process at a time. CPU budget 2 h, 12 iterations.

| it | date | what | command | result | CPU |
|---|---|---|---|---|---|
| dev | 2026-12-16 | arblat.py smoke tests (not iterations): FCC/BCC N, N*, kissing 12/8; theta_FCC(1/16)-1 = 63 (Poisson check) | scratchpad test | ok. Errors met and fixed: (1) `python -I` drops the script dir from sys.path -> explicit sys.path insert; (2) first tail target was absolute 2^-230, useless when W ~ e^-600 -> target made relative to the leading term e^{-pi t N}; (3) arb(0).union(T) gives a symmetric ball [-T, T] (valid but loose) -> replaced by mid = rad = T/2 | ~1 min |
| it01 | 2026-12-16 | dictionary in Arb, 3 BCT + 10 random lattices, identities (i) rho*, (ii) Poisson with L*, (iii) densities rho*/2, 2 rho* + lambda formula; 3 planted controls per lattice | `python -I it01_dictionary.py 1 10` | PASS: worst certified relative difference 6.8e-48; 0 identities failed; 39/39 controls certified nonzero. Output it01_output.txt | 9.5 min |
