# P6_physical_implications result: numbers of the article section "Physical implications and tests"

**This study was NOT preregistered.** The numbers were computed while the section was written (commit 29dbfa7, revised in
8249ea3). There is no prereg/P6 file, and none is being back-dated. This is an exception to AGENTS rule 1.
This file was written on 2026-12-17 by the verifier session, after the fact, from the article and the producer's scripts. It lists the
claims as they stand after the corrections in VERIFY.md. Tiers are those of the article; none is promoted.

Setting: T = 0, v(r) = A1 exp(-r^2/s1^2) + A2 exp(-r^2/s2^2), a = s2/s1, rho* = (pi s1 s2)^(-3/2), u = (A2/A1) a^(3/2).
Energies are per particle. Lattices only, except hexagonal close packing (hcp).

| id | claim | tier | produced by |
|---|---|---|---|
| P6-1 | Table 2: first six powder rings of BCC, m.c.c., FCC (indices, multiplicities, relative and absolute positions) | X | tools/bct_diffraction.py |
| P6-2 | c/a = r/sqrt(2 - r^2), r = q110/q101, for BCT between BCC and FCC | C | by hand |
| P6-3 | Equal-density BCC/FCC mixture: rings 6.86, 7.05, 7.92, 9.97, none near 7.47 or 8.89 | X | from P6-1 |
| P6-4 | Illustration s1 = 10 nm, s2 = 160 nm: spacing 70.9 nm, 2.8e3 per cubic micrometre, q = 0.097, 0.105, 0.125 per nm; window 1.5% in density, 0.5% or 0.36 nm in spacing | X | by hand from P6-1, P6-5 |
| P6-5 | Table 3: A2/A1, spacings, density windows, w(mcc), gain w(BCC) - w(mcc), at a = 11, 16, 24, 40 | X | tools/energy_scale.py; windows from experiments/P1_phase_diagram/runs/boundaries.csv |
| P6-6 | Amplitude tolerance at rho*: factor about 1.8 (a = 16), about 2% (a = 11) | X | interpolation of boundaries.csv |
| P6-7 | Largest gain 4.0e-20 A1 near a = 11.0; smaller beyond the grid since gain < w(BCC), 2.2e-20 at 12.5 | X | tools/energy_scale.py; bound by hand |
| P6-8 | Gain = 5e-16 K for A1 = 1 eV; 4e-16 kB T for A1 = 1e4 kB T; an entropy difference of 1e-3 kB outweighs it above about 5e-13 K (A1 = 1 eV) | X; last one C (estimate) | by hand |
| P6-9 | BCC below FCC at 0.9 rho*, above at 1.1 rho*, a = 3, 6, 10; size 1.5e-5 (a = 3), 1.6e-9 and 1.5e-9 (a = 6) | X | tools/energy_scale.py |
| P6-10 | hcp lies above the lower of FCC and BCC at a = 3, 6 and 0.9, 1.1 rho*; by 4e-6 at a = 3, 1.1 rho* | X | paper/referee_check_2026-12-17.py |
| P6-11 | Re-entrant sequence FCC, BCC, (BCT), FCC, BCC; outer transitions near a^(-3/2) rho* and a^(3/2) rho* (a = 3, 16, Bain path) | X, heuristic | paper/referee_check_2026-12-17.py |
| P6-12 | Direct summation in double precision cannot resolve the gain at a = 11 | X | tools/energy_scale.py |

Not claimed: anything at T > 0, any real material, any statement about all configurations.
Verification: VERIFY.md. Log: LOG.md. PREREG link: none (see above).
