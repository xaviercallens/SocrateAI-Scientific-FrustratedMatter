# LOG — track D

- Before freezing: exact_root.py written and run (out/exact_root.txt). No run of the optimiser or checker on this function before the freeze.
- PREREG frozen (sha256 in PREREG.sha256).
- K1 PASS (out/k1_coeffs.txt). K2 PASS: rock salt reproduced by the same binary, 1.939923 (out/k2_nacl.txt).
- Harness bug found at the first run on this function: 9 of the 27 starts find no zero at the lower end 2.00 and return
  NaN; the sort of the results used a comparator that is not a total order with NaN and the program panicked
  (out/dh_1e4_first_attempt_sort_panic.err). Fixed in the sort only (NaN last); the optimiser itself is unchanged.
  The bug never showed on the lattice sums because every start succeeded there.
- D1 at N = 1e4: 2.379065 (18 starts, all at the same value). Exact 2.38228611. Gap 3.2e-3: **D1 MISSED** (predicted < 1e-3).
- D1 after refinement at N = 1e5 (600 sweeps): 2.3814423. Gap 8.4e-4: **MISSED** (predicted < 2e-4).
  The line "tail bound" printed by `refine` uses the lattice formula and means nothing here.
- D2: certificate obtained (one zero in |s - 2.3814423| < 0.002, margin 1.6e-3), real part > 2.379442. Frozen target:
  left edge >= 2.37978611. **D2 MISSED** by 3.4e-4. The certified bound lies below the exact frontier, as it must.
- D3 PASS: winding number 0 in the disc at exact + 0.01; least |F| over 8 starts at exact + 0.01: 8.54e-3.
- K3 PASS (tail control; mutant without tail refused). **K4 FAILS as a control**: the planted run with 8 samples did not
  fail, because here it is a valid certificate (arc term 8.8e-4 below the least sample 1.73e-3; L is 1.12 against 43.9
  for the simple cubic sum). Design error of mine: the number of samples of a planted run must be set from L.
  Post hoc, declared as such: with 4 samples the checker refuses (out/k4_posthoc_m4.txt).
- Sub-agent reading of Bombieri–Ghosh (Russian full text): definition of f(s, xi), chi(2) = i, tau_- and the arctan
  equation agree with this PREREG; published value 2.3822861089 for tau_-; right-most zero they report below height
  10 000: 2.37474435 + 1649.8708285 i. Not read by me.
