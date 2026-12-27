# LOG — track B

- 2026-12-26 00:45 PREREG frozen (sha256 in PREREG.sha256), before any code was run.
- Prior-art check (web, by a sub-agent; what it could open): NOT FOUND for sigma*, a zero-free half-plane or zeros right of 3/2 for
  this sum, b_3(2s) or a rational 3-dimensional Epstein zeta. Södergren–Strömbergsson (arXiv:1305.1333, full text) define the same
  supremum, solve it for almost every lattice (where the lengths are independent) and state that for rational lattices "the computation
  of sigma_L is in general not an easy task"; they credit Bombieri–Mueller for some rational binary lattices. Closest method:
  Platt–Trudgian (arXiv:1507.01340), interval bisection over sigma and prime phases for partial sums of zeta. Bombieri–Mueller and
  Bombieri–Ghosh full texts not opened. Bohr's theorem: Apostol ch. 8 (theorem number 8.15 or 8.16 to be checked on the book).
- Dry run of the controls, first optimiser: K1, K2, K4 pass, **K3 FAILS** (optimiser returns no zero on the toy series).
  Cause: design error of mine. Exact one-coordinate minimisation puts every term on one line; such collinear configurations are
  stationary and the descent stops there with |F| > 0. Output kept: out/dryrun_controls_round1_failed.txt. No rock-salt run had
  been made. Fix: an exact two-prime move (triangle solve on two primes above sqrt(N)) after each sweep. The frozen
  predictions are untouched; the optimiser is a search tool, and whatever it finds is checked by the certificate of B2.
- Second dry run: K1–K4 pass (out/dryrun_controls.txt), after a second fix of the two-prime move (the pair may use any
  prime that enters to the first power only; the first fix restricted it to primes above sqrt(N) and K3 still failed).
- Search at N = 1e4, 64 starts: every start reaches sigma_opt between 1.93913 and 1.93986 (out/opt_1e4.txt). 8 minutes on two cores.
- **Deviation from the frozen text, declared before the N = 1e6 number is known.** B1 asks for at least 200 starts at N = 1e6.
  At the measured speed that is several days. Replaced by: the 64 starts at N = 1e4 (they all agree to 7e-4), then a warm-start
  refinement of the best phases at N = 1e5, 1e6, 1e7 with bisection in a bracket (run_refine.sh). So the N = 1e6 value comes from
  one basin, not from 200 starts. The frozen windows and verdict rules of B1 are unchanged.
- Note: the clock times first typed in front of the entries above were wrong (my estimate of the time, not the machine's);
  they are removed. The order is right; the commit times are the reference.
- Refinement (warm start): sigma_opt = 1.9414062 at N = 1e5, 1.9419375 at N = 1e6 (out/refine.txt). N = 1e7 still running.
- B2: `rouche_check.py` written in pure Arb (tier B proposed) instead of f64 with error bounds: deviation in the direction of
  more rigour; control K5(c) becomes a comparison of the Rust float value with the Arb value at the centre. Certified discs:
  N = 1e5: radius 0.03 (left edge 1.9114), radius 0.015 (1.9264); N = 1e6: radius 0.008 (1.9339). K5(a): the disc shifted by 0.1
  has winding number 0; K5(b): the mutant without tail fails the tail control.
- B3: float scan of the grouped bound (out/g3_float.txt): margin +0.27 at 2.00, +0.07 at 1.98, -0.04 at 1.97 (N = 1e5, K0 = 2000).
  Certificate `g3_prepare.py` (Arb) + `bohr g3cert` (f64 branch and bound with a rounding allowance).
  **Error of mine in the first driver:** a failing strip did not stop at its first undecided box and went on exploring; I
  stopped the job by hand after 9 minutes (log kept: out/strips_1e5_first_pass_interrupted.txt), made the routine stop at the
  first undecided box, and restarted from 2.02. Strips certified before the interruption are complete runs and are kept.
  N = 1e5, K0 = 2000: covered [1.97625, 2.30]. Controls K6 pass (out/g3_controls.txt).
- B2, N = 1e6, radius 0.005, 256 samples: certified, left edge 1.9369 (out/rouche_1e6_r0.005.txt).
- B3, N = 1e6, K0 = 20000 started from 1.97625 downwards (out/strips_1e6.txt); the first three widths fail, the fourth is running.
- Cross-family review of commit 825b6ff received and read in full (verify_agy/). Three weaknesses of my controls confirmed by
  my own runs and corrected (version 2 of rouche_check.py, g3cert with exact volume, strips_cover.py, two control scripts).
  First writing of the new tail control used N/100 as well and FAILED on the correct formula (bound 11 % loose there);
  output kept (out/b2_controls_first_attempt_failed.txt); N/100 removed, tolerance not changed.
- The Rust binary was rebuilt twice while the N = 1e6 strip driver was running (new `gs` mode; exact volume in `g3cert`);
  the strip [1.97125, 1.97625] was certified by the earlier binary and prints full coverage.
- B1 at N = 1e7: no value from the bracket [1.944, 1.956] (my bracket assumed a larger increase); second bracket running.
- B3 at N = 1e6: [1.97125, 1.97625] certified (420 408 boxes); the next strip failed at width 0.005; narrower widths running.
- B3 at N = 1e6: [1.96875, 1.97125] certified (483 426 boxes; coverage printed 1.000000000000); [1.96625, 1.96875] not certified at width 0.0025; narrower widths running.
- Correction of my own text: the line above first said "480 512 boxes, exact volume full", and the commit message of 50cf70a
  says "exact volume full". Both were written from memory and are wrong: the strip has 483 426 boxes and was run by the
  binary built before the exact-volume counter existed; what it prints is the coverage fraction 1.000000000000 (an exact
  sum of powers of two, see strips_cover.py). The count in RESULT.md is now the one printed by strips_cover.py.
- B3 at N = 1e6: strips [1.9675, 1.96875] and [1.967188, 1.9675] certified with the exact-volume binary, after failures at larger widths (all in out/strips_1e6.txt). The driver writes abscissae with 6 decimals, so 1.9671875 appears as 1.967188 in the strip file and in the claim (rounded up, the safe side). N = 1e7 refinement still running after 2 h.
- Final state of the night: B3 stops at 1.966875 (N = 1e6, K0 = 20000; next strip not certified at width 0.0003125). B1 at N = 1e7, second bracket: 1.9421563 (distance to 1.948: 0.0058; the frozen rule still reads 'supported'; the sequence 1.93986, 1.94141, 1.94194, 1.94216 points to about 1.942, said in RESULT.md).
