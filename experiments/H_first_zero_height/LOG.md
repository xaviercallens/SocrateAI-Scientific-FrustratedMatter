# LOG — track H

- Before freezing: the mode `dens` was written and tried once on the three-prime toy (sigma = 0.6, output not kept as a result). No run on the rock-salt sum before the freeze.
- Existing work found before freezing: our own round F35 (total Jessen density 0.0514). Used as control H1.
- PREREG frozen (sha256 in PREREG.sha256).
- K1 (planted toy, exact quadrature): PASS at sigma = 0.75 and 0.78 (out/k1_planted.txt), gaps at most 0.07 on log10 P.
- **Design error of mine, found during the first pass (negative control at sigma = 2.00, stopped by hand at level 24).**
  The step size of the Metropolis moves was tuned on the acceptance rate averaged over all primes. With 1229 primes, most
  of which hardly change F, that average stays near 0.96 whatever happens to the primes 2, 3, 5, 7: the common scale grew
  to 1.6e7 and the small primes received uniform proposals that are almost never accepted. The chains therefore did not
  mix in the directions that matter. K1 could not see it (three primes of comparable weight). Outputs of that pass are
  kept in out/first_pass_design_error/ and are not results (this includes the two timing trials at sigma = 1.60).
  Correction: one step size per prime, adapted on that prime's own acceptance rate. Also: the stall test of the negative
  control (0.1 % per level) was too strict to trigger quickly; a level cap is added for sigma = 2.00 only as a run-time
  limit, and the outcome is read from the thresholds.
- K1 re-run with the corrected sampler: PASS, gaps at most 0.10 (out/k1_planted_v2.txt). My first re-run piped the output
  through a 110-character cut before saving it and lost the numbers; redone without the cut.
- Round 1 run (run_grid.sh, 35 minutes). Analysis script: one bug at its first run (integral from the last grid point
  returned 0; output kept as out/analysis_first_attempt_script_bug.txt), fixed, no number changed above that line.
- Round 1 outcome (out/analysis.txt): H1 HELD (0.0484 against 0.0514), H2 HELD (one zero of real part above 1.75 every
  213 units of height), K2, K4, K5, K6 PASS. **K3 FAILS at 1.85, 1.88, 1.90, 1.92** (slopes 2.6, 4.2, 6.9, 15.7 instead
  of 2): the radius r = 0.02 x mean|F| (about 0.12) is not small enough there, P(|F| < r) still falls faster than r^2.
  By the frozen rule: NO VERDICT for H3 at 1.90 and for H4; the script's word "MISSED" for H3 is not the verdict.
  Since the slope exceeds 2, P/(pi r^2) overestimates the density at 0: the heights printed for 1.85 to 1.92 are lower
  estimates of the true scale. H3 at 1.80 (slope 2.1 to 2.2, inside the tolerance): 10^3.06, HELD.
  Design error of mine: the radius should have been tied to the distance to the frontier. Correction = a new
  preregistered round (prereg/H_first_zero_height_round2.md), not a re-run under the old text.
- Round 2 run (run_round2.sh, 15 minutes). Outcome in out2/analysis.txt: R2-a, R2-b, R2-c HELD; K7 PASS; K3' fails at 1.92
  only (one seed at 2.33). My round-1 guess for 1.90 (above 10^12) would be missed with the valid value 10^11.30; its
  frozen status stays "no verdict".
