# Track B — the right-most zeros of the rock-salt sum: result (26 Dec 2026)

All tiers are **proposed**; none is set. Producer: Claude (Anthropic). A second model family reviewed the interim commit
`825b6ff` (report and my reading of it: `verify_agy/`); it confirmed the two bounds as they stood then and found three
weaknesses in my controls, corrected since. What it did not cover is listed there. Preregistration: `../../prereg/B_bohr_frontier.md` (sha256 in
`PREREG.sha256`). Errors and deviations: `LOG.md`.

Z(s) = sum_n (-1)^n r_3(n) n^(-s). sigma* = supremum of the real parts of its zeros. Before this track:
1.7521 <= sigma* <= 2.24 (article 1), and a conjecture from track M that sigma* is near 1.95.

## What is claimed now
**1.9369 < sigma* <= 1.966875.** (Reviewed by the second family: 1.9369 and 1.97625. The strips below 1.97625 are mine only.)

| Id | Frozen prediction | Measured | Outcome | Tier proposed |
|---|---|---|---|---|
| B1 | float optimum of the Bohr torus function at N = 1e6 in [1.92 ; 1.98]; "supported" if within 0.01 of 1.948 | 1.93986 (N = 1e4, 64 starts, spread 7e-4), 1.94141 (1e5), **1.94194 (1e6)**, 1.94216 (1e7) | **held**; counted as supporting the conjecture by the frozen rule (distance 0.006) | X |
| B2 | a zero of a Bohr-equivalent series certified with left edge of the disc >= 1.90 | discs centred 1.9419, radius 0.005: exactly one zero, **real part > 1.9369** | **held** | B (pure Arb) |
| B3 | grouped bound certifies Re s >= 2.10 | certified on [1.966875, 2.30], 20 strips, 4 296 098 boxes (15 at N = 1e5 down to 1.97625, reviewed; 5 at N = 1e6, K0 = 20000, not reviewed; the next strip fails at width 0.0003 and the run stops there) | **held, with room** | B* (f64 with a stated rounding allowance; constants from Arb) |

At N = 1e7 my first bracket [1.944, 1.956] returned no value (the optimum of this basin is below 1.944); a second run
with the bracket [1.940, 1.946] gives 1.9421563 (`out/refine_1e7_second_bracket.txt`; phases not committed, 664 579 primes).
The frozen text of B1 asked for 200 starts at N = 1e6; I replaced this, before knowing the number, by 64 starts at N = 1e4 and
a warm-start refinement (LOG.md). So the N = 1e6 value explores one basin.

## How each bound is obtained
- **Lower bound (B2).** Take the phases chi(p) found by the float search (78 498 primes, `out/ref_1e6_best_phases.txt`; chi = 1 on
  all other primes). `rouche_check.py` proves in ball arithmetic that Z_chi(s) = sum c_n chi(n) n^(-s) has exactly one zero in
  |s - 1.9419| < 0.005: 256 samples of the sum truncated at N = 1e6, a Lipschitz bound on the arcs, a rigorous tail
  (0.0362), winding number 1, margin 9.5e-3. By Bohr's equivalence theorem (Apostol, ch. 8) Z and Z_chi take the same values
  in every open half-plane right of 3/2; so Z has zeros with real part > 1.9369. These zeros of Z are not located: the
  theorem gives their existence, at heights where p^(-it) is close to chi(p) for many primes at once.
  Earlier discs: N = 1e5, radius 0.03 (1.9114) and 0.015 (1.9264); N = 1e6, radius 0.008 (1.9339).
- **Upper bound (B3).** Write n = k m with m of the form 2^a 3^b 5^c and k coprime to 30. For every chi and every sigma,
  |Z_chi(sigma)| >= |A(theta)| - sum_{k>1} |B_k(theta)| - (terms left ungrouped) - tail, where theta are the phases of 2, 3, 5
  and B_k collects the terms with the same k. Article 1 bounded every term outside the smooth part by its absolute value;
  grouping by k keeps the interference inside each group. A branch and bound over theta in the 3-torus proves positivity
  strip by strip (`g3_prepare.py` computes the constants in Arb, `bohr g3cert` does the boxes in f64 with a rounding
  allowance delta written in the file; `strips_cover.py` checks that the strips chain from 2.30 down without a gap).
  Above 2.30 the first shell dominates (article 1: 2.29).
  Float scan of the same bound: margin +0.27 at 2.00, +0.07 at 1.98, -0.04 at 1.97 (N = 1e5, K0 = 2000); at N = 1e6 and
  sigma = 1.968: -0.06 with K0 = 2000, +0.04 with K0 = 20000. So with three branched primes the bound can reach about
  1.965 at a high cost (one strip of width 0.005 took 28 minutes). Branching more primes helps: at sigma = 1.98 the float
  margin goes from +0.07 (2, 3, 5) to +0.10 (adding 11) and +0.18 (2, 3, 5, 7, 11, 13) (`out/gs_float.txt`, exploratory,
  local searches only); a certificate in six dimensions was not attempted.

## Controls
K1 (coefficients against brute force), K2 (evaluator at the certified zero of article 1), K3 (optimiser on a toy series with
a known answer), K4 (no zero found at 2.30): pass in the final dry run; **K3 failed twice before** (design error of my first
optimiser, see LOG.md; outputs kept). K5: a disc shifted by 0.1 has winding number 0; the mutant without tail is caught; the
float value at the centre agrees with Arb. K6: assembly identity and its mutant, grouped bound >= plain bound on 1000 random
points, Arb re-evaluation of 60 sampled boxes: pass. The coefficient table used by the certificates is checked inside
`rouche_check.py` by two exact lattice-point moments.
After the review (version 2): `run_b2_controls.sh` (tail formula tested against the partial sum plus a lower bound of the
rest; a run with 8 samples must be refused) and `run_b3_controls.sh` (a strip planted across the certified zero must be
refused; the reviewer's one-child mutant is rebuilt and refused; `strips_cover.py` must refuse partial coverage and gaps):
all pass (`out/b2_controls.txt`, `out/b3_controls.txt`). The N = 1e6 disc was re-run with version 2
(`out/rouche_v2_1e6_r0.005.txt`). One control of mine failed on the correct formula at its first writing (kept).

## What this says about the conjecture
The certified half-plane of article 1 (2.24) was indeed not sharp, and the frontier is not at the right-most zero known at
low height (1.752): both are now proved, within the tiers above. sigma* lies in an interval of width 0.030 (1.9369 to 1.9669) that contains
1.948, the slope of track M. The float optimum (1.9419 at N = 1e6, 1.9422 at N = 1e7; increments 1.6e-3, 5e-4, 2e-4 per decade, so a limit near
1.942) is 0.006 below the Möbius slope at N = 1e7. I cannot say which is closer to sigma*: the optimiser may sit in a
non-global basin, and a local slope is not a limit. Both are inside the certified interval.

## What is not shown
- The value of sigma*. The interval is not closed.
- An explicit zero of Z itself with real part above 1.752: only its existence.
- Anything for CsCl or zinc blende.
- The B3 boxes are checked in f64 with an allowance, not in ball arithmetic box by box (60 boxes were re-checked in Arb).
- The literature check found no earlier determination of sigma* for this sum (LOG.md), within what could be opened;
  Bombieri–Mueller and Bombieri–Ghosh were not read in full. The method is classical; no novelty of method is claimed.
- No link with the Riemann hypothesis is made or implied: these are zeros in the half-plane of absolute convergence of a
  series without Euler product, where such zeros are expected (Bohr, Davenport–Heilbronn, Cassels).

## Reproduce
```sh
cd rust && cargo build --release
./target/release/bohr k1; ./target/release/bohr k2; ./target/release/bohr k3; ./target/release/bohr k4 100000
./target/release/bohr opt 10000 4 2 ../out/opt_1e4                    # 8 min on two cores
sh ../run_refine.sh                                                  # N = 1e5, 1e6 (about 25 min), then 1e7 (hours)
./target/release/bohr coeffs 1000000 ../scratch/coeffs_1e6.txt
python3 -I ../rouche_check.py ../scratch/coeffs_1e6.txt ../out/ref_1e6_best_phases.txt 1000000 1.9419 0 0.005 256   # python-flint, 25 min
python3 -I ../run_strips.py ../out/coeffs_1e5.txt 100000 2000 2.30 0.0005 ../out/strips_new.txt                   # python-flint + Rust
python3 -I ../strips_cover.py 1.966875 2.30 ../out/strips_1e5.txt ../out/strips_1e6.txt
sh ../run_b2_controls.sh; sh ../run_b3_controls.sh
```

## Verification
Done by a second model family on commit `825b6ff`: see `verify_agy/REPORT.md` and `verify_agy/README.md`. Not covered: this
file, version 2 of the controls, the N = 1e6 strip, the N = 1e6 circle (re-run by me only). Asked of the owner: to read
the two short arguments (Rouché + Bohr's theorem; the grouped inequality) and to decide the tiers. No tier is set by me.

Written with AI assistance (Claude, Anthropic).
