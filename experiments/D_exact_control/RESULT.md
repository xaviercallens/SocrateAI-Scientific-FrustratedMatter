# Track D — exact control of the frontier method on the second Davenport–Heilbronn function (26 Dec 2026)

Producer: Claude (Anthropic), AI assistance declared. **Not reviewed by a second model family.** No tier is set here.
PREREG: `../../prereg/D_exact_control.md`. Numbers copied from `out/`.

## Outcome
| quantity | value | source |
|---|---|---|
| exact frontier (our derivation, primes to 3e5, remainder bounded) | between 2.3822861059505 and 2.3822861866557 | out/exact_root.txt |
| published value (Bombieri–Ghosh 2011, read by a sub-agent) | 2.3822861089 | LOG.md |
| float optimiser, N = 1e4, 27 starts | 2.379065 | out/dh_1e4.txt |
| float optimiser after refinement, N = 1e5 | 2.3814423 | out/dh_refine_1e5.txt |
| certified zero (Arb, Rouché), real part above | 2.379442 | out/rouche_dh_1e5_r0.002.txt |
| disc at exact + 0.01 | no zero (winding number 0) | out/d3_negative_disc.txt |

## Frozen predictions
D1 **missed** twice (gap 3.2e-3 at N = 1e4 against < 1e-3 predicted; 8.4e-4 at N = 1e5 against < 2e-4).
D2 **missed** by 3.4e-4 on the position of the left edge; the certificate itself is valid. D3 **held**.
Control K4 **failed as a control** (design error, LOG.md); K1, K2, K3 pass.

## What this control says about tracks B and C
1. **Nothing false was certified.** The certified bound 2.379442 lies below the exact frontier 2.38228611, and the disc
   placed 0.01 above it contains no zero. On a function whose answer is known, the chain optimiser + Rouché gives a
   correct lower bound.
2. **The float optimum is a lower estimate, not the frontier.** It stops 3.2e-3 short at N = 1e4 and 8.4e-4 short at
   N = 1e5. The truncation cannot explain this (tail 1.7e-7 at N = 1e5, slope of the least |F| in sigma about 0.85 from
   D3): the cause is in the optimiser (coordinate descent with a fixed number of sweeps and a threshold 1e-9; inference,
   not tested).
3. Consequence, stated as a reading and not as a result: the float values of track B (1.9399 to 1.9422 for rock salt)
   and of track C (1.8918 simple cubic) are **lower estimates** of the frontier, short by an unknown amount that was
   3e-3 to 8e-4 here. The increase of the rock-salt value with N (1.93986, 1.94141, 1.94194, 1.94216) may be partly
   this effect. The certified bracket of track B (1.9369 < sigma* <= 1.966875) is not affected.
4. The second Davenport–Heilbronn function has an exact frontier because the ratio of two Euler products is involved;
   lattice sums of class number above one have no such formula known to us, which is why brackets are needed there.

## Limits
One function, one optimum, t0 = 0. The exact value rests on my derivation and on a published value that I did not
read myself. The cause in point 2 is not tested (a run with ten times more sweeps would test it).

## Verification requested
A second model family: check the derivation of the exact equation; re-run `exact_root.py` and `rouche_dh.py`;
confirm that the optimiser stops short for the reason given, or find the real reason.
