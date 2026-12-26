# PREREG — V3: controls of the three Rouché checkers against the reviewer's two mutants

Frozen on 26 December 2026 before the new controls are run. Producer: Claude (Anthropic), AI assistance declared.
No tier is set by the producer. No certified statement changes in this round.

## Why
The cross-family review of track C produced two mutants: M1 (L and the tail evaluated at the right edge of the disc)
survived every control; M2 (arc term divided by M squared) survived the controls of the simple cubic run. Track D
showed that a planted run with a fixed number of samples (8) can be a valid certificate when L is small.

## Changes
1. In `rouche_check.py` (B), `rouche_lattice.py` (C), `rouche_dh.py` (D): an edge control inside the sampling loop;
   every sample must have real part >= the abscissa where L and the tail are evaluated, otherwise exit 1.
2. A driver `experiments/V3_checker_controls/v3_controls.py` which, for each checker and one baseline disc:
   (a) runs the baseline (must certify, exit 0) and reads L, T, least |Z_N|;
   (b) computes the planted number of samples M_f = max(2, floor(0.9 L r pi / (least - T))) and runs it: must exit 1;
   (c) builds M1 and M2 by text replacement and runs M1 on the baseline (must exit 1) and M2 with M_f samples
       (a mutant that certifies where the correct script refuses is counted as caught by the planted run).
Baselines: B rock salt N = 1e5, centre 1.9414, r = 0.015, M = 512; C simple cubic N = 1e5, centre 1.8918, r = 0.03,
M = 256; D control function N = 1e5, centre 2.3814423, r = 0.002, M = 64.

## Frozen predictions
- R1: the three baselines print the same L, T, least value, margin and winding number as the stored outputs.
- R2: the planted runs with M_f samples are refused for the three checkers.
- R3: M1 is refused by the edge control in the three checkers.
- R4: M2 certifies the three planted runs, i.e. the planted run separates it from the correct script in all three.
A failure of any of R1 to R4 is written as such; the control set is then declared incomplete for that checker.

## Limit stated in advance
The edge control is a one-line assertion: it catches the mutant M1 as written, not every way of evaluating L and the
tail at a wrong abscissa. A stronger control would recompute L and T independently.
