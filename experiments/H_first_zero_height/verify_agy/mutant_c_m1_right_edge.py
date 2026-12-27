#!/usr/bin/env python3
"""Verifier Mutant C-M1 of rouche_lattice.py:
Mutates line 52 from `sl = sigma0 - rr` (left edge of disc) to `sl = sigma0 + rr` (right edge of disc).
Tests whether built-in controls (ok_c, okt) or the planted M=8 control catch this sign error.
"""
import sys, os

with open("experiments/C_cubic_frontier/rouche_lattice.py", "r", encoding="utf-8") as fh:
    src = fh.read()

target = "sl = sigma0 - rr                                   # left edge of the disc"
replacement = "sl = sigma0 + rr                                   # MUTANT C-M1: right edge instead of left edge"
assert target in src, "target line not found"
mut_src = src.replace(target, replacement, 1)

exec(compile(mut_src, "mutant_c_m1_right_edge.py", "exec"), {"__name__": "__main__"})
