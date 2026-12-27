#!/usr/bin/env python3
"""Verifier Mutant C-M2 of rouche_lattice.py:
Mutates line 82 from `arcerr = L * rr * arb.pi() / M` to `arcerr = L * rr * arb.pi() / (M * M)` (1/M^2 scaling bug).
Tests whether built-in controls (ok_c, okt) or the planted M=8 control catch this arc-bound error.
"""
import sys

with open("experiments/C_cubic_frontier/rouche_lattice.py", "r", encoding="utf-8") as fh:
    src = fh.read()

target = "arcerr = L * rr * arb.pi() / M"
replacement = "arcerr = L * rr * arb.pi() / (M * M)  # MUTANT C-M2: wrong 1/M^2 scaling"
assert target in src, "target line not found"
mut_src = src.replace(target, replacement, 1)

exec(compile(mut_src, "mutant_c_m2_arc_m2.py", "exec"), {"__name__": "__main__"})
