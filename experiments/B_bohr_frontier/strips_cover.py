#!/usr/bin/env python3
"""Track B, B3: read the strip logs and check that the certified strips cover [low, top] without a gap (exact decimals).
Written with AI assistance. Usage: strips_cover.py TOP LOG [LOG ...]"""
import sys, re
from fractions import Fraction as Q
top = Q(sys.argv[1]); iv = []
for f in sys.argv[2:]:
    for l in open(f):
        m = re.match(r"strip \[([0-9.]+), ([0-9.]+)\] N = (\d+) K0 = (\d+): leaves (\d+), .*undecided (\d+), least lower bound ([0-9.e+-]+), .*-> (\w+)", l)
        if m and m.group(8) == "CERTIFIED" and m.group(6) == "0": iv.append((Q(m.group(1)), Q(m.group(2)), int(m.group(5)), float(m.group(7)), m.group(3)))
iv.sort(key=lambda t: -t[1]); cur = top; used = []
while True:
    c = [t for t in iv if t[0] < cur <= t[1]]
    if not c: break
    b = min(c, key=lambda t: t[0]); used.append(b); cur = b[0]
print(f"certified strips read: {len(iv)}; chain from {float(top)} down to {float(cur):.6f} uses {len(used)} strips, {sum(t[2] for t in used)} leaves, least lower bound {min(t[3] for t in used):.3e}")
print(f"COVERED: [{float(cur):.6f}, {float(top)}]")
