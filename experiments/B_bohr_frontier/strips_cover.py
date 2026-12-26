#!/usr/bin/env python3
"""Track B, B3: read the strip logs and check that certified strips cover [LOW, TOP] without a gap (exact decimals).
Version 2 (after the cross-family review): a strip counts only if it is marked CERTIFIED, has 0 undecided boxes, a positive
least lower bound and full coverage of the torus (the printed fraction 1.000000000000; the sum of box volumes is a sum of
powers of two with at most 36 bits, exact in f64, and the smallest box is 1.2e-10, so 12 decimals decide; newer lines also
carry exact integer volume units, which are then required to match). Exit 1 if [LOW, TOP] is not covered.
Written with AI assistance. Usage: strips_cover.py LOW TOP LOG [LOG ...]"""
import sys, re
from fractions import Fraction as Q
low, top = Q(sys.argv[1]), Q(sys.argv[2]); iv = []; seen = 0
for f in sys.argv[3:]:
    for l in open(f):
        m = re.match(r"strip \[([0-9.]+), ([0-9.]+)\] N = (\d+) K0 = (\d+): leaves (\d+), covered fraction of the torus ([0-9.]+), undecided (\d+), least lower bound ([0-9.e+-]+), slack [^,]*?= [0-9.]+(?:, exact volume units (\d+)/(\d+))? -> (.+)$", l.strip())
        if not m: continue
        seen += 1
        ok = m.group(11) == "CERTIFIED" and m.group(7) == "0" and m.group(6) == "1.000000000000" and float(m.group(8)) > 0 and (m.group(9) is None or m.group(9) == m.group(10))
        if ok: iv.append((Q(m.group(1)), Q(m.group(2)), int(m.group(5)), float(m.group(8))))
cur = top; used = []
while cur > low:
    c = [t for t in iv if t[0] < cur <= t[1]]
    if not c: break
    b = min(c, key=lambda t: t[0]); used.append(b); cur = b[0]
print(f"result lines read: {seen}; accepted as certified: {len(iv)}; chain from {float(top)} down to {float(cur):.6f} uses {len(used)} strips, {sum(t[2] for t in used)} boxes, least lower bound {min([t[3] for t in used], default=float('nan')):.3e}")
if cur <= low: print(f"COVERED: [{float(low):.6f}, {float(top)}]")
else: print(f"NOT COVERED: gap below {float(cur):.6f} (asked down to {float(low):.6f})"); sys.exit(1)
