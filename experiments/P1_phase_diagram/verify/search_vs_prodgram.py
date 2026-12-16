"""Companion to indep_float.py search: same-x comparison. For each hard point, own energy of the producer's best Gram
(at the JSON-rounded x) vs the own multistart minimum printed in float_search.txt. Removes the x-rounding effect."""
import re
import sys

import numpy as np

sys.path.insert(0, ".")
import indep_float as m  # noqa: E402

own = {}
for line in open("../scratch/verify/float_search.txt"):
    g = re.match(r"\s+a=(\d+) x=([+-][\d.]+) y=([+-][\d.]+): producer (\w+).*E_mine/V_prod - 1 = ([+-][\d.e+-]+)", line)
    if g:
        own[(int(g[1]), round(float(g[2]), 8), round(float(g[3]), 2))] = float(g[5])
worst_lo = worst_hi = 0.0
n = 0
for a in (3, 6, 10, 11, 16, 24, 40):
    for r in m.hard_points(f"../scratch/verify/grid_a{a}.jsonl"):
        k = (a, round(r["x"], 8), round(r["y"], 2))
        Ep = m.energy(np.array(r["gram"]).reshape(3, 3), a, r["x"], r["y"])
        Emine = r["V"] * (1 + own[k])
        d = Emine / Ep - 1
        worst_lo, worst_hi = min(worst_lo, d), max(worst_hi, d)
        n += 1
print(f"{n} points: own minimum / own energy of producer's best Gram - 1 in [{worst_lo:+.2e}, {worst_hi:+.2e}] "
      f"(negative = own search found lower; the printed ratio has 3 significant digits)")
