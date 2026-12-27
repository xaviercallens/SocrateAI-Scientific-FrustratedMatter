#!/usr/bin/env python3
"""Track H, round 2: read out2/, apply the frozen reading rule. Written with AI assistance. Usage: analyse2.py OUT1 OUT2"""
import sys, re, math, os
o1, o2 = sys.argv[1], sys.argv[2]
def parse(f):
    lv = []; fin = None; cap = None
    for l in open(f):
        m = re.match(r"level\s+(\d+) threshold ([0-9.e+-]+) log10 P = ([0-9.e+-]+)", l)
        if m: lv.append((float(m.group(2)), float(m.group(3))))
        m = re.match(r"FINAL sigma = ([0-9.]+) N = (\d+) level = (\d+) : log10 P\(\|F\| < ([0-9.e+-]+)\) = ([0-9.e+-]+) \(samples below: (\d+)\), E\[\|F'\|\^2 \| \|F\| < r\] = ([0-9.e+-]+), log10 rho = ([0-9.e+-]+)", l)
        if m: fin = dict(r=float(m.group(4)), lp=float(m.group(5)), e2=float(m.group(7)), lr=float(m.group(8)), levels=int(m.group(3)))
        if l.startswith("CAP") or l.startswith("STALL"): cap = l.strip()
    return lv, fin, cap
rows = {}; ok3 = {}
r1 = {}
for l in open(os.path.join(o1, "analysis.txt")):
    m = re.match(r"(\d\.\d\d) \| \d+ \|.*\| (-?[0-9.]+) \+- ([0-9.]+)$", l.strip())
    if m: r1[float(m.group(1))] = (float(m.group(2)), float(m.group(3)))
print("sigma | levels | log10 P(|F| < 0.002), 3 seeds | spread | local slope | log10 rho mean +- half-range | K3'")
for sg in (1.80, 1.85, 1.88, 1.90, 1.92):
    v = []
    for seed in (1, 2, 3):
        lv, fin, cap = parse(os.path.join(o2, f"dens_{sg:.2f}_seed{seed}.txt"))
        if fin is None: print(f"{sg:.2f} seed {seed}: no FINAL line: {cap}"); continue
        above = [x for x in lv if x[0] > fin["r"]]; sl = (above[-1][1] - fin["lp"]) / (math.log10(above[-1][0]) - math.log10(fin["r"]))
        v.append((fin, sl))
    if len(v) < 3: continue
    lps = [x[0]["lp"] for x in v]; lrs = [x[0]["lr"] for x in v]; sl = [x[1] for x in v]; spread = (max(lps) - min(lps)) / abs(sum(lps) / 3)
    ok3[sg] = all(1.7 <= s <= 2.3 for s in sl); rows[sg] = (sum(lrs) / 3, (max(lrs) - min(lrs)) / 2)
    print(f"{sg:.2f} | {v[0][0]['levels']} | {' '.join('%.3f' % x for x in lps)} | {spread:.3f}{'' if spread <= 0.10 else ' K5 FAIL'} | {' '.join('%.2f' % s for s in sl)} | {rows[sg][0]:.3f} +- {rows[sg][1]:.3f} | {'holds' if ok3[sg] else 'FAILS (one-sided only)'}")
if 1.80 in rows: print(f"K7: log10 rho at 1.80: round 2 {rows[1.80][0]:.3f}, round 1 {r1[1.80][0]:.3f} -> {'PASS' if abs(rows[1.80][0] - r1[1.80][0]) <= 0.15 else 'FAIL'}")
G = sorted(set(list(r1) + list(rows))); val = {s: (rows[s] if s in rows and s >= 1.80 else r1[s]) for s in G}
def integ(a, sh=0.0):
    allp = [(s, val[s][0] + sh * val[s][1]) for s in G]; pts = [q for q in allp if q[0] >= a - 1e-9]; tot = 0.0
    for (s1, l1), (s2, l2) in zip(pts, pts[1:]):
        k = (l2 - l1) * math.log(10) / (s2 - s1); tot += 10 ** l1 * (math.exp(k * (s2 - s1)) - 1) / k
    (s1, l1), (s2, l2) = allp[-2], allp[-1]; k = (l2 - l1) * math.log(10) / (s2 - s1); return tot + 10 ** l2 * (math.exp(k * 0.01) - 1) / k
print(f"total over [1.55, 1.93] with round-2 values above 1.80: {integ(1.55):.5f} (F35: 0.05141)")
for a in (1.75, 1.80, 1.85, 1.88, 1.90, 1.92):
    side = "" if all(ok3.get(s, True) for s in G if s >= a) else "  [one-sided: at least]"
    print(f"sigma_0 = {a:.2f}: R = {integ(a):.3e} per unit height, log10 H = {-math.log10(integ(a)):.2f} (range {-math.log10(integ(a, 1)):.2f} to {-math.log10(integ(a, -1)):.2f}){side}")
print(f"R2-a: K3' holds at 1.85: {ok3.get(1.85)}, at 1.88: {ok3.get(1.88)}, fails at 1.92: {not ok3.get(1.92, True)}")
h = -math.log10(integ(1.90)); print(f"R2-b: log10 H(1.90) = {h:.2f}; K3' at 1.90: {ok3.get(1.90)} -> {'HELD' if ((10 <= h <= 16) if ok3.get(1.90) else h > 10) else 'MISSED'}")
h = -math.log10(integ(1.85)); print(f"R2-c: log10 H(1.85) = {h:.2f} (4.4 to 6 predicted) -> {'HELD' if 4.4 <= h <= 6 else 'MISSED'}")
