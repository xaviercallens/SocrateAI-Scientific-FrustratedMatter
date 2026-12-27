#!/usr/bin/env python3
"""Track H: read the outputs of run_grid.sh, apply the frozen controls and predictions, print the table.
Written with AI assistance. Usage: analyse.py OUTDIR. Every number printed here comes from the output files."""
import sys, re, glob, math, os
out = sys.argv[1]; G = [1.55, 1.60, 1.65, 1.70, 1.75, 1.80, 1.85, 1.88, 1.90, 1.92]; rows = {}; bad = []
def parse(f):
    lv = []; fin = None
    for l in open(f):
        m = re.match(r"level\s+(\d+) threshold ([0-9.e+-]+) log10 P = ([0-9.e+-]+)", l)
        if m: lv.append((float(m.group(2)), float(m.group(3))))
        m = re.match(r"FINAL sigma = ([0-9.]+) N = (\d+) level = (\d+) : log10 P\(\|F\| < ([0-9.e+-]+)\) = ([0-9.e+-]+) \(samples below: (\d+)\), E\[\|F'\|\^2 \| \|F\| < r\] = ([0-9.e+-]+), log10 rho = ([0-9.e+-]+)", l)
        if m: fin = dict(r=float(m.group(4)), lp=float(m.group(5)), nb=int(m.group(6)), e2=float(m.group(7)), lr=float(m.group(8)), levels=int(m.group(3)))
    return lv, fin
print("sigma | levels | log10 P (3 seeds) | spread | slope K3 | log10 rho mean +- half-range")
for sg in G:
    v = []
    for seed in (1, 2, 3):
        f = os.path.join(out, f"dens_{sg:.2f}_seed{seed}.txt")
        if not os.path.exists(f): continue
        lv, fin = parse(f)
        if fin is None: bad.append(f"{sg}: seed {seed} has no FINAL line"); continue
        slope = float("nan")
        if len(lv) >= 1 and fin["r"] < lv[-1][0]: slope = (lv[-1][1] - fin["lp"]) / (math.log10(lv[-1][0]) - math.log10(fin["r"]))
        v.append((fin, slope))
    if len(v) < 3: bad.append(f"{sg}: fewer than 3 seeds"); 
    if not v: continue
    lps = [x[0]["lp"] for x in v]; lrs = [x[0]["lr"] for x in v]; sl = [x[1] for x in v]
    spread = (max(lps) - min(lps)) / abs(sum(lps) / len(lps))
    rows[sg] = (sum(lrs) / len(lrs), (max(lrs) - min(lrs)) / 2)
    k5 = spread <= 0.10; k3 = all(1.7 <= s <= 2.3 for s in sl)
    if not k5: bad.append(f"K5 fails at {sg}: spread {spread:.3f}")
    if not k3: bad.append(f"K3 fails at {sg}: slopes {['%.2f' % s for s in sl]}")
    print(f"{sg:.2f} | {v[0][0]['levels']} | {' '.join('%.3f' % x for x in lps)} | {spread:.3f} | {' '.join('%.2f' % s for s in sl)} | {rows[sg][0]:.3f} +- {rows[sg][1]:.3f}")
def integ(a, lo_shift=0.0):  # trapezoid on rho with log-linear interpolation between grid points, from a to 1.92, then a log-linear continuation to 1.93
    allp = [(s, rows[s][0] + lo_shift * rows[s][1]) for s in G if s in rows]; pts = [q for q in allp if q[0] >= a - 1e-9]; tot = 0.0
    for (s1, l1), (s2, l2) in zip(pts, pts[1:]):
        k = (l2 - l1) * math.log(10) / (s2 - s1); r1 = 10 ** l1
        tot += r1 * (s2 - s1) if abs(k) < 1e-12 else r1 * (math.exp(k * (s2 - s1)) - 1) / k
    if len(allp) >= 2:
        (s1, l1), (s2, l2) = allp[-2], allp[-1]; k = (l2 - l1) * math.log(10) / (s2 - s1); tot += 10 ** l2 * (math.exp(k * 0.01) - 1) / k if abs(k) > 1e-12 else 10 ** l2 * 0.01
    return tot
if all(s in rows for s in G):
    tot = integ(1.55); print(f"\nH1: integral of rho over [1.55, 1.93] = {tot:.5f} (low/high with the seed half-range: {integ(1.55, -1):.5f} / {integ(1.55, 1):.5f}); F35: 0.05141; ratio {tot / 0.05141:.3f} -> {'HELD' if 0.8 <= tot / 0.05141 <= 1.2 else 'MISSED'}")
    r175 = integ(1.75); print(f"H2: R(1.75) = {r175:.3e} per unit height, i.e. one zero every {1 / r175:.1f} -> {'HELD' if 1 / 1500 <= r175 <= 1 / 15 else 'MISSED'}")
    for a in (1.80, 1.85, 1.88, 1.90, 1.92):
        print(f"   sigma_0 = {a:.2f}: R = {integ(a):.3e}, log10 H = {-math.log10(integ(a)):.2f} (range {-math.log10(integ(a, 1)):.2f} to {-math.log10(integ(a, -1)):.2f})")
    h190, h180 = -math.log10(integ(1.90)), -math.log10(integ(1.80))
    print(f"H3: log10 H(1.90) = {h190:.2f} (> 12 predicted) -> {'HELD' if h190 > 12 else 'MISSED'}; log10 H(1.80) = {h180:.2f} (3 to 8 predicted) -> {'HELD' if 3 <= h180 <= 8 else 'MISSED'}")
    gs = [s for s in G if s >= 1.70]; conc = all((rows[b][0] - rows[a][0]) / (b - a) >= (rows[c][0] - rows[b][0]) / (c - b) for a, b, c in zip(gs, gs[1:], gs[2:]))
    print(f"H4: log10 rho concave from 1.70 on -> {'HELD' if conc else 'MISSED'}")
f = os.path.join(out, "dens_1.85_N3e4_seed1.txt")
if os.path.exists(f) and 1.85 in rows:
    lv, fin = parse(f)
    if fin: d = abs(fin["lr"] - rows[1.85][0]) / abs(rows[1.85][0]); print(f"K4: log10 rho at 1.85: N = 3e4 gives {fin['lr']:.3f}, N = 1e4 gives {rows[1.85][0]:.3f}; relative gap {d:.3f} -> {'PASS' if d < 0.15 else 'FAIL'}"); bad += [] if d < 0.15 else ["K4 fails"]
    else: bad.append("K4: no FINAL line at N = 3e4")
f = os.path.join(out, "k2_mc_1.60.txt")
if os.path.exists(f):
    m = re.search(r"count (\d+) P = ([0-9.e+-]+) log10 P = ([0-9.e+-]+) standard error ([0-9.e+-]+)", open(f).read())
    if m:
        p, se = float(m.group(2)), float(m.group(4)); ss = [10 ** parse(os.path.join(out, f"dens_1.60_seed{k}.txt"))[1]["lp"] for k in (1, 2, 3)]; ps = sum(ss) / 3
        ok = abs(ps - p) <= max(3 * se, 0.25 * p); print(f"K2: direct count P = {p:.4e} +- {se:.1e}; subset simulation (mean of 3 seeds) {ps:.4e} -> {'PASS' if ok else 'FAIL'}"); bad += [] if ok else ["K2 fails"]
for s in (1, 2, 3):
    f = os.path.join(out, f"dens_2.00_seed{s}.txt")
    if os.path.exists(f):
        t = open(f).read(); ok = ("FINAL" not in t) and ("CAP" in t or "STALL" in t); print(f"K6 seed {s}: {'PASS (r not reached at sigma = 2.00)' if ok else 'FAIL'}: {t.strip().splitlines()[-1][:120]}"); bad += [] if ok else ["K6 fails"]
print("\nCONTROL FAILURES:" if bad else "\nno control failure"); [print("  " + b) for b in bad]
sys.exit(1 if bad else 0)
