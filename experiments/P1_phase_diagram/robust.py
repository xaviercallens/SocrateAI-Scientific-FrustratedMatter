"""P1 control c4 (Tier X): rerun the hardest points (last bisection steps next to each phase boundary) with 400 starts,
both samplers, and count changes of the best class against the 40-start grid run.

Usage:
  python -I robust.py select A1,A2,...      -> prints, per a, the x:y list for `p1scan probe` (rows iy in 0,10,20,30,40)
  python -I robust.py compare F1 F2 ...      -> compare probe JSONL files with the grid files scratch/grid_a<a>.jsonl
"""
import json
import sys


def hardest(a):
    recs = [json.loads(l) for l in open(f"scratch/grid_a{a}.jsonl")]
    bis = [r for r in recs if r["kind"] in ("bis", "gap") and r["iy"] in (0, 10, 20, 30, 40)]
    # per (iy, i): the last two evaluations of each of the two bisections, plus the gap midpoint if any
    keep = {}
    for r in bis:
        keep.setdefault((r["iy"], r["i"]), []).append(r)
    pts = []
    for k, lst in keep.items():
        n = len(lst)
        sel = lst[6:8] + lst[14:16] + lst[16:]  # 8 steps per bisection: steps 7, 8 of edge A, 7, 8 of edge B, gap
        pts += [(r["x"], r["y"], r["class"]) for r in sel]
    return pts


if sys.argv[1] == "select":
    for a in sys.argv[2].split(","):
        pts = hardest(a)
        print(a, ",".join(f"{x:.10f}:{y:.10f}" for x, y, _ in pts))
else:
    tot = chg = 0
    for f in sys.argv[2:]:
        recs = [json.loads(l) for l in open(f)]
        a = recs[0]["a"]
        ref = {(round(x, 9), round(y, 9)): c for x, y, c in hardest(int(a) if float(a).is_integer() else a)}
        n = c = 0
        changes = []
        for r in recs:
            k = (round(r["x"], 9), round(r["y"], 9))
            if k not in ref:
                continue
            n += 1
            if r["class"] != ref[k]:
                c += 1
                changes.append((r["x"], r["y"], ref[k], r["class"], r["margin"]))
        tot += n
        chg += c
        print(f"{f}: a = {a}, sampler {recs[0]['sampler']}, nrand {recs[0]['nrand']}: {n} points, class changes {c} {changes[:5]}")
    print(f"TOTAL: {tot} reruns, {chg} class changes")
