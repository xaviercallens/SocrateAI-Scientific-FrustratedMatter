"""P1 analysis (Tier X): phase map, metric A_BCT, tropical comparison, duality control (c2), self-dual control (c1).

Usage: python -I analyze.py scratch/grid_a16.jsonl [more files...]
Reads the JSONL written by `p1scan rows`. Coordinates x = log10(rho/rho*), y = log10(u), u = (A2/A1) a^{3/2}.
Metric (prereg): A_BCT = sum over rows (trapezoid in y) of the x-length where the class is BCT (1 < c/a < sqrt2),
run edges at the bisected boundaries (midpoint of the final bracket), window edges otherwise.
"""
import json
import math
import sys

CODE = {"FCC": "F", "BCC": "B", "BCT": "T", "BCTx": "x", "other": "o"}
N_ARC = lambda t: ((2 + t) ** 3 / (16 * t)) ** (1 / 3)        # tau = (c/a)^2 in [1, 2]
ND_ARC = lambda t: ((t + 1) ** 3 / (4 * t * t)) ** (1 / 3)


def tropical_class(a, x, y):
    """Theorem W (P0) at finite a: tau*(lam, s_a), s_a = log(u lam^{3/4}) / (pi alpha)."""
    lam = 10 ** (4 * x / 3)
    alpha = a / math.sqrt(lam)
    s = math.log(10 ** y * lam ** 0.75) / (math.pi * alpha)
    h = lambda t: N_ARC(t) - lam * ND_ARC(t) + s
    if h(2) <= 0:
        return "FCC"
    if h(1) >= 0:
        return "BCC"
    return "BCT"


def analyse(path):
    recs = [json.loads(l) for l in open(path)]
    pts = [r for r in recs if r["kind"] == "pt"]
    bnds = [r for r in recs if r["kind"] == "bnd"]
    rows = sorted({r["iy"] for r in pts})
    a = pts[0]["a"]
    nx = max(r["ix"] for r in pts) + 1
    grid = {(r["iy"], r["ix"]): r for r in pts}
    out = {"file": path, "a": a, "nx": nx, "ny": len(rows)}
    # ---------------- map
    print(f"\n=== a = {a}  ({path}) ===")
    print("map: rows y = log10 u from +2 (top) to -2 (bottom); columns x = log10(rho/rho*) from -0.2 to +0.2;")
    print("     F = FCC, B = BCC, T = intermediate BCT (1 < c/a < sqrt2), x = BCT outside, o = other; '|' marks x = 0")
    for iy in reversed(rows):
        line = "".join(CODE[grid[(iy, ix)]["class"]] + ("|" if ix == (nx - 1) // 2 else "") for ix in range(nx))
        print(f"  y={grid[(iy, 0)]['y']:+5.2f} {line}")
    # ---------------- metric
    bA = {(b["iy"], b["i"]): b["ea"] for b in bnds}   # end of the left class
    bB = {(b["iy"], b["i"]): b["eb"] for b in bnds}   # start of the right class
    hidden = {}
    for b in bnds:
        if b["gap_class"] == "BCT" and b["left"] != "BCT" and b["right"] != "BCT":
            hidden[b["iy"]] = hidden.get(b["iy"], 0.0) + (b["eb"] - b["ea"])
    gaps = [(b["iy"], b["i"], b["left"], b["gap_class"], b["right"], round(b["eb"] - b["ea"], 6)) for b in bnds if b["gap_class"] != "none"]
    lengths, ys, cells = [], [], 0
    for iy in rows:
        xs = [grid[(iy, ix)]["x"] for ix in range(nx)]
        cl = [grid[(iy, ix)]["class"] for ix in range(nx)]
        L = 0.0
        i = 0
        while i < nx:
            if cl[i] != "BCT":
                i += 1
                continue
            j = i
            while j + 1 < nx and cl[j + 1] == "BCT":
                j += 1
            left = xs[0] if i == 0 else bB[(iy, i - 1)]
            right = xs[-1] if j == nx - 1 else bA[(iy, j)]
            L += right - left
            i = j + 1
        L += hidden.get(iy, 0.0)
        cells += sum(c == "BCT" for c in cl)
        lengths.append(L)
        ys.append(grid[(iy, 0)]["y"])
    area = sum(0.5 * (lengths[k] + lengths[k + 1]) * (ys[k + 1] - ys[k]) for k in range(len(ys) - 1))
    dx, dy = 0.4 / (nx - 1), 4.0 / (len(rows) - 1)
    out["A_BCT"] = area
    out["A_frac"] = area / 1.6
    out["bct_cells"] = cells
    out["off_selfdual_bct"] = sum(1 for (iy, ix), r in grid.items() if r["class"] == "BCT" and not (abs(r["x"]) < 1e-12 and abs(r["y"]) < 1e-12))
    print(f"A_BCT = {area:.5f} decades^2 = {area / 1.6:.4%} of W; BCT grid points {cells} (off (0,0): {out['off_selfdual_bct']}); "
          f"cell-count estimate {cells * dx * dy:.5f}")
    out["hidden_rows"] = len(hidden)
    print(f"gaps between edges (iy, i, left, gap class, right, width): {gaps[:12]}{' ...' if len(gaps) > 12 else ''} "
          f"({len(gaps)} gaps; rows with a BCT strip hidden between grid points: {len(hidden)})")
    print("BCT x-length per row (y: length): " + ", ".join(f"{y:+.1f}:{L:.4f}" for y, L in zip(ys, lengths) if L > 0))
    # ---------------- class counts, search health
    from collections import Counter
    cnt = Counter(r["class"] for r in pts)
    print("class counts (grid):", dict(cnt))
    allp = [r for r in recs if r["kind"] in ("pt", "bis", "gap")]
    nfail = sum(r["nfail"] for r in allp)
    negh = sum(1 for r in allp if r["hess_min"] <= 0)
    lowhits = sum(1 for r in allp if r["hits"] < 5)
    out.update(nfail=nfail, neg_hess=negh, low_hits=lowhits, npoints=len(allp))
    print(f"search health: {len(allp)} solved points, non-converged starts {nfail}, best with Hessian min <= 0: {negh}, "
          f"best found by < 5 of the random starts: {lowhits}")
    # BCT c/a range and best vs arc
    bct = [r for r in pts if r["class"] == "BCT"]
    if bct:
        print(f"BCT c/a range on grid: [{min(r['ca'] for r in bct):.5f}, {max(r['ca'] for r in bct):.5f}]")
    worse_arc = [r for r in pts if r["Varc"] < r["V"] * (1 - 1e-12)]
    print(f"points where the Bain-arc minimum is below the global best (search failure): {len(worse_arc)}")
    out["arc_below_best"] = len(worse_arc)
    offarc = [r for r in pts if r["class"] in ("other", "BCTx")]
    if offarc:
        print("off-arc minimisers at:", [(round(r["x"], 3), round(r["y"], 2), r["class"], r["aut"]) for r in offarc][:20])
    # ---------------- tropical comparison (Jaccard on grid points)
    inter = union = agree = 0
    for r in pts:
        tc = tropical_class(a, r["x"], r["y"])
        n_b, t_b = r["class"] == "BCT", tc == "BCT"
        inter += n_b and t_b
        union += n_b or t_b
        agree += (tc == r["class"])
    out["jaccard"] = inter / union if union else float("nan")
    out["trop_agree"] = agree / len(pts)
    tro_cells = sum(tropical_class(a, r["x"], r["y"]) == "BCT" for r in pts)
    print(f"tropical strip (Theorem W at finite a): {tro_cells} BCT grid points; Jaccard(numerical BCT, tropical BCT) = "
          f"{out['jaccard']:.3f}; full class agreement {agree}/{len(pts)}")
    # ---------------- controls
    c0 = grid[((len(rows) - 1) // 2, (nx - 1) // 2)]
    assert abs(c0["x"]) < 1e-12 and abs(c0["y"]) < 1e-12
    out["selfdual"] = (c0["class"], c0["ca"], c0["next"], c0["margin"])
    print(f"(c1) self-dual point (0,0): {c0['class']} c/a = {c0['ca']}, next {c0['next']} margin {c0['margin']}, "
          f"V_FCC/V_BCC - 1 = {c0['VFCC'] / c0['VBCC'] - 1:.2e}")
    ix0 = (nx - 1) // 2
    bad = 0
    dual = {"FCC": "BCC", "BCC": "FCC", "BCT": "BCT", "BCTx": "BCTx", "other": "other"}
    for iy in rows:
        r, rd = grid[(iy, ix0)], grid[(len(rows) - 1 - iy, ix0)]
        ok = dual[r["class"]] == rd["class"] or (abs(r["VFCC"] / r["VBCC"] - 1) < 1e-12 and {r["class"], rd["class"]} <= {"FCC", "BCC"})
        if ok and r["class"] in ("BCT", "BCTx"):
            ok = abs(r["ca"] * rd["ca"] - math.sqrt(2)) < 1e-6
        bad += not ok
    out["duality_bad"] = bad
    # (c2') whole-plane duality [C]: (x, y) -> (-x, -y) maps the energy of L to a positive multiple of the energy of L*
    # (Poisson on the wide term; lam -> 1/lam swaps alpha and 1/beta, u_eff -> 1/u_eff), so the map must be point-symmetric.
    bad2 = 0
    ny = len(rows)
    for (iy, ix), r in grid.items():
        rd = grid[(ny - 1 - iy, nx - 1 - ix)]
        tie = abs(r["VFCC"] / r["VBCC"] - 1) < 1e-12 and {r["class"], rd["class"]} <= {"FCC", "BCC"}
        ok = dual[r["class"]] == rd["class"] or tie
        if ok and r["class"] in ("BCT", "BCTx") and not tie:
            ok = abs(r["ca"] * rd["ca"] - math.sqrt(2)) < 1e-6
        bad2 += not ok
    out["duality2_bad"] = bad2
    print(f"(c2') whole-plane duality (x, y) -> (-x, -y): {len(grid) - bad2}/{len(grid)} grid points consistent")
    print(f"(c2) duality on x = 0 (y -> -y, FCC <-> BCC, c/a -> sqrt2/(c/a)): {len(rows) - bad}/{len(rows)} rows consistent")
    return out


if __name__ == "__main__":
    res = [analyse(p) for p in sys.argv[1:]]
    print("\nSUMMARY")
    print("| a | A_BCT (dec^2) | fraction of W | BCT grid pts | off (0,0) | Jaccard vs tropical | (0,0) class | duality bad (x=0 / plane) | nfail | arc<best |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for o in res:
        print(f"| {o['a']:g} | {o['A_BCT']:.5f} | {o['A_frac']:.4%} | {o['bct_cells']} | {o['off_selfdual_bct']} | {o['jaccard']:.3f} | "
              f"{o['selfdual'][0]} | {o['duality_bad']} / {o['duality2_bad']} | {o['nfail']} | {o['arc_below_best']} |")
