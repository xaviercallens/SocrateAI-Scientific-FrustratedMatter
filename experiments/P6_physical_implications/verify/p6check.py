"""P6 checks.  Usage: p6check.py [FAULT] ; p6check.py --all runs the positive control then every planted fault.
Each claimed value is the printed string of the article; a check passes when the Arb ball lies inside the rounding
interval of that string (half a unit of the last printed digit), certified, unless the line says otherwise."""
import csv, re, subprocess, sys, math
from decimal import Decimal
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
import p6lib as L
ARG = sys.argv[1] if len(sys.argv) > 1 else ""
FAULTS = ["amp_exponent", "density_exponent", "swap", "dual_not_used", "half_multiplicity", "units_kB", "units_length",
          "no_pi", "no_half", "hcp_shift", "table2_digit", "table3_digit", "fr_digit"]
ROOT = Path(__file__).resolve().parents[3]
if ARG == "--all":
    for f in [""] + FAULTS:
        p = subprocess.run([sys.executable, "-I", __file__, f or "none"], capture_output=True, text=True)
        bad = [l for l in p.stdout.splitlines() if l.startswith("FAIL")]
        ok = sum(l.startswith("PASS") for l in p.stdout.splitlines())
        verdict = ("control passes" if not bad and p.returncode == 0 else "CONTROL FAILS") if not f else \
                  ("caught" if bad else "MISSED")
        print(f"{f or 'none (positive control)'}: {verdict}; {ok} pass, {len(bad)} fail", flush=True)
        for l in bad[:3]:
            print("     ", l[:170])
        if p.stderr.strip():
            print("      stderr:", p.stderr.strip().splitlines()[-1][:160])
    sys.exit()
L.FAULT = "" if ARG == "none" else ARG
if L.FAULT == "swap":
    L.BCC, L.FCC = L.FCC, L.BCC
from flint import arb
PI, BCC, FCC, MCC, w = L.PI, L.BCC, L.FCC, L.MCC, L.w
nfail = 0


def check(name, fn):
    global nfail
    try:
        ok, info = fn()
    except Exception as e:                                     # a check that cannot run is a failed check
        ok, info = False, f"{type(e).__name__}: {e}"
    nfail += not ok
    print("PASS" if ok else "FAIL", name, "|", info, flush=True)


def s(x, d=8):
    return arb(x).str(d, radius=False)


def rounds(x, printed):
    d = Decimal(printed)
    half = Decimal((0, (5,), d.as_tuple().exponent - 1))
    return bool(abs(arb(x) - arb(str(d))) <= arb(str(half)))


def claim(name, x, printed):
    check(name, lambda: (rounds(x(), printed), f"printed {printed}, computed {s(x())}"))


# ---------- tables read from the article itself ----------
def rows(path, label):
    t = (ROOT / "paper" / path).read_text()
    t = t[:t.index("\\label{%s}" % label)]
    t = t[t.rindex("\\begin{tabular}"):]
    t = t[t.index("\\midrule") + 8:t.index("\\bottomrule")]
    if label == "tab:bragg":
        t = t[t.index("\\midrule") + 8:]
    t = t.replace("{,}", ".").replace("~\\%", "").replace("\\%", "").replace("$", "")
    t = re.sub(r"(?<=\d),(?=\d)", ".", t)
    t = re.sub(r"\\times10\^\{(-?\d+)\}", r"e\1", t)
    return [[c.strip() for c in r.split("&")] for r in t.split("\\\\") if "&" in r]


EN, FR = "frustrated_matter.tex", "matiere_frustree_fr.tex"
T2, T3 = rows(EN, "tab:bragg"), rows(EN, "tab:scale")
F2, F3 = rows(FR, "tab:bragg"), rows(FR, "tab:scale")
if L.FAULT == "table2_digit":
    T2[2][7] = F2[2][7] = "8.868"
if L.FAULT == "table3_digit":
    T3[1][4] = F3[1][4] = "0.9935--1.0076"
if L.FAULT == "fr_digit":
    F3[2][6] = "2.4e-38"
check("tables identical in English and French", lambda: (T2 == F2 and T3 == F3 and (len(T2), len(T3)) == (6, 4),
                                                         f"{len(T2)} and {len(T3)} rows"))

# ---------- definitions: internal consistency ----------
for n, g in (("BCC", BCC), ("FCC", FCC), ("mcc", MCC)):
    check(f"Poisson: theta_L*(1/t) = t^(3/2) theta_L(t), {n}, t = 1.3", lambda: (
        bool(abs(L.th_dual(g, 1 / arb("1.3")) - arb("1.3") ** arb("1.5") * L.th_direct(g, arb("1.3"))) < arb("1e-100")), ""))
for a, r in ((11, 1), (16, 1), (3, "1.1")):
    check(f"direct sum of v(r) = constant + w, a = {a}, rho/rho* = {r}", lambda: (bool(abs(
        L.direct_bct(MCC, a, r) - L.const(a, r) - w(MCC, a, r)) < arb("1e-100")), f"e = {s(L.direct_bct(MCC, a, r), 20)}"))


def brute():                                                   # plain enumeration, no Jacobi theta function
    A, g, t, tot = float(L.edge(MCC)), float(MCC), 1.0, 0.0
    for h in range(-14, 15):
        for k in range(-14, 15):
            for l in range(-14, 15):
                if (h - k) % 2 == 0 and (k - l) % 2 == 0:
                    tot += math.exp(-math.pi * t * A * A / 4 * (h * h + k * k + g * g * l * l))
    return abs(tot - float(L.th_direct(MCC, arb(1)))) < 1e-12, f"theta_mcc(1) = {tot:.12f}"


def brute_hcp():
    d = 2 ** (1 / 6)                                           # ideal close packing, unit density
    tot, tot4 = 0.0, 0.0
    for m in range(-9, 10):
        for i in range(-12, 13):
            for j in range(-12, 13):
                x, y = d * (i + j / 2), d * (j * 3 ** .5 / 2 + (m % 2) / 3 ** .5)
                r2 = x * x + y * y + (m * d * (2 / 3) ** .5) ** 2
                tot += math.exp(-math.pi * r2)
    return abs(tot - float(L.th_hcp(arb(1), (arb(2) / 3).sqrt()))) < 1e-12, f"theta_hcp(1) = {tot:.12f}"


check("theta of m.c.c. against plain enumeration", brute)
check("theta of hcp against plain enumeration", brute_hcp)

# ---------- Table 2 ----------
IDX = {0: lambda h, k, l, g: h * h + k * k + l * l, 4: lambda h, k, l, g: h * h + k * k + l * l / g ** 2,
       8: lambda h, k, l, g: h * h + k * k + l * l}
for col, name, g in ((0, "BCC", BCC), (4, "mcc", MCC), (8, "FCC", FCC)):
    R = L.rings(g, 6)
    cell = {0: arb(2).root(3), 4: L.edge(MCC), 8: arb(4).root(3)}[col]     # conventional cell at unit density
    for k in range(6):
        hkl, m, rel, absq = T2[k][col:col + 4]
        G, mult = R[k]
        def f():
            hh = [int(c) for c in hkl]
            byidx = IDX[col](*hh, g).sqrt() / cell if col == 4 else arb(IDX[col](*hh, g)).sqrt() / cell
            return (int(m) == mult and rounds(G / R[0][0], rel) and rounds(2 * PI * G, absq) and byidx.overlaps(G),
                    f"({hkl}) m {mult}, {s(G / R[0][0], 6)}, {s(2 * PI * G, 7)}")
        check(f"Table 2 {name} ring {k + 1}", f)


def caform():
    res = []
    for g in (arb(1), arb("1.05"), MCC, arb("1.3"), arb(2).sqrt()):
        A = L.edge(g)
        q110, q101 = arb(2).sqrt() / A, (1 + 1 / g ** 2).sqrt() / A
        r = q110 / q101
        res.append((r / (2 - r * r).sqrt()).overlaps(g))
        if g > arb("1.01") and g < arb("1.41"):
            R = L.rings(g, 2)
            res.append(R[0][0].overlaps(q101) and R[1][0].overlaps(q110) and (R[0][1], R[1][1]) == (8, 4))
    return all(res), "also: rings 1 and 2 are 101 (8) and 110 (4) at c/a = 1.05, 2^(1/4), 1.3"


check("c/a = r / sqrt(2 - r^2), and the first two rings are the ones used", caform)


def mixture():
    mix = [2 * PI * x[0] for x in L.rings(BCC, 3) + L.rings(FCC, 3)]
    inc = sorted(float(x) for x in mix)
    ok = all(rounds(sorted(mix, key=float)[i], p) for i, p in enumerate(("6.86", "7.05", "7.92", "9.97")))
    M = [2 * PI * x[0] for x in L.rings(MCC, 3)]
    ok = ok and rounds(M[1], "7.47") and rounds(M[2], "8.89")
    gap = min(abs(float(m) / x - 1) for m in M[1:] for x in inc)
    return ok and gap > .05, f"mixture rings {[round(x, 3) for x in inc]}; nearest to 7.47 or 8.89 is {100 * gap:.1f}% away"


check("BCC/FCC mixture rings; none near 7.47 or 8.89", mixture)

# ---------- illustration, densities ----------
nm = 10 if L.FAULT == "units_length" else 1
sp = lambda: (PI * 10 * 160).sqrt() * nm
claim("mean spacing (nm), s1 = 10, s2 = 160", sp, "70.9")
claim("density per cubic micrometre", lambda: arb(10) ** 9 / sp() ** 3, "2.8E+3")
for k, p in enumerate(("0.097", "0.105", "0.125")):
    claim(f"m.c.c. ring {k + 1} (1/nm)", lambda: 2 * PI * L.rings(MCC, 3)[k][0] / sp(), p)
claim("rho* s1^3 at ratio 3", lambda: (PI * 3) ** arb("-1.5"), "0.035")
claim("rho* s2^3 at ratio 3", lambda: (PI * 3) ** arb("-1.5") * 27, "0.93")
claim("A2/A1 at ratio 3", lambda: L.amp(3), "0.19")
claim("A2/A1 at a_c (per cent)", lambda: 100 * L.amp(arb("10.7445")), "2.8")
check("outer transition densities: (pi s^2)^(-3/2) / rho* = (s1/s2)^(3/2) for s = s2, inverse for s = s1", lambda: (all(
    ((PI * x * x) ** arb("-1.5") * (PI * a) ** arb("1.5")).overlaps(y) for a in (arb(3), arb(16))
    for x, y in ((a, a ** arb("-1.5")), (arb(1), a ** arb("1.5")))), ""))

# ---------- Table 3 ----------
B = {}
for r in csv.DictReader(open(ROOT / "experiments/P1_phase_diagram/runs/boundaries.csv")):
    B.setdefault((int(r["a"]), float(r["y"])), []).append(r)


def strip(a, y):
    """(left edge, right edge) of the BCT strip in log10(rho/rho*), from boundaries.csv."""
    rs = B[a, y]
    if len(rs) == 1:
        return float(rs[0]["edge_a_end_of_left"]), float(rs[0]["edge_b_start_of_right"]), rs[0]["gap_class"] == "BCT"
    return float(rs[0]["edge_b_start_of_right"]), float(rs[1]["edge_a_end_of_left"]), \
        (rs[0]["left"], rs[0]["right"], rs[1]["left"], rs[1]["right"]) == ("BCC", "BCT", "BCT", "FCC")


def bisect(inside, outside, test, n=22):
    for _ in range(n):
        m = (inside + outside) / 2
        inside, outside = (m, outside) if test(m) else (inside, m)
    return inside, outside


OWN = {}
for row in T3:
    a = int(row[0])
    claim(f"Table 3 a = {a}: A2/A1", lambda: L.amp(a), row[1])
    claim(f"Table 3 a = {a}: spacing/s1", lambda: (PI * a).sqrt(), row[2])
    claim(f"Table 3 a = {a}: spacing/s2", lambda: (PI / a).sqrt(), row[3])
    lo, hi = row[4].split("--")
    xl, xr, good = strip(a, 0.0)

    def own():
        t = lambda r: L.is_bct(a, r)
        li, lo_ = bisect(1.0, 0.95, t)
        ri, ro = bisect(1.0, 1.05, t)
        OWN[a] = (li, ri)
        ok = t(1.0) and t(li) and t(ri) and not t(lo_) and not t(ro)
        return (ok and rounds(arb(li), lo) and rounds(arb(ri), hi),
                f"own Bain-path edges {li:.7f}, {ri:.7f}; difference in log10 from csv {math.log10(li) - xl:+.1e}, {math.log10(ri) - xr:+.1e}")
    check(f"Table 3 a = {a}: window recomputed (inside points certified BCT below BCC and FCC; outside X)", own)
    check(f"Table 3 a = {a}: edges of boundaries.csv within its step (1e-5 in log10) of the recomputed ones", lambda: (
        good and abs(math.log10(OWN[a][0]) - xl) < 1e-5 and abs(math.log10(OWN[a][1]) - xr) < 1e-5, f"{10 ** xl:.6f} to {10 ** xr:.6f}"))
    claim(f"Table 3 a = {a}: width in spacing (%)", lambda: 100 * (arb(10) ** (arb(xr) / 3) - arb(10) ** (arb(xl) / 3)), row[5])
    claim(f"Table 3 a = {a}: w(mcc)", lambda: w(MCC, a), row[6])
    claim(f"Table 3 a = {a}: gain w(BCC) - w(mcc)", lambda: w(BCC, a) - w(MCC, a), row[7])
    check(f"a = {a}: w(FCC) = w(BCC) at rho*", lambda: (bool(abs(w(FCC, a) - w(BCC, a)) < arb("1e-110")), ""))
claim("BCT window at ratio 16, width in density (%)", lambda: 100 * (arb(10) ** arb(strip(16, 0.0)[1]) - arb(10) ** arb(strip(16, 0.0)[0])), "1.5")
claim("BCT window at ratio 16, width in nm", lambda: sp() * (arb(10) ** (arb(strip(16, 0.0)[1]) / 3) - arb(10) ** (arb(strip(16, 0.0)[0]) / 3)), "0.36")
check("w(mcc) / (8 exp(-pi a (1+sqrt2)/2)) is near 1 for a >= 11", lambda: (all(
    abs(w(MCC, a) / (8 * (-PI * a * (1 + arb(2).sqrt()) / 2).exp()) - 1) < arb("0.01") for a in (11, 16, 24, 40)), ""))
claim("factor per unit of a", lambda: (PI * (1 + arb(2).sqrt()) / 2).exp(), "44")
check("nearest neighbours of m.c.c. beyond 6 core widths for a >= a_c", lambda: (bool(
    (PI * arb("10.7445")).sqrt() * ((1 + arb(2).sqrt()) / 2).sqrt() > 6), s((PI * arb("10.7445")).sqrt() * ((1 + arb(2).sqrt()) / 2).sqrt(), 5)))

# ---------- amplitude tolerance ----------
def rows_have_strip():
    ys = sorted({y for a, y in B if a == 16})
    return len(ys) == 41 and all(strip(a, y)[2] and strip(a, y)[0] < strip(a, y)[1] for a in (11, 16, 24, 40) for y in ys), \
        "41 rows at each of 11, 16, 24, 40"


def shift_up():
    ys = sorted({y for a, y in B if a == 16})
    return all(strip(a, y2)[k] > strip(a, y1)[k] for a in (11, 16, 24, 40) for k in (0, 1) for y1, y2 in zip(ys, ys[1:])), \
        "both edges increase with u"


check("ratio 16: at 0.992445 rho* a BCT lattice is certified below BCC and FCC, so the lower edge is not 0.9925", lambda: (
    L.is_bct(16, "0.992445") and L.is_bct(16, "1.00761"), f"c/a = {L.bain_min(16, '0.992445'):.4f}"))
check("strip present on every sampled row", rows_have_strip)
check("a stronger corona moves the strip to higher density", shift_up)


def tol(a, lo, hi):
    def f():
        ys = sorted({y for b, y in B if b == a})
        out = []
        for k in (0, 1):                                       # u at which an edge crosses rho = rho*
            for y1, y2 in zip(ys, ys[1:]):
                e1, e2 = strip(a, y1)[k], strip(a, y2)[k]
                if e1 <= 0 < e2:
                    out.append(10 ** (y1 - e1 * (y2 - y1) / (e2 - e1)))
        up, _ = bisect(0.0, 1.0, lambda y: L.is_bct(a, 1, 10 ** y))
        dn, _ = bisect(0.0, -1.0, lambda y: L.is_bct(a, 1, 10 ** y))
        ok = all(lo <= v <= hi for v in (max(out), 1 / min(out), 10 ** up, 10 ** -dn))
        return ok, f"csv interpolation {min(out):.4f} to {max(out):.4f}; own computation {10 ** dn:.4f} to {10 ** up:.4f}"
    return f


check("amplitude tolerance at rho*, ratio 16: factor 1.8", tol(16, 1.75, 1.85))
check("amplitude tolerance at rho*, ratio 11: 2 per cent", tol(11, 1.015, 1.025))

# ---------- the gain over the range of ratios ----------
def supgain():
    """w is decreasing in a, so on [x, y]: gain <= w(BCC, x) - w(mcc, y).  Rigorous cover, adaptive step."""
    target, x, n = arb("4.05e-20"), 10.7445, 0
    h = 1e-3
    while x < 12.75:
        y = x + h
        if bool(w(BCC, x) - w(MCC, y) < target):
            x, n, h = y, n + 1, h * 1.5
        else:
            h /= 2
            if h < 1e-7:
                return False, f"stuck at {x}"
    tail = w(BCC, arb("12.5"))
    return bool(tail < arb("2.25e-20")), f"gain < 4.05e-20 on [10.7445, 12.75], {n} boxes; gain < w(BCC) <= {s(tail, 4)} beyond 12.5"


def peak():
    gain = lambda a: w(BCC, a) - w(MCC, a)
    grid = [arb(1075 + k) / 100 for k in range(200)]
    k = max(range(200), key=lambda i: float(gain(grid[i])))
    top = gain(grid[k])
    return rounds(top, "4.0e-20") and rounds(grid[k], "11.0"), f"grid step 0.01: {s(top, 6)} at {s(grid[k], 5)}"


check("largest gain 4.0e-20 near 11.0", peak)
if L.FAULT == "":
    check("largest gain: certified bound over the whole range, and beyond", supgain)
claim("w(BCC) at 12.5", lambda: w(BCC, arb("12.5")), "2.2e-20")
check("w(BCC) < w(mcc) at a = 10 (below a_c)", lambda: (bool(w(BCC, 10) < w(MCC, 10)), s(w(BCC, 10) - w(MCC, 10), 4)))
check("sign change of the gain at a_c = 10.7445...", lambda: (bool(w(BCC, arb("10.7445")) < w(MCC, arb("10.7445"))) and bool(
    w(BCC, arb("10.7446")) > w(MCC, arb("10.7446"))), "between 10.7445 and 10.7446"))

# ---------- temperatures ----------
kB = arb("1.380649e-23") if L.FAULT == "units_kB" else arb("1.380649e-23") / arb("1.602176634e-19")     # eV/K, exact SI
G11 = lambda: w(BCC, 11) - w(MCC, 11)
claim("gain in kelvin for A1 = 1 eV", lambda: G11() / kB, "5e-16")
claim("gain for A1 = 1e4 kB T, in kB T", lambda: G11() * 10 ** 4, "4e-16")
claim("temperature where 1e-3 kB of entropy outweighs the gain (K, A1 = 1 eV)", lambda: G11() / (kB / 1000), "5e-13")

# ---------- ratios 3, 6, 10 ----------
for a in (3, 6, 10):
    check(f"ratio {a}: BCC lower at 0.9 rho*, FCC lower at 1.1 rho*", lambda: (
        bool(w(BCC, a, "0.9") < w(FCC, a, "0.9")) and bool(w(FCC, a, "1.1") < w(BCC, a, "1.1")),
        f"w(FCC) - w(BCC) = {s(w(FCC, a, '0.9') - w(BCC, a, '0.9'), 4)}, {s(w(FCC, a, '1.1') - w(BCC, a, '1.1'), 4)}"))
for a, pp in ((3, ("1.5e-5", "1.5e-5")), (6, ("1.6e-9", "1.5e-9"))):     # ratio 6, 0.9: the article had 1.5e-9
    for r, p in zip(("0.9", "1.1"), pp):
        claim(f"ratio {a}, {r} rho*: |w(FCC) - w(BCC)|", lambda: abs(w(FCC, a, r) - w(BCC, a, r)), p)
ideal = (arb(2) / 3).sqrt()
for a in (3, 6):
    for r in ("0.9", "1.1"):
        def f():
            low = w(BCC, a, r) if r == "0.9" else w(FCC, a, r)
            d0 = L.w_hcp(a, r, ideal) - low
            best = min((float(L.w_hcp(a, r, ideal * (1 + arb(k) / 1000)) - low), k) for k in range(-80, 81))
            return bool(d0 > 0) and best[0] > 0 and (a, r) != (3, "1.1") or ((a, r) == (3, "1.1") and rounds(d0, "4e-6") and best[0] > 0), \
                f"hcp - lower = {s(d0, 4)} (ideal c/a); {best[0]:.4e} at best c/a = ideal x {1 + best[1] / 1000}"
        check(f"hcp above the lower of FCC, BCC: ratio {a}, {r} rho*", f)
check("protocol step 3, ratio 16: BCC at 0.97, BCT near m.c.c. at 1, FCC at 1.03 (Bain path)", lambda: (
    not L.is_bct(16, "0.97") and bool(w(BCC, 16, "0.97") < w(FCC, 16, "0.97")) and abs(L.bain_min(16) - 2 ** .25) < 1e-6
    and L.is_bct(16) and not L.is_bct(16, "1.03") and bool(w(FCC, 16, "1.03") < w(BCC, 16, "1.03")), f"c/a at rho*: {L.bain_min(16):.7f}"))


def shape():
    xs = ["0.9925", "0.995", "0.9975", "1", "1.0025", "1.005", "1.0075"]
    g = [L.bain_min(16, x) for x in xs]
    return all(p < q for p, q in zip(g, g[1:])) and g[0] > 1.05 and g[-1] < 1.36 and all(L.is_bct(16, x) for x in xs), \
        "c/a = " + ", ".join(f"{x:.4f}" for x in g)


check("ratio 16: c/a increases with density inside the strip and stays away from 1 and sqrt2 at the edges", shape)

# ---------- re-entrance ----------
def sequence(a):
    def f():
        lim = 1.5 * math.log10(a) + .6
        names = [("BCC", arb(1)), ("FCC", arb(2).sqrt())] if L.FAULT != "swap" else [("FCC", arb(1)), ("BCC", arb(2).sqrt())]
        gs = names + [("BCT", arb(80 + 2 * k) / 100) for k in range(51)]
        def best(x):
            r = arb(10) ** arb(x)
            v = [(w(g, a, r).mid(), n) for n, g in gs]
            return min(v, key=lambda p: p[0])[1]
        N = 240
        xs = [-lim + 2 * lim * k / N for k in range(N + 1)]
        seq = [best(x) for x in xs]
        tr = []
        for i in range(N):
            if seq[i] != seq[i + 1]:
                lo, hi = xs[i], xs[i + 1]
                for _ in range(20):
                    m = (lo + hi) / 2
                    lo, hi = (m, hi) if best(m) == seq[i] else (lo, m)
                tr.append((seq[i], seq[i + 1], 10 ** lo))
        names_ = [t[0] for t in tr] + [seq[-1]]
        want = ["FCC", "BCC", "FCC", "BCC"] if a == 3 else ["FCC", "BCC", "BCT", "FCC", "BCC"]
        ok = names_ == want and abs(tr[0][2] * a ** 1.5 - 1) < .03 and abs(tr[-1][2] / a ** 1.5 - 1) < .03
        return ok, " ".join(f"{p}->{q} at {r:.5g};" for p, q, r in tr) + f" expected outer {a ** -1.5:.5g}, {a ** 1.5:.5g}"
    return f


check("re-entrant sequence on the Bain path, ratio 3 (X)", sequence(3))
check("re-entrant sequence on the Bain path, ratio 16 (X)", sequence(16))


# ---------- double precision direct sum ----------
def naive():
    tot = {}
    for n, g in (("BCC", 1.0), ("mcc", 2 ** .25)):
        A, e = (2 / g) ** (1 / 3), []
        M = 24
        for h in range(-M, M + 1):
            for k in range(-M, M + 1):
                for l in range(-M, M + 1):
                    if (h - k) % 2 == 0 and (k - l) % 2 == 0 and (h, k, l) != (0, 0, 0):
                        r2 = A * A / 4 * (h * h + k * k + g * g * l * l)
                        e.append(math.exp(-math.pi * 11 * r2) + 11 ** -1.5 * math.exp(-math.pi * r2 / 11))
        tot[n] = (sum(e) / 2, sum(sorted(e)) / 2)
    d = [tot["BCC"][i] - tot["mcc"][i] for i in (0, 1)]
    return all(abs(x) == 0 or abs(x) > 1e-18 for x in d), f"BCC - mcc in double precision: {d[0]:.1e} and {d[1]:.1e} (two orders); true +4.0e-20"


check("direct summation in double precision cannot resolve the gain at ratio 11", naive)
print(f"{nfail} failed")
sys.exit(1 if nfail else 0)
