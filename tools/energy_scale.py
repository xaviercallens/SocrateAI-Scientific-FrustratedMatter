"""Size of the lattice energies at the self-dual point (rho = rho*, A2/A1 = (s1/s2)^(3/2)), T = 0.  Tier X.

Energies are per particle, in units of A1 (half of the sum over nonzero lattice vectors).  With a = s2/s1 and covolume one
    e(L) = (1/2) sum_{y != 0} [exp(-pi a y^2) + a^(-3/2) exp(-pi y^2 / a)] = const(a) + w(L),
    w(L) = (1/2) [ (theta_L(a) - 1) + (theta_{L*}(a) - 1) ],   const(a) = (1 - a^(-3/2)) / 2   (Poisson summation).
1. Table of w and of the gain over BCC/FCC.   2. Maximum of the gain over a (grid).
3. Direct summation of the pair potential, in 50-digit arithmetic (must reproduce const + w) and in double precision.
4. FCC against BCC just below and just above rho*, at moderate width ratios (a = 3, 6, 10), with A2/A1 = a^(-3/2).
Run: python3 -I tools/energy_scale.py            Standard library only; about ten seconds."""
import math
from collections import Counter
from decimal import Decimal as D, getcontext

getcontext().prec = 50
PI = D("3.14159265358979323846264338327950288419716939937510582097494")
SQ2 = D(2).sqrt()
RATIO = {"BCC": D(1), "mcc": SQ2.sqrt(), "FCC": SQ2}
DUAL = {"BCC": "FCC", "FCC": "BCC", "mcc": "mcc"}
THIRD = D(1) / D(3)


def shells(name: str, rmax2: float) -> list[tuple[D, int]]:
    """(squared length, number of vectors) of the covolume-one BCT lattice, up to squared length rmax2."""
    g = RATIO[name]
    cell2 = (THIRD * (2 / g).ln()).exp() ** 2
    n1, n3 = int(2 * math.sqrt(rmax2 / float(cell2))) + 1, int(2 * math.sqrt(rmax2 / float(cell2)) / float(g)) + 1
    count: Counter = Counter()
    for parity in (0, 1):
        sq = Counter(h * h for h in range(-n1, n1 + 1) if h % 2 == parity)
        plane = Counter()
        for x, m in sq.items():
            for y, n in sq.items():
                plane[x + y] += m * n
        for l in (l for l in range(-n3, n3 + 1) if l % 2 == parity):
            for p, m in plane.items():
                count[(p, l * l)] += m
    del count[(0, 0)]
    out = [(cell2 * (p + g * g * z) / 4, m) for (p, z), m in count.items()]
    return [(r2, m) for r2, m in out if r2 <= D(rmax2)]


NEAR = {n: shells(n, 12.0) for n in RATIO}


def w(name: str, a: D) -> D:
    """Lattice-dependent energy per particle.  Near the origin only: exp(-12 pi a) is below 1e-170 for a > 10.7."""
    return sum(m * (-PI * a * r2).exp() for n in (name, DUAL[name]) for r2, m in NEAR[n]) / 2


def w_rho(name: str, a: int, r: D) -> D:
    """Lattice-dependent energy per particle at rho = r rho*, u = 1 (dictionary: alpha = a r^(-2/3), q = a r^(2/3))."""
    f = (2 * THIRD * r.ln()).exp()
    return (sum(m * (-PI * a / f * r2).exp() for r2, m in NEAR[name])
            + r * sum(m * (-PI * a * f * r2).exp() for r2, m in NEAR[DUAL[name]])) / 2


def direct(name: str, a: int) -> tuple[D, float]:
    """Direct sum of the pair potential per particle: (50 digits, double precision)."""
    amp = 1 / (D(a) * D(a).sqrt())
    sh = shells(name, 40.0 * a)                       # exp(-40 pi) = 3e-55
    hi = sum(m * ((-PI * a * r2).exp() + amp * (-PI * r2 / a).exp()) for r2, m in sh) / 2
    lo = 0.0
    for r2, m in sh:
        x = float(r2)
        lo += m * (math.exp(-math.pi * a * x) + a ** -1.5 * math.exp(-math.pi * x / a))
    return hi, lo / 2


if __name__ == "__main__":
    print("   a     A2/A1   spacing/s1  spacing/s2    w(mcc)      gain = w(BCC) - w(mcc)  [w(FCC) = w(BCC)]")
    for a in (11, 16, 24, 40):
        wm, wb, wf = (w(n, D(a)) for n in ("mcc", "BCC", "FCC"))
        assert abs(wb - wf) < D("1e-40") * wb
        print(f"{a:4d}  {a ** -1.5:.3e}   {math.sqrt(math.pi * a):.3f}      {math.sqrt(math.pi / a):.4f}    "
              f"{float(wm):.3e}   {float(wb - wm):.3e}")
    best = max((w("BCC", a) - w("mcc", a), a) for a in (D("10.75") + D(i) / 200 for i in range(400)))
    print(f"largest gain on the grid 10.75 (0.005) 12.745: {float(best[0]):.3e} A1 at a = {best[1]}")
    print(f"   for A1 = 1 eV, gain / k_B = {float(best[0]) / 8.617333e-5:.1e} K")
    print(f"control, a = 10 < a_c: w(BCC) - w(mcc) = {float(w('BCC', D(10)) - w('mcc', D(10))):.3e} (must be negative)")
    for a in (11, 16):
        const = (1 - 1 / (D(a) * D(a).sqrt())) / 2
        res = {n: direct(n, a) for n in RATIO}
        for n, (hi, _) in res.items():
            assert abs(hi - const - w(n, D(a))) < D("1e-9") * w(n, D(a)), "direct sum and Poisson form disagree"
        print(f"a = {a}: e(mcc) = {float(res['mcc'][0]):.17f} A1; BCC - mcc by direct summation: 50 digits "
              f"{float(res['BCC'][0] - res['mcc'][0]):.3e}, double precision {res['BCC'][1] - res['mcc'][1]:.1e}; "
              f"FCC - mcc: 50 digits {float(res['FCC'][0] - res['mcc'][0]):.3e}, double {res['FCC'][1] - res['mcc'][1]:.1e}")
    print("w(FCC) - w(BCC) at rho/rho* = 0.9, 1, 1.1 (positive: BCC lower; negative: FCC lower)")
    for a in (3, 6, 10):
        d = [w_rho("FCC", a, r) - w_rho("BCC", a, r) for r in (D("0.9"), D(1), D("1.1"))]
        assert d[0] > 0 > d[2] and abs(d[1]) < D("1e-40")
        print(f"  a = {a:2d}: {float(d[0]):+.1e}  0  {float(d[2]):+.1e}   (spacing at rho*: {math.sqrt(math.pi * a):.2f} s1)")
