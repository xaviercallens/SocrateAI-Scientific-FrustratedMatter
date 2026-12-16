"""Referee's recomputation of the numbers of Sections 7-9 (2026-12-17).  Tier X: floating point, not a certificate.

Own code; nothing is imported from tools/ or experiments/.  Lattices come from a primitive basis, the dual from the inverse
matrix.  Needs mpmath and numpy.  Run: python -I paper/referee_check_2026-12-17.py   (about one minute)."""
import itertools
import math

import mpmath as mp
import numpy as np

mp.mp.dps = 40
S2 = mp.sqrt(2)
GAMMA = {"BCC": mp.mpf(1), "mcc": mp.sqrt(S2), "FCC": S2}          # axial ratio c/a


def basis(g: mp.mpf) -> mp.matrix:
    a = (2 / g) ** (mp.mpf(1) / 3)
    return mp.matrix([[a, 0, 0], [0, a, 0], [a / 2, a / 2, g * a / 2]])


def shells(b: mp.matrix, n: int = 5, cut: float = 14) -> list:
    gram, out = b * b.T, {}
    for v in itertools.product(range(-n, n + 1), repeat=3):
        if v != (0, 0, 0):
            r2 = sum(gram[i, j] * v[i] * v[j] for i in range(3) for j in range(3))
            if r2 < cut:
                key = mp.nstr(r2, 18)
                out[key] = (r2, out.get(key, (r2, 0))[1] + 1)
    return sorted(out.values())


def pair(g: mp.mpf, n: int = 5, cut: float = 14) -> tuple:
    return shells(basis(g), n, cut), shells((basis(g) ** -1).T, n, cut)


LAT = {k: pair(g) for k, g in GAMMA.items()}


def w(pq: tuple, a, r=1, u=1) -> mp.mpf:
    """Lattice-dependent energy per particle / A1 at rho = r rho*."""
    a, r = mp.mpf(a), mp.mpf(r)
    f = r ** (mp.mpf(2) / 3)
    s = lambda sh, t: mp.fsum(m * mp.exp(-mp.pi * t * r2) for r2, m in sh)
    return (s(pq[0], a / f) + u * r * s(pq[1], a * f)) / 2


def direct(b: np.ndarray, motif: list, a: float, r: float) -> float:
    """Direct double-precision sum of the pair potential, any motif, one particle per unit volume (small a only)."""
    f = r ** (2 / 3)
    cut2 = 14.0 * a * f
    n = int(math.sqrt(cut2) / np.linalg.norm(b, axis=1).min()) * 2 + 2
    k = np.arange(-n, n + 1)
    pts = np.array(np.meshgrid(k, k, k)).reshape(3, -1).T @ b
    tot = 0.0
    for s in motif:
        for t in motif:
            d = ((pts + t - s) ** 2).sum(1)
            d = np.sort(d[(d > 1e-9) & (d < cut2)])[::-1]
            tot += math.fsum(np.exp(-math.pi * a / f * d) + a ** -1.5 * np.exp(-math.pi * d / (a * f)))
    return tot / len(motif) / 2


def hcp(x: float) -> tuple:
    ca = math.sqrt(8 / 3) * x
    b = (4 / (math.sqrt(3) * ca)) ** (1 / 3) * np.array([[1, 0, 0], [-0.5, math.sqrt(3) / 2, 0], [0, 0, ca]])
    return b, [np.zeros(3), 2 * b[0] / 3 + b[1] / 3 + b[2] / 2]


if __name__ == "__main__":
    print("1. powder rings (multiplicity, q/q1, q rho^(-1/3)) from the dual basis")
    for k, (_, dual) in LAT.items():
        print("  ", k, [(m, mp.nstr(mp.sqrt(r2 / dual[0][0]), 5), mp.nstr(2 * mp.pi * mp.sqrt(r2), 6)) for r2, m in dual[:6]])
    print("2. a, A2/A1, spacing/s1, spacing/s2, w(mcc), w(BCC)-w(mcc), w(FCC)-w(mcc)")
    for a in (11, 16, 24, 40):
        e = {k: w(v, a) for k, v in LAT.items()}
        print("  ", a, *(mp.nstr(x, 4) for x in (mp.mpf(a) ** -1.5, mp.sqrt(mp.pi * a), mp.sqrt(mp.pi / a), e["mcc"],
                                                  e["BCC"] - e["mcc"], e["FCC"] - e["mcc"])))
    gain = lambda a: w(LAT["BCC"], a) - w(LAT["mcc"], a)
    best = max((gain(mp.mpf(x) / 1000), x / 1000) for x in range(10745, 12750, 5))
    print("   a_c =", mp.nstr(mp.findroot(gain, (10.7, 10.8)), 8), "; largest gain", mp.nstr(best[0], 4), "at a =", best[1],
          "; for A1 = 1 eV:", mp.nstr(best[0] / mp.mpf("8.617333e-5"), 3), "K")
    print("   beyond the grid: gain < w(BCC), which decreases with a; w(BCC) at a = 12.5:", mp.nstr(w(LAT["BCC"], 12.5), 3))
    print("3. strip at u = 1 and amplitude tolerance at rho*, Bain arc with 101 values of c/a")
    grid = [1 + (S2 - 1) * i / 100 for i in range(101)]
    arc = [pair(g, 4, 8) for g in grid]
    inside = lambda a, r, u: 0 < min(range(101), key=lambda i: w(arc[i], a, r, u)) < 100
    for a in (11, 16, 24, 40):
        edges = []
        for f, hi in ((lambda x: (1 + x, 1), mp.mpf("0.06")), (lambda x: (1, mp.mpf(10) ** x), mp.mpf(3))):
            lo = mp.mpf(0)
            for _ in range(12):
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if inside(a, *f(mid)) else (lo, mid)
            edges.append(lo)
        r = 1 + edges[0]
        print("  ", a, "density", mp.nstr(1 / r, 6), mp.nstr(r, 6), " width in spacing", mp.nstr(r ** (mp.mpf(2) / 3) - 1, 3),
              " amplitude factor", mp.nstr(mp.mpf(10) ** edges[1], 4))
    print("4. small ratios, u = 1, direct sums of the pair potential; energies per particle / A1 relative to BCC")
    cub = {k: (np.array(basis(g).tolist(), dtype=float), [np.zeros(3)]) for k, g in GAMMA.items()}
    for a in (3, 6):
        for r in (0.9, 1.0, 1.1):
            e = {k: direct(*v, a, r) for k, v in cub.items()}
            h = min(direct(*hcp(x), a, r) for x in np.linspace(0.95, 1.05, 21))
            print(f"   a = {a}, rho/rho* = {r}: FCC {e['FCC'] - e['BCC']:+.2e} (dual sum {float(w(LAT['FCC'], a, r) - w(LAT['BCC'], a, r)):+.2e}), "
                  f"mcc {e['mcc'] - e['BCC']:+.2e}, hcp (c/a relaxed) {h - e['BCC']:+.2e}")
    print("5. whole density range, u = 1, Bain arc (42 values): first density of each phase, as log(rho/rho*)/log(a)")
    pts = np.array(list(itertools.product(range(-9, 10), repeat=3)))
    sides = []
    for g in np.linspace(1, math.sqrt(2), 42):
        b = np.array(basis(mp.mpf(g)).tolist(), dtype=float)
        sides.append([np.sort(((pts @ m) ** 2).sum(1))[1:400] for m in (b, np.linalg.inv(b).T)])
    part = lambda t, p, q: np.exp(-math.pi * t * p).sum() if t >= 1 else t ** -1.5 * np.exp(-math.pi / t * q).sum()
    for a in (3, 16):
        seq: list = []
        for x in np.linspace(-2.2, 2.2, 89):
            f = a ** (2 * x / 3)
            e = [part(a / f, p, q) + a ** -1.5 * part(1 / (a * f), p, q) for p, q in sides]
            i = int(np.argmin(e))
            k = "BCC" if i == 0 else "FCC" if i == 41 else "BCT"
            if not seq or seq[-1][0] != k:
                seq.append((k, round(float(x), 2)))
        print("  ", a, seq)
    print("6. a = 11, rho*, u = 1: direct sum of the pair potential over |y|^2 < 360, BCC - mcc per particle")
    en, fl = {}, {}
    for k in ("BCC", "mcc"):
        c2 = (2 / GAMMA[k]) ** (mp.mpf(2) / 3) / 4                     # points (h, k, l) A/2, same parity, l scaled by c/a
        n, count = 60, {}
        for h, j, l in itertools.product(range(-n, n + 1), repeat=3):
            if (h - j) % 2 == 0 == (h - l) % 2 and h * h + j * j + l * l < 1300:
                count[(h * h + j * j, l * l)] = count.get((h * h + j * j, l * l), 0) + 1
        sh = [(c2 * (p + GAMMA[k] ** 2 * z), m) for (p, z), m in count.items() if p + z]
        sh = [(x, m) for x, m in sh if x < 360]
        en[k] = mp.fsum(m * (mp.exp(-11 * mp.pi * x) + mp.mpf(11) ** -1.5 * mp.exp(-mp.pi * x / 11)) for x, m in sh) / 2
        fl[k] = sum(m * (math.exp(-11 * math.pi * float(x)) + 11 ** -1.5 * math.exp(-math.pi * float(x) / 11)) for x, m in sh) / 2
    print("   40 digits:", mp.nstr(en["BCC"] - en["mcc"], 5), "; double precision:", fl["BCC"] - fl["mcc"])
