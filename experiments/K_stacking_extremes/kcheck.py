"""Track K checks (prereg/K_stacking_extremes.md). Usage: kcheck.py [FAULT]; kcheck.py --all runs the positive
control then every planted fault. Exit code 1 if a check fails. python-flint (Arb) and exact integers only.
Run: <python-flint>/python3 -I experiments/K_stacking_extremes/kcheck.py"""
import math
import subprocess
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "P6_physical_implications" / "verify"))
import klib as K  # noqa: E402
import p6lib as P  # noqa: E402
from flint import arb  # noqa: E402

ARG = sys.argv[1] if len(sys.argv) > 1 else ""
FAULTS = ["no_shift", "rho_swapped", "k1_two_for_three", "k1_no_neighbour_rule", "k1_strict_everywhere"]
if ARG == "--all":
    for f in [""] + FAULTS:
        p = subprocess.run([sys.executable, "-I", __file__, f or "none"], capture_output=True, text=True)
        lines = p.stdout.splitlines()
        bad = [l for l in lines if l.startswith("FAIL")]
        ok = sum(l.startswith("PASS") for l in lines)
        verdict = ("control passes" if not bad and p.returncode == 0 else "CONTROL FAILS") if not f else ("caught" if bad else "MISSED")
        print(f"{f or 'none (positive control)'}: {verdict}; {ok} pass, {len(bad)} fail", flush=True)
        for l in bad[:3]:
            print("     ", l[:170])
        if p.stderr.strip():
            print("      stderr:", p.stderr.strip().splitlines()[-1][:160])
    sys.exit()
FAULT = "" if ARG in ("", "none") else ARG
K.FAULT = FAULT
N_FAIL = 0


def check(label: str, good: bool, detail: str = "") -> None:
    global N_FAIL
    N_FAIL += 0 if good else 1
    print(("PASS " if good else "FAIL ") + label + (" | " + detail if detail else ""), flush=True)


def s(x: arb, n: int = 4) -> str:
    return x.str(n, radius=False)


# ---------------- K1: the two inequalities, exact, every word of period <= 12, x = j/20 ----------------
KMAX, DEN = 60, 20


def k1() -> None:
    """Everything in integers: with S = DEN^(KMAX^2), x^(k^2) S = pw[k] and L rho_k = cnt[k mod L] are integers, so
    L S sum_{k<=KMAX} (rho_k - [d|k]) x^(k^2) is an integer; the tail beyond KMAX is bounded by x^((KMAX+1)^2)/(1 - x^(2 KMAX+3))."""
    periods = range(2, 7) if FAULT == "k1_no_neighbour_rule" else range(2, 13)
    scale = DEN ** (KMAX * KMAX)
    cube_min: tuple[Fraction, str, Fraction] | None = None
    hex_min: tuple[Fraction, str, Fraction] | None = None
    n_words = n_cases = bad1 = bad2 = eq1 = eq2 = 0
    for j in range(1, DEN):
        pw = [j ** (k * k) * DEN ** (KMAX * KMAX - k * k) for k in range(KMAX + 1)]
        x = Fraction(j, DEN)
        tail = x ** ((KMAX + 1) ** 2) / (1 - x ** (2 * KMAX + 3))
        t_int = -((-tail.numerator * scale) // tail.denominator)          # ceil(tail * S)
        three = sum(pw[k] for k in range(1, KMAX + 1) if k % 3 == 0)
        two = sum(pw[k] for k in range(1, KMAX + 1) if k % 2 == 0)
        ref1 = two if FAULT == "k1_two_for_three" else three
        best1: tuple[Fraction, str] | None = None
        best2: tuple[Fraction, str] | None = None
        for period in periods:
            cls = [sum(pw[k] for k in range(1, KMAX + 1) if k % period == c) for c in range(period)]
            for w in K.words(period, neighbours_differ=(FAULT != "k1_no_neighbour_rule")):
                cnt = [sum(1 for i in range(period) if w[i] == w[(i + c) % period]) for c in range(period)]
                srho = sum(cnt[c] * cls[c] for c in range(period))        # L S sum_{1<=k<=KMAX} rho_k x^(k^2)
                d1, d2 = srho - period * ref1, srho - period * two
                cubic = all(w[i] == w[(i + 3) % period] for i in range(period))
                hexa = all(w[i] == w[(i + 2) % period] for i in range(period))
                n_words += 1 if j == 1 else 0
                n_cases += 1
                if cubic and FAULT != "k1_strict_everywhere":
                    eq1 += 1
                    bad1 += 0 if d1 == 0 else 1                           # rho_k = [3|k] for every k: the sum is 0 exactly
                elif d1 - period * t_int > 0:
                    v = Fraction(d1 - period * t_int, period)
                    if best1 is None or v < best1[0]:
                        best1 = (v, K.name(w))
                else:
                    bad1 += 1
                if hexa:
                    eq2 += 1
                    bad2 += 0 if d2 == 0 else 1
                elif d2 + period * t_int < 0:
                    v = Fraction(-d2 - period * t_int, period)
                    if best2 is None or v < best2[0]:
                        best2 = (v, K.name(w))
                else:
                    bad2 += 1
        for best, which in ((best1, 1), (best2, 2)):
            if best is not None:
                val = best[0] / scale / x ** 4
                if which == 1 and (cube_min is None or val < cube_min[0]):
                    cube_min = (val, best[1], x)
                if which == 2 and (hex_min is None or val < hex_min[0]):
                    hex_min = (val, best[1], x)
    check("K1 words of period 2..12 starting AB: count", n_words == 1365 or FAULT == "k1_no_neighbour_rule", f"{n_words} words, {n_cases} cases")
    c, h = cube_min or (Fraction(0), "-", Fraction(0)), hex_min or (Fraction(0), "-", Fraction(0))
    check("K1a sum (rho_k - [3|k]) x^(k^2) > 0 for every non-cubic word, = 0 for the cubic ones", bad1 == 0,
          f"violations {bad1}; cubic cases {eq1}; least value / x^4 >= {float(c[0]):.6f} (word {c[1]}, x = {c[2]})")
    check("K1b sum (rho_k - [2|k]) x^(k^2) < 0 for every non-hexagonal word, = 0 for the hexagonal ones", bad2 == 0,
          f"violations {bad2}; hexagonal cases {eq2}; least |value| / x^4 >= {float(h[0]):.6f} (word {h[1]}, x = {h[2]})")


# ---------------- K2: the layer formula against three independent computations ----------------
IDEAL = (arb(2) / 3).sqrt()


def brute(word: str, t: float, gam: float) -> float:
    """Plain enumeration of the points of a stacking, seen from each layer of a period, averaged."""
    w = K.parse(word)
    n = len(w)
    d = (2 / (3 ** .5 * gam)) ** (1 / 3)
    tot = 0.0
    for i0 in range(n):
        for m in range(-14, 15):
            off = (w[(i0 + m) % n] - w[i0]) % 3
            for i in range(-14, 15):
                for jj in range(-14, 15):
                    x, y = d * (i + jj / 2), d * (jj * 3 ** .5 / 2 + off / 3 ** .5)
                    tot += math.exp(-math.pi * t * (x * x + y * y + (m * d * gam) ** 2))
    return tot / n


def k2() -> None:
    for t in ("1", "0.7", "2.5"):
        a, b = K.theta_stack(K.parse("AB"), arb(t), IDEAL), P.th_hcp(arb(t), IDEAL)
        check(f"K2a theta of AB = th_hcp of p6lib, t = {t}", bool(abs(a - b) < arb(10) ** -100), f"{s(a, 12)}")
        a, b = K.theta_stack(K.parse("ABC"), arb(t), IDEAL), P.th_direct(P.FCC, arb(t))
        check(f"K2b theta of ABC at ideal spacing = theta of FCC (p6lib th_direct), t = {t}", bool(abs(a - b) < arb(10) ** -100), f"{s(a, 12)}")
    for word, gam in (("ABAC", 0.8164965809277260), ("ABCACB", 0.86), ("ABCBCACAB", 0.78)):
        a = float(K.theta_stack(K.parse(word), arb(1), arb(gam)))
        b = brute(word, 1.0, gam)
        check(f"K2c theta of {word} against plain enumeration, t = 1, gam = {gam}", abs(a - b) < 1e-11, f"{a:.12f} vs {b:.12f}")


# ---------------- K3: the order of energies, certified in Arb on a grid ----------------
GRID_A, GRID_R, GRID_U, GRID_G = (3, 6, 16), ("0.5", "0.9", "1.1", "2"), ("0.5", "1", "2"), ("0.92", "1", "1.08")


def k3() -> None:
    ws = [w for period in range(2, 7) for w in K.words(period)]
    hexa, cubic = K.parse("AB"), K.parse("ABC")
    mid = [w for w in ws if not all(w[i] == w[(i + 2) % len(w)] for i in range(len(w)))
           and not all(w[i] == w[(i + 3) % len(w)] for i in range(len(w)))]
    mid.append(K.parse("ABCBCACAB"))
    n_pts = n_bad = 0
    least = None
    for a in GRID_A:
        for r in GRID_R:
            for u in GRID_U:
                for g in GRID_G:
                    gam = IDEAL * arb(g)
                    eh, ec = K.energy(hexa, a, r, gam, u), K.energy(cubic, a, r, gam, u)
                    for w in mid:
                        e = K.energy(w, a, r, gam, u)
                        n_pts += 1
                        if not (bool(eh - e > 0) and bool(e - ec > 0)):
                            n_bad += 1
                        else:
                            rel = min(eh - e, e - ec) / (eh - ec)
                            if least is None or bool(rel < least[0]):
                                least = (rel, K.name(w), a, r, u, g)
    det = f"{len(mid)} intermediate words x {len(GRID_A) * len(GRID_R) * len(GRID_U) * len(GRID_G)} points = {n_pts} cases; not certified: {n_bad}"
    if least:
        det += f"; least gap / (E(AB) - E(ABC)) = {s(least[0], 4)} at {least[1:]}"
    check("K3 E(ABC) < E(s) < E(AB) certified for every intermediate word and grid point", n_bad == 0 and n_pts > 0, det)


# ---------------- K5: the hcp gap of P6 (article value), through this library ----------------
def k5() -> None:
    for a, r, ref in ((3, "1.1", "4.453e-6"), (6, "1.1", "3.555e-10")):
        gap = K.energy(K.parse("AB"), a, r, IDEAL) - K.energy(K.parse("ABC"), a, r, IDEAL)
        p6 = P.w_hcp(a, r, IDEAL) - P.w(P.FCC, a, r)
        check(f"K5 E(AB) - E(ABC) at ideal spacing = hcp - FCC of p6lib, ratio {a}, {r} rho*", bool(abs(gap - p6) < abs(p6) * arb(10) ** -30),
              f"{s(gap, 4)} (P6 VERIFY prints {ref})")
        check(f"K5 its printed value, ratio {a}, {r} rho*", s(gap, 4).replace("e-0", "e-") == ref.replace("e-0", "e-"), s(gap, 4))


# ---------------- K4: outside the hypothesis (a negative second amplitude) the order can reverse ----------------
def k4() -> None:
    hits = []
    for a in (3, 6):
        for r in ("0.9", "1.1"):
            for u in ("-0.5", "-1", "-2"):
                gap = K.energy(K.parse("AB"), a, r, IDEAL, u) - K.energy(K.parse("ABC"), a, r, IDEAL, u)
                if bool(gap < 0):
                    hits.append((a, r, u, s(gap, 3)))
    check("K4 with u < 0 the hexagonal stacking is below the cubic one at least once on the control grid", len(hits) > 0,
          f"{len(hits)} of 12 points: {hits[:4]}")


if __name__ == "__main__":
    k1()
    k2()
    k3()
    k5()
    k4()
    print("K:", "ALL PASS" if N_FAIL == 0 else f"{N_FAIL} FAIL")
    sys.exit(0 if N_FAIL == 0 else 1)
