"""Track E, enclosure controls added after the cross-family verification (its mutants 2 and 3 passed controls.py).
E1 the box enclosure `hull` contains the point values of x^(-a) Gamma(a, x), including around a = 0;
E2 Z on a box contains Z at points of the box;
E3 Madelung constants with a tolerance tied to the accuracy of the reference (5e-15, not 1e-9);
E4 two wrong evaluators must now be caught: point value instead of the box enclosure (by E1), shells 8 to 60 deleted (by E3).
Exit code 0 only if every line behaves as stated. Written with AI assistance."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, ctx
import sign_real_axis as S
ok = True
def line(name, cond, text):
    global ok; ok &= bool(cond); print(("PASS  " if cond else "FAIL  ") + name + ": " + text, flush=True)
pi = arb.pi()
def box(lo, hi): return (arb(lo) + arb(hi)) / 2 + arb(0, 1) * (arb(hi) - arb(lo)) / 2
def e1(h):
    bad = 0; n = 0
    for x in (pi, 8 * pi, pi / 4, 60 * pi):
        for lo, hi in (("-0.005", "0.005"), ("0.5", "0.51"), ("-1", "-0.99"), ("1.3", "1.300001"), ("-0.4", "0.6")):
            b = box(lo, hi); enc = h(x, b)
            for k in range(5):
                a = arb(lo) + (arb(hi) - arb(lo)) * k / 4
                if a.contains(0): a = arb(0)
                v = x ** (-a) * x.gamma_upper(a); n += 1
                if not enc.contains(v): bad += 1
    return bad, n
bad, n = e1(S.hull)
line("E1 hull contains point values", bad == 0, f"{n} points, {bad} outside")
for cr, top in (("nacl", 224), ("cscl", 231), ("zns", 220)):
    Z = S.Zfun(cr); bad = 0; n = 0
    for i in range(51, top, 9):
        b = box(arb(i) / 100, arb(i + 1) / 100); zb = Z(b)
        for k in range(3):
            n += 1
            if not zb.contains(Z(arb(i) / 100 + arb(k) / 200)): bad += 1
    line(f"E2 box contains points {cr}", bad == 0, f"{n} points, {bad} outside")
half = arb(1) / 2
REF = [("nacl", "1.7475645946331822", arb(1)), ("cscl", "1.76267477307099", arb(3).sqrt()), ("zns", "1.63805505338879", arb(3).sqrt())]
for cr, ref, fac in REF:
    gap = abs(-fac * S.Zfun(cr)(half) - arb(ref)).upper()
    line(f"E3 Madelung {cr}, tight", gap < arb("5e-15"), f"gap <= {gap.str(3)} (tolerance 5e-15)")
def point_hull(x, a): lo = a.lower(); return x ** (-lo) * x.gamma_upper(lo)
bad, n = e1(point_hull)
line("E4a wrong evaluator (point instead of box) is caught by E1", bad > 0, f"{bad} of {n} points outside")
caught = 0
for cr, ref, fac in REF:
    Z = S.Zfun(cr)
    for k in range(8, len(Z.a)): Z.a[k] = 0
    gap = abs(-fac * Z(half) - arb(ref)).lower()
    caught += gap > arb("5e-15")
line("E4b wrong evaluator (shells 8 to 60 deleted) is caught by E3", caught == 3, f"caught for {caught} of 3 crystals")
print("ENCLOSURE CONTROLS", "AS EXPECTED" if ok else "UNEXPECTED"); sys.exit(0 if ok else 1)
