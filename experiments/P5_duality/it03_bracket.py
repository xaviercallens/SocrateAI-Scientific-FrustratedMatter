"""it03: sharp bracket of the coexistence threshold next to a_c.
Two balls:  J1 = [a_c_lo, a_c_hi + 2e-13] (sharp D', beta^2, b^2),  J2 = [a_c_hi, a_c_hi + 2e-6] (wide).
(i)  For a in [a_plus, a_c_hi + 2e-13]: margin >= D(a_c_hi) + Dp_min(J1) (a - a_c_hi) - q2(J1)(1+delta)/4 > 0, evaluated at a_plus.
     For a in [a_c_hi + 2e-13, a_c_hi + 2e-6]: margin >= D(a_c_hi) + Dp_min(J2) * 2e-13 - q2(J2)(1+delta)/4 > 0.
     (q2 = max beta_L^2 for the mcc-tangent form, b^2 for the FCC/BCC form; both done.)
(ii) Chord g(a) = chord_gap(a, s) at a fixed s: g' > 0 on [a_c_lo, a_minus] (one ball) and g(a_minus) < 0, hence g < 0 on
     the whole of [a_c_lo, a_minus]."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p5lib import *
from fractions import Fraction as Fr
t0 = time.time()
ctx.prec = 400
delta = arb("1e-6")
alo = arb("10.74452094275914230141521001577962643713392")
ahi = arb("10.74452094275914230141521001577962643713400")
ph = parts(ahi); assert ph["D"] > 0 and parts(alo)["D"] < 0
def rat(x, den=10 ** 20):
    """Exact decimal floor(x * den)/den (it03 first run had a bug here: reduced numerator over unreduced den)."""
    return arb(int((x * den).floor().unique_fmpz())) / den
def rat_up(x, den=10 ** 30):
    """Exact decimal ceil(upper(x) * den)/den >= x (second it03 run floored w and lost the safety factor)."""
    return arb(int((arb(x.upper()) * den).ceil().unique_fmpz())) / den
J1 = alo.union(ahi + arb("2e-13")); J2 = ahi.union(ahi + arb("2e-6"))
p1, p2 = parts(J1), parts(J2)
for nm, p in (("J1", p1), ("J2", p2)):
    print(nm, ": D' in", p["Dp"].str(12), " beta^2max <=", beta2max(p).str(10),
          " far_ok:", far_ok(p, delta), far_ok_FB(p, delta), " convex:", convex_ok(p["a"]))
res = {}
for form, q2f in (("mcc-tangent", lambda p: beta2max(p)), ("FCC/BCC", lambda p: arb((((p["mpF"] - p["mpB"]) / 2) ** 2).upper()))):
    q1, q2 = q2f(p1), q2f(p2)
    Dp1 = arb(p1["Dp"].lower()); Dp2 = arb(p2["Dp"].lower())
    wstar = q1 * (1 + delta) / 4 / Dp1                  # exact zero of the linear lower bound (ignoring D(a_c_hi) > 0)
    w = rat_up(arb(wstar.upper()) * (1 + arb("1e-9")))   # a little above, as an exact decimal
    lb1 = ph["D"] + Dp1 * w - q1 * (1 + delta) / 4
    lb2 = ph["D"] + Dp2 * arb("2e-13") - q2 * (1 + delta) / 4
    print(form, ": a_plus = a_c_hi +", w.str(20), "; margin lower bounds", lb1.str(5), lb2.str(5), " both > 0:", lb1 > 0 and lb2 > 0)
    res[form] = w
# (ii) chord
s0 = Fr(float(((ph["mpF"] - ph["mpB"]) / 4).mid())).limit_denominator(10 ** 40)
sq = arb(s0.numerator) / s0.denominator
wm = rat(res["FCC/BCC"] * arb("0.999999"))
a_minus = ahi + wm
box = alo.union(a_minus)
gp = chord_gap_da(box, sq)
gm = chord_gap(a_minus, sq)
print("chord s =", sq.str(18), "; g' on [a_c_lo, a_minus] in", gp.str(8), " > 0:", gp > 0)
print("a_minus = a_c_hi +", wm.str(20), "; g(a_minus) =", gm.str(8), " < 0:", gm < 0)
wp = res["FCC/BCC"]
print("BRACKET: the FCC/BCC-coexistence threshold a_TS (E_mcc(1) = env_FB(1)) satisfies a_c_hi +", wm.str(12),
      "< a_TS < a_c_hi +", wp.str(12), "; relative width", ((wp - wm) / wp).str(4))
print("a_plus (mcc-tangent form, used for the curve statement) = a_c_hi +", res["mcc-tangent"].str(20))
print("time %.1f s" % (time.time() - t0))
