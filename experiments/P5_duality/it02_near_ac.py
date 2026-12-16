"""it02: the window next to a_c (F9-H2 Theorem B bracket).  Produces
 (i)  a_plus  : for every a in [a_plus, a_c_hi + 2e-6], eta(a) > 0 (mcc-tangent form) and eta_FB(a) > 0 is implied;
      a_plusFB: same for the F12-H3 (FCC/BCC-only, sharp) form;
 (ii) a_minus : for every a in [a_c_lo, a_minus], a fixed half/half FCC/BCC chord is strictly below E_mcc(1).
Method: on J = [a_c_lo, a_c_hi + 2e-6] (one Arb ball) enclose D'(a), beta^2 and b^2; D(a) >= D(a_c_hi) + Dp_min (a - a_c_hi)
for a >= a_c_hi (mean value theorem). The chord is covered by mean-value boxes g(a) in g(mid) + g'(box)(a - mid)."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p5lib import *
from fractions import Fraction as Fr
t0 = time.time()
ctx.prec = 400
delta = arb("1e-6")
LO = "10.74452094275914230141521001577962643713392"     # F9-H2 Theorem B bracket of a_c (D(LO) < 0 < D(HI))
HI = "10.74452094275914230141521001577962643713400"
alo, ahi = arb(LO), arb(HI)       # decimal strings -> tiny balls; we only use them through certified signs below
pl, ph = parts(alo), parts(ahi)
print("D(a_c_lo) =", s(pl["D"]), " negative:", pl["D"] < 0)
print("D(a_c_hi) =", s(ph["D"]), " positive:", ph["D"] > 0)
J = alo.union(ahi + arb("2e-6"))
pJ = parts(J)
Dp_min = arb(pJ["Dp"].lower())
B2 = beta2max(pJ)
bJ = (pJ["mpF"] - pJ["mpB"]) / 2
b2 = arb((bJ * bJ).upper())
print("on J: D' in", s(pJ["Dp"], 6), "; beta^2 max <=", B2.str(8), "; b^2 <=", b2.str(8))
print("far_ok on J:", far_ok(pJ, delta), far_ok_FB(pJ, delta), " convex_ok:", convex_ok(J))
# (i) thresholds: need Dp_min (a - ahi) + D(ahi) > beta^2 (1+delta)/4; we ignore D(ahi) > 0 (conservative)
def thresh(q2):
    w = q2 * (1 + delta) / 4 / Dp_min
    wd = Fr(int((w.upper() * arb(10) ** 18).ceil().unique_fmpz()) + 1, 10 ** 18)   # rounded up, 1e-18 steps
    return wd
w_plus = thresh(B2); w_plusFB = thresh(b2)
a_plus = ahi + arb(w_plus.numerator) / w_plus.denominator
a_plusFB = ahi + arb(w_plusFB.numerator) / w_plusFB.denominator
for name, ap, q2 in (("a_plus (mcc-tangent form)", a_plus, B2), ("a_plusFB (FCC/BCC form)", a_plusFB, b2)):
    lb = ph["D"] + Dp_min * (ap - ahi) - q2 * (1 + delta) / 4
    print(name, "= a_c_hi +", (ap - ahi).str(10), "; lower bound of the margin at it:", lb.str(6), " > 0:", lb > 0)
    # direct evaluation at the point as a cross-check (not needed for the proof)
    pp = parts(ap)
    print("   direct: eta =", eta(pp, delta).str(6), " eta_FB =", eta_FB(pp, delta).str(6))
# (ii) chord below mcc
pc = parts(ahi)
s0 = float(((pc["mpF"] - pc["mpB"]) / 4).mid())        # optimal half/half chord parameter (float, any value is admissible)
sq = arb(Fr(s0).limit_denominator(10 ** 40).numerator) / Fr(s0).limit_denominator(10 ** 40).denominator
print("chord parameter s =", sq.str(15), " (FCC at 1 - s, BCC at 1 + s, weights 1/2)")
print("chord gap at a_c_hi:", chord_gap(ahi, sq).str(8))
wm = Fr(int((0.5 * float(w_plusFB)) * 1e18), 10 ** 18)                 # a_minus = a_c_hi + w_plusFB/2 (rational)
a_minus = ahi + arb(wm.numerator) / wm.denominator
print("a_minus = a_c_hi +", (a_minus - ahi).str(10), " chord gap there:", chord_gap(a_minus, sq).str(8))
# cover [alo, a_minus] by mean-value boxes
lo_end = arb(alo.lower()); hi_end = arb(a_minus.upper())
nb = 64
ok = 0; worst = None
for i in range(nb):
    x0 = lo_end + (hi_end - lo_end) * i / nb; x1 = lo_end + (hi_end - lo_end) * (i + 1) / nb
    mid = (x0 + x1) / 2; box = x0.union(x1)
    g = chord_gap(mid, sq) + chord_gap_da(box, sq) * (box - mid)
    if g < 0: ok += 1
    if worst is None or g.upper() > worst: worst = g.upper()
print("chord cover of [a_c_lo, a_minus]: %d/%d boxes certified negative; largest upper bound %s" % (ok, nb, arb(worst).str(6)))
print("bracket of the FCC/BCC-coexistence threshold: (a_minus, a_plusFB), width", (a_plusFB - a_minus).str(6),
      "; a_plusFB - a_c <=", (a_plusFB - alo).str(6))
print("time %.1f s" % (time.time() - t0))
