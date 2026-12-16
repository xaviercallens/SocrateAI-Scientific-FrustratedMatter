"""it06: planted controls. Each line marked MUST-FAIL must print certified=False; CONSISTENCY lines must print True."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p5lib import *
import p5lib
ctx.prec = 400
delta = arb("1e-6")
ahi = arb("10.74452094275914230141521001577962643713400")
def cover(lo, hi, cap=400, mutate=None):
    stack = [(arb(lo), arb(hi))]; n = 0; cert = 0; und = 0
    while stack and n < cap:
        x0, x1 = stack.pop(); n += 1
        box = x0.union(x1); mid = (x0 + x1) / 2
        pb, pm = parts(box), parts(mid)
        if mutate: mutate(pb); mutate(pm)
        e = arb((pm["D"] + pb["Dp"] * (box - mid)).lower()) - beta2max(pb) * (1 + delta) / 4
        if e > 0 and far_ok(pb, delta) and convex_ok(box): cert += 1; continue
        if (x1 - x0) < arb("1e-12"): und += 1; continue
        m = (x0 + x1) / 2; stack += [(m, x1), (x0, m)]
    return cert, und + len(stack), n
c, u, n = cover("10.5", "10.74")
print("c1 MUST-FAIL cover of [10.5, 10.74] (below a_c): certified boxes %d, open %d, evals %d -> certified=%s" % (c, u, n, u == 0))
# c2: lattice-only threshold (beta term dropped) would certify a = a_c_hi + 1e-14; the chord shows it is wrong there
a2 = ahi + arb("1e-14"); p = parts(a2)
sq = arb(float(((p["mpF"] - p["mpB"]) / 4).mid()))
print("c2 MUST-FAIL at a = a_c_hi + 1e-14: D > 0 (lattice-only test passes: %s) but eta = %s -> certified=%s; chord gap = %s (< 0: %s)"
      % (p["D"] > 0, eta(p, delta).str(5), eta(p, delta) > 0, chord_gap(a2, sq).str(5), chord_gap(a2, sq) < 0))
# c3: replace mcc by FCC (m_mcc := S): margin must not be positive
p = parts(16); p3 = dict(p); p3["mM"] = p["S"]; p3["D"] = p["S"] - p3["mM"]
p3["betaF"] = p["mpF"] + p3["mM"] / 2; p3["betaB"] = p["mpB"] + p3["mM"] / 2
print("c3 MUST-FAIL a = 16 with mcc replaced by FCC: eta = %s -> certified=%s" % (eta(p3, delta).str(5), eta(p3, delta) > 0))
# c4: delta too small for the far region
print("c4 MUST-FAIL a = 16 with delta = 1e-14: far_ok = %s, far_ok_FB = %s" % (far_ok(p, arb("1e-14")), far_ok_FB(p, arb("1e-14"))))
# c5: tail lemma at A1 = 12 (too small) must fail
A1 = arb(12)
tF, tB, tM = th(A1, FCC), th(A1, BCC), th(A1, MCC); dF, dB = dth(A1, FCC), dth(A1, BCC)
Rm = tM * (PI * A1 * NM).exp(); K = (PI * A1 * NB).exp() * (arb(2) / 3 * (abs(dF) + abs(dB)) + (tF + tB + tM) / A1)
h = 8 - 2 * Rm * (-PI * A1 * (NM - NB)).exp() - (1 + delta) * K * K * A1 * A1 * (-PI * A1 * NB).exp() / 4
print("c5 MUST-FAIL tail lemma at A1 = 12: h = %s -> certified=%s" % (h.str(6), h > 0))
# c6: convexity test must fail for a too small (a = 0.5, y_min < 9/2)
print("c6 MUST-FAIL convex_ok(0.5) = %s" % convex_ok(arb("0.5")))
# consistency: the chord can never go below the tangent-lemma line where eta > 0
for a in ("16", "24", "11"):
    p = parts(arb(a)); sq = arb(float(((p["mpF"] - p["mpB"]) / 4).mid()))
    g = chord_gap(arb(a), sq)
    print("CONSISTENCY a = %s: chord gap %s >= eta_FB %s : %s" % (a, g.str(12), eta_FB(p, delta).str(12), g >= eta_FB(p, delta)))
