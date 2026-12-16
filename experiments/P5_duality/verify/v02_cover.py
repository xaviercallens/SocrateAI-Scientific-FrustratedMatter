"""v02 (verifier): independent Arb cover of [a_lo, A1] for the tangent-line margin, and the tail lemma for a >= A1,
with vlib (direct enumeration). On a box X = [x0, x1] with midpoint c:
   D(X) >= D(c) - |D'(X)| (x1 - x0)/2   (mean value),   eta(X) >= D_lo - max(beta_F(X)^2, beta_B(X)^2)(1 + delta)/4,
   far region: delta^2/(1+delta) - m_mcc(1) > m_FCC(1)  and  delta (delta - m_mcc(1)/2) - m_mcc(1) > m_FCC(1)  (>= eta),
   convexity of m_L on (0, 2]: pi a_lo nu 2^{-2/3} > 9/2 with nu a certified lower bound of the dual minimal norms.
Tail lemma (my own derivation, same statement as the producer's): for a >= A1,
   eta(a) >= e^{-pi a N_B} h(a),  h(a) = 8 - 2 R_m(A1) e^{-pi a (N_M - N_B)} - (1+delta) K(A1)^2 a^2 e^{-pi a N_B}/4,
   R_m(a) = (th_mcc(a) - 1) e^{pi a N_M},  K(a) = e^{pi a N_B}[(2/3)(|th_F'| + |th_B'|) + (th_F - 1 + th_B - 1 + th_M - 1)/a].
Usage: python -I v02_cover.py a_lo_offset A1 [cap]     (a_lo = a_c_hi + offset)"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vlib import *
t0 = time.time()
ctx.prec = 300
mdl = Model(M=8); L = mdl.L
delta = arb("1e-6")
ahi = arb("10.74452094275914230141521001577962643713400")
off = arb(sys.argv[1]) if len(sys.argv) > 1 else arb("2e-6")
A1 = arb(sys.argv[2]) if len(sys.argv) > 2 else arb(20)
cap = int(sys.argv[3]) if len(sys.argv) > 3 else 5000
# certified dual minimal norms (box M = 8 contains every n with Q < 0.2 * 81)
nu = min(min(q.lower() for q in L[nm].Q) for nm in ("FCC*", "BCC*", "mcc*"))
assert arb(nu) < arb("0.2") * 81
NB = arb(3) / 4 * arb(2).root(3) ** 2; NM = (1 + arb(2).sqrt()) / 2
print("certified min dual norm nu >=", arb(nu).str(10), " (N_BCC = %s)" % NB.str(10))
def check(x0, x1):
    X = x0.union(x1); c = (x0 + x1) / 2
    cX = mdl.core(X); cc = mdl.core(c)
    Dlo = cc["D"].lower() - (abs(cX["Dp"]) * (x1 - x0) / 2).upper()
    q = max((cX["betaF"] ** 2).upper(), (cX["betaB"] ** 2).upper())
    e = arb(Dlo) - arb(q) * (1 + delta) / 4
    mM, mF = cX["mM"], cX["mF"]
    far = (delta ** 2 / (1 + delta) - mM > mF) and (delta * (delta - mM / 2) - mM > mF) and (delta > mM / 2)
    cvx = PI * arb(X.lower()) * arb(nu) / arb(2).root(3) ** 2 > arb(9) / 2
    return bool(e > 0 and far and cvx), e
start = ahi + off
stack = [(start, A1)]; ncert = nund = neval = 0; minrel = None
while stack and neval < cap:
    x0, x1 = stack.pop(); ok, e = check(x0, x1); neval += 1
    if ok:
        ncert += 1; continue
    if (x1 - x0) < arb("1e-25"):
        nund += 1; continue
    m = (x0 + x1) / 2; stack += [(m, x1), (x0, m)]
print("cover [a_c_hi + %s, %s]: %d boxes certified, %d undecided, %d still open, %d evaluations -> covered = %s"
      % (off.str(5), A1.str(5), ncert, nund, len(stack), neval, nund == 0 and not stack))
tF, tB, tM = L["FCC"].th(A1), L["BCC"].th(A1), L["mcc"].th(A1)
dF, dB = L["FCC"].dth(A1), L["BCC"].dth(A1)
Rm = tM * (PI * A1 * NM).exp()
K = (PI * A1 * NB).exp() * (arb(2) / 3 * (abs(dF) + abs(dB)) + (tF + tB + tM) / A1)
h = 8 - 2 * Rm * (-PI * A1 * (NM - NB)).exp() - (1 + delta) * K * K * A1 * A1 * (-PI * A1 * NB).exp() / 4
cA = mdl.core(A1)
farA = (delta ** 2 / (1 + delta) - cA["mM"] > cA["mF"]) and (delta * (delta - cA["mM"] / 2) - cA["mM"] > cA["mF"])
print("tail lemma at A1 = %s: R_m = %s, K = %s, h(A1) = %s > 0: %s; A1 > 2/(pi N_B): %s; far at A1: %s"
      % (A1.str(5), Rm.str(10), K.str(10), h.str(10), h > 0, A1 > 2 / (PI * NB), farA))
# sanity: direct point evaluations of eta beyond A1 (not needed for the proof)
bad = []
for av in ("20", "25", "30", "50", "80", "120", "200"):
    c = mdl.core(arb(av)); q = max((c["betaF"] ** 2).upper(), (c["betaB"] ** 2).upper())
    e = c["D"] - arb(q) * (1 + delta) / 4
    if not (e > 0): bad.append(av)
print("point checks eta > 0 at a = 20..200 (7 points): failures", bad)
print("time %.1f s" % (time.time() - t0))
