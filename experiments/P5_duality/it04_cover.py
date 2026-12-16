"""it04: H-curve on [a_c_hi + 2e-6, A1] by adaptive ball cover in a, and the tail lemma for a >= A1.
On a box [x0, x1]: D(box) is enclosed by the mean-value form D(mid) + D'(box)(box - mid); beta^2 directly on the box;
certified if  D_lower - max beta_L^2 (1 + delta)/4 > 0, far_ok and convex_ok hold on the box (else bisect).
Tail lemma (a >= A1), [C] monotonicity + [B] constants at A1:
  R_m(a) = (theta_mcc(a) - 1) e^{pi a N_M} decreasing;  K(a) = e^{pi a N_B} [ (2/3)(|theta_FCC'| + |theta_BCC'|)
  + (theta_FCC - 1 + theta_BCC - 1 + theta_mcc - 1)/a ] decreasing (every |x|^2 >= N_B in FCC, BCC, mcc);
  D(a) >= e^{-pi a N_B} (8 - 2 R_m(A1) e^{-pi a (N_M - N_B)}),  |beta_L(a)| <= a K(A1) e^{-pi a N_B},
  so eta(a) >= e^{-pi a N_B} h(a), h(a) = 8 - 2 R_m(A1) e^{-pi a (N_M - N_B)} - (1+delta) K(A1)^2 a^2 e^{-pi a N_B}/4,
  h increasing on [A1, inf) (a^2 e^{-pi a N_B} decreasing for a > 2/(pi N_B)); certify h(A1) > 0.
  Far conditions and convexity are monotone in a (S, m_mcc decreasing; y increasing): checked at A1."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p5lib import *
t0 = time.time()
ctx.prec = 300
delta = arb("1e-6")
ahi = arb("10.74452094275914230141521001577962643713400")
A1 = arb(sys.argv[1]) if len(sys.argv) > 1 else arb(20)
start = ahi + arb("2e-6")
def check(x0, x1):
    box = x0.union(x1); mid = (x0 + x1) / 2
    pb = parts(box); pm = parts(mid)
    Dlb = (pm["D"] + pb["Dp"] * (box - mid)).lower()
    e = arb(Dlb) - beta2max(pb) * (1 + delta) / 4
    return (e > 0) and far_ok(pb, delta) and far_ok_FB(pb, delta) and convex_ok(box), e
stack = [(start, A1)]
ncert = 0; nfail = 0; neval = 0; worst_rel = None; widths = []
while stack:
    x0, x1 = stack.pop()
    ok, e = check(x0, x1); neval += 1
    if ok:
        ncert += 1; widths.append(float((x1 - x0).mid()))
        continue
    if (x1 - x0) < arb("1e-30"):
        nfail += 1; print("UNDECIDED box", x0.str(20), x1.str(20)); continue
    m = (x0 + x1) / 2
    stack.append((m, x1)); stack.append((x0, m))
    if neval > 200000: print("eval cap"); break
print("cover of [a_c_hi + 2e-6, %s]: %d boxes certified, %d undecided, %d evaluations; smallest box %.3e, largest %.3e"
      % (A1.str(5), ncert, nfail, neval, min(widths), max(widths)))
# tail lemma
tF, tB, tM = th(A1, FCC), th(A1, BCC), th(A1, MCC)
dF, dB = dth(A1, FCC), dth(A1, BCC)
Rm = tM * (PI * A1 * NM).exp()
K = (PI * A1 * NB).exp() * (arb(2) / 3 * (abs(dF) + abs(dB)) + (tF + tB + tM) / A1)
h = 8 - 2 * Rm * (-PI * A1 * (NM - NB)).exp() - (1 + delta) * K * K * A1 * A1 * (-PI * A1 * NB).exp() / 4
pA = parts(A1)
print("tail lemma at A1 =", A1.str(5), ": R_m =", Rm.str(10), " K =", K.str(10), " h(A1) =", h.str(10), " > 0:", h > 0,
      "; A1 > 2/(pi N_B):", A1 > 2 / (PI * NB), "; far_ok:", far_ok(pA, delta), far_ok_FB(pA, delta), "; convex:", convex_ok(A1))
print("time %.1f s" % (time.time() - t0))
