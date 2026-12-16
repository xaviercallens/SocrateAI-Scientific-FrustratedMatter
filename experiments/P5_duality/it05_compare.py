"""it05: place the certified F15-N best non-lattice configurations (it05_cert_output.txt, re-run with the copied FO
certifier) against FCC/BCC and the FCC/BCC coexistence envelope, at a = 16, 24, 40 (density one, u = 1).
Order statement: if gap_X := E_X - E_mcc > D(a) = E_FCC(1) - E_mcc(1) = E_BCC(1) - E_mcc(1), then E_X > E_FCC(1) = E_BCC(1)
>= env_FB(1). Also prints the envelope bracket eta_FB <= env_FB(1) - E_mcc(1) <= chord, and the P2-cluster constant
delta_c(a) = -log(m_mcc(1))/(pi a) and the H-sep bound."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p5lib import *
ctx.prec = 300
delta = arb("1e-6")
rows = [json.loads(l) for l in open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "it05_cert_output.txt")) if l.startswith("{")]
for a in (16, 24, 40):
    p = parts(a)
    sq = arb(float(((p["mpF"] - p["mpB"]) / 4).mid()))
    up = chord_gap(a, sq)
    lo = eta_FB(p, delta)
    dc = -(p["mM"]).log() / (PI * a)
    print("a = %d: D = E_FCC - E_mcc = %s ; env_FB(1) - E_mcc(1) in [%s, %s] (lower: tangent lemma, upper: chord s = %s)"
          % (a, p["D"].str(12), lo.str(12), up.str(12), sq.str(6)))
    print("        relative to m_mcc(1): D/m_mcc = %s, (env - E_mcc)/m_mcc >= %s ; Maxwell gain D - (env - E_mcc) <= %s"
          % ((p["D"] / p["mM"]).str(8), (lo / p["mM"]).str(8), (p["D"] - lo).str(4)))
    print("        P2-cluster delta_c(a) = %s ; H-sep: sum lambda_i (v_i - 1)^2/v_i <= m_mcc(1) = %s"
          % (dc.str(12), p["mM"].str(8)))
    for r in rows:
        if int(r["a"]) != a: continue
        g = arb(r["gap"])
        diff = g - p["D"]
        print("        F15-N k=%d: gap_X = %s ; gap_X - D = E_X - E_FCC(1) = %s ; above FCC/BCC (hence above env): %s ; gap_X/D = %s"
              % (r["k"], g.str(10), diff.str(8), bool(diff > 0), (g / p["D"]).str(6)))
