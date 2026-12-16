"""it01: control (reproduce F12-H3 / T7 at a = 16) and the margin eta(a) of the tangent-line lemma at sample a."""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from p5lib import *
import h3lib as H                                   # copied unchanged from FO F12_tropical/H3
t0 = time.time()
delta = arb("1e-6")
# Control 1: F12-H3 numbers at a = 16
p = parts(16)
print("control a=16: m_FCC(1) =", s(p["S"]), " (F12-H3: 8.5669713648808339075e-26)")
print("control a=16: m_mcc(1) =", s(p["mM"]), " (F12-H3: 7.127862971225914612907561e-26)")
print("control a=16: D = E_FCC(1) - E_mcc(1) =", s(p["D"]), " (F12-H3: 1.439108393654919294637407e-26)")
print("control a=16: m_FCC'(1) =", s(p["mpF"]), " h3lib:", s(H.dm1("FCC", 16)))
print("control a=16: m_BCC'(1) =", s(p["mpB"]), " h3lib:", s(H.dm1("BCC", 16)))
print("control a=16: m_mcc'(1) via h3lib =", s(H.dm1("mcc", 16)), " vs -m_mcc/2 =", s(-p["mM"] / 2))
# F12-H3 Theorem 1 margin with its own sigma (c - m_mcc)
sig = -(p["mpF"] + p["mpB"]) / 2
bF, bB = p["mpF"] + sig, p["mpB"] + sig
c = min(p["S"] - bF ** 2 * (1 + delta) / 4, p["S"] - bB ** 2 * (1 + delta) / 4, key=lambda x: x.lower())
print("control a=16: F12-H3 Thm 1 margin c - m_mcc =", s(c - p["mM"]), " (F12-H3: 1.43910839365491929463717e-26)")
print()
print("a | D(a) | beta^2max | eta(a) = D - beta^2 (1+delta)/4 | eta/D | far_ok | convex_ok")
for a in ["10.5", "10.7445209427591", "10.75", "11", "12", "16", "24", "40", "64", "100"]:
    p = parts(arb(a))
    e = eta(p, delta)
    print(a, "|", p["D"].str(8), "|", beta2max(p).str(5), "|", e.str(12), "|", (e / p["D"]).str(12) if p["D"] != 0 else "-",
          "|", far_ok(p, delta), "|", convex_ok(a))
print("time %.1f s" % (time.time() - t0))
