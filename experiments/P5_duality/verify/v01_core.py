"""v01 (verifier): independent re-computation with vlib (direct lattice enumeration, duals = inverse Gram).
1. Poisson / duality: theta_G(s) = s^{-3/2} theta_{G^-1}(1/s) for FCC, BCC, mcc at s = 0.7, 1, 1.4;
   theta_{FCC*} = theta_BCC (up to scale), theta_{mcc*} = theta_mcc (isoduality), m_mcc'(1) = -m_mcc(1)/2.
2. Direct-space energy (no Poisson): E_L(1) = sum_{x != 0} f_a(|x|^2) vs 1 - a^{-3/2} + m_L(1) at a = 16 (M large).
3. a = 16 control numbers (T7 / F12-H3): m_FCC(1), m_mcc(1), D.
4. Signs D(a_c_lo) < 0 < D(a_c_hi).
5. Near a_c (my own Arb balls): D', b^2, beta^2 on J1 = [a_c_lo, a_c_hi + 2e-13]; margin at the producer's a_plus
   (mcc-tangent and FCC/BCC forms); chord g(a_minus) < 0 and g' > 0 on [a_c_lo, a_minus] with the producer's s.
6. Exact coexistence threshold a_TS by the Legendre/common-tangent construction (quadratic fit of the two curves
   around v = 1, [X]): must fall inside the producer's bracket (a_minus, a_plus^FB).
Usage: python -I v01_core.py [fault]   fault in {none, drop_beta, bad_mcc, dual_sign, shift_aminus}"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vlib import *
from fractions import Fraction as Fr
t0 = time.time()
fault = sys.argv[1] if len(sys.argv) > 1 else "none"
ctx.prec = 400
mdl = Model(M=8, mcc_C=(arb(2) * (1 + arb("1e-9")) if fault == "bad_mcc" else None),
            dual_sign=(-1 if fault == "dual_sign" else 1))
L = mdl.L
ok_all = {}
def rep(key, val, txt):
    ok_all[key] = bool(val); print(("PASS " if val else "FAIL ") + key + ": " + txt)

# 1. duality (Poisson) checks, larger box for small s
big = {nm: Lat(nm, L[nm].G, 16) for nm in ("FCC", "BCC", "mcc")}
bigd = {nm: Lat(nm + "*", L[nm + "*"].G, 16) for nm in ("FCC", "BCC", "mcc")}
worst = arb(0)
for nm in ("FCC", "BCC", "mcc"):
    for sv in ("0.7", "1", "1.4"):
        s_ = arb(sv)
        lhs = 1 + big[nm].th(s_); rhs = (1 + bigd[nm].th(1 / s_)) / s_ ** arb("1.5")
        worst = max(worst, abs(lhs - rhs).upper())
rep("poisson", worst < arb("1e-45"), "max |theta_G(s) - s^-3/2 theta_G^-1(1/s)| <= %s" % arb(worst).str(3))
d1 = max(abs(L["FCC*"].th(arb(x)) - L["BCC"].th(arb(x))).upper() for x in ("10.7", "16"))
d2 = max(abs(L["mcc*"].th(arb(x)) - L["mcc"].th(arb(x))).upper() for x in ("10.7", "16"))
rep("FCC*=BCC", d1 < arb("1e-80"), "|theta_FCC* - theta_BCC| <= %s" % arb(d1).str(3))
rep("mcc isodual", d2 < arb("1e-80"), "|theta_mcc* - theta_mcc| <= %s" % arb(d2).str(3))
c16 = mdl.core(16)
iso = abs(c16["pM"] + c16["mM"] / 2)
rep("m_mcc'(1) = -m_mcc(1)/2", iso.upper() < arb("1e-60"), "|m_mcc'(1) + m_mcc(1)/2| <= %s" % arb(iso.upper()).str(3))

# 2. direct-space energy at a = 16 (no Poisson), Gaussian tails by the same Lat machinery
a = arb(16)
for nm in ("FCC", "mcc"):
    Ld = Lat(nm, L[nm].G, 56)                    # s = 1/16: c = pi/16*0.2, e^{-c (M+1)^2} ~ 1e-55
    direct = Ld.th(a) + Ld.th(1 / a) / a ** arb("1.5")
    viaP = 1 - 1 / a ** arb("1.5") + mdl.m(nm, a, 1)
    rep("direct energy " + nm, abs(direct - viaP).upper() < arb("1e-40"),
        "E_direct = %s, E_formula = %s" % (direct.str(25), viaP.str(25)))

# 3. a = 16 control
print("a=16: m_FCC(1) =", c16["mF"].str(20), " m_BCC(1) =", c16["mB"].str(20), " m_mcc(1) =", c16["mM"].str(20))
print("a=16: D =", c16["D"].str(20), " (producer / F12-H3: 1.4391083936549192946e-26)")
rep("a16 control", abs(c16["D"] - arb("1.4391083936549192946e-26")) < arb("1e-44") and abs(c16["D"] - c16["DB"]) < arb("1e-60"),
    "D matches T7 to 20 digits and m_FCC(1) = m_BCC(1)")

# 4. a_c bracket
alo = arb("10.74452094275914230141521001577962643713392")
ahi = arb("10.74452094275914230141521001577962643713400")
Dlo, Dhi = mdl.core(alo)["D"], mdl.core(ahi)["D"]
rep("a_c bracket", Dlo < 0 and Dhi > 0, "D(a_c_lo) = %s, D(a_c_hi) = %s" % (Dlo.str(5), Dhi.str(5)))

# 5. near a_c
delta = arb("1e-6")
J1 = alo.union(ahi + arb("2e-13")); J2 = ahi.union(ahi + arb("2e-6"))
cJ1 = mdl.core(J1); cJ2 = mdl.core(J2)
Dp1 = arb(cJ1["Dp"].lower()); Dp2 = arb(cJ2["Dp"].lower())
b2J1 = arb((cJ1["b"] ** 2).upper())
q1 = arb(max((cJ1["betaF"] ** 2).upper(), (cJ1["betaB"] ** 2).upper()))
q2 = arb(max((cJ2["betaF"] ** 2).upper(), (cJ2["betaB"] ** 2).upper()))
if fault == "drop_beta":
    q1 = arb(0); q2 = arb(0); b2J1 = arb(0)
print("J1: D' in", cJ1["Dp"].str(12), " b^2 <=", b2J1.str(12), " max beta^2 <=", q1.str(12))
print("J2: D' in", cJ2["Dp"].str(6), " max beta^2 <=", q2.str(12))
w_plus = arb("1.2304285463710399100e-13")      # producer's a_plus - a_c_hi (mcc-tangent form)
w_plusFB = arb("1.2304285463709985800e-13")    # producer's FCC/BCC form
w_minus = arb("1.2304273e-13") if fault != "shift_aminus" else arb("1.2304274e-13")
lb1 = Dhi + Dp1 * w_plus - q1 * (1 + delta) / 4
lb1FB = Dhi + Dp1 * w_plusFB - b2J1 * (1 + delta) / 4
lb2 = Dhi + Dp2 * arb("2e-13") - q2 * (1 + delta) / 4
rep("margin at a_plus", lb1 > 0 and lb2 > 0 and lb1FB > 0,
    "lower bounds %s (mcc form at a_plus), %s (FB form at a_plus^FB), %s (rest of J2)" % (lb1.str(5), lb1FB.str(5), lb2.str(5)))
# 5b: the lattice-only test at a_c_hi + 1e-14 passes but the chord is below mcc (shows the beta term matters)
s_prod = arb(Fr("3.13964998553513351e-16").numerator) / Fr("3.13964998553513351e-16").denominator
a_minus = ahi + w_minus
gm = mdl.chord(a_minus, s_prod)
gp = mdl.chord_da(alo.union(a_minus), s_prod)
rep("chord window", gm < 0 and gp > 0, "g(a_minus) = %s (producer -1.1672338e-39), g' on [a_c_lo, a_minus] in %s"
    % (gm.str(8), gp.str(8)))
# 5c: soundness cross-check: a certified LOWER bound of env_FB(1) - E_mcc(1) can never exceed an explicit chord (an
# UPPER bound). Test at a_c_hi + 1e-14 and at a_minus with the near-optimal chord s = b(a)/2.
sound = True
for w in ("1e-14", "1.2304273e-13"):
    a_ = ahi + arb(w)
    lb = Dhi + Dp1 * arb(w) - q1 * (1 + delta) / 4
    s_ = arb(mdl.core(a_)["b"].mid()) / 2
    ub = mdl.chord(a_, s_)
    print("  a = a_c_hi + %s: certified lower bound %s <= chord %s : %s" % (w, lb.str(5), ub.str(5), bool(lb.upper() <= ub.lower())))
    sound = sound and bool(lb.upper() <= ub.lower())
rep("lower <= chord", sound, "certified margin lower bound never exceeds an explicit coexistence (catches a dropped beta term)")

# 6. exact common-tangent threshold [X]: quadratic fit of F_L(t) around t = 0 (step h), Legendre construction
ctx.prec = 400
def env_gap(a, h=arb("1e-16")):
    """env_FB(1) - E_mcc(1) from the quadratic models F_L(t) ~ c0 + c1 t + c2 t^2 (cubic error O(t^3) ~ 1e-47)."""
    co = {}
    for nm in ("FCC", "BCC"):
        f0, fp, fm = mdl.Fgap(nm, a, 0), mdl.Fgap(nm, a, h), mdl.Fgap(nm, a, -h)
        co[nm] = (f0.mid(), ((fp - fm) / (2 * h)).mid(), ((fp + fm - 2 * f0) / (2 * h * h)).mid())
    (c0F, c1F, c2F), (c0B, c1B, c2B) = co["FCC"], co["BCC"]
    # h_L(mu) = c0 - (c1 - mu)^2/(4 c2); env(0) = max_mu min(h_F, h_B); with c1F != c1B the max is at h_F = h_B
    rF, rB = c2F.sqrt(), c2B.sqrt()
    # (c1F - mu)/rF = -(c1B - mu)/rB  (opposite-side tangency, mu between c1F and c1B)
    mu = (c1F * rB + c1B * rF) / (rF + rB)
    return min(c0F - (c1F - mu) ** 2 / (4 * c2F), c0B - (c1B - mu) ** 2 / (4 * c2B)), co
x0, x1 = ahi + arb("1.2304e-13"), ahi + arb("1.2305e-13")
g0, _ = env_gap(x0); g1, co = env_gap(x1)
for _ in range(60):
    xm = (x0 + x1) / 2; gmid, _ = env_gap(xm)
    if gmid < 0: x0, g0 = xm, gmid
    else: x1, g1 = xm, gmid
aTS = ((x0 + x1) / 2).mid()
wTS = aTS - ahi
print("exact Maxwell threshold [X]: a_TS = a_c_hi + %s ; quadratic coefficients c2_F = %s, c2_B = %s"
      % (wTS.str(15), co["FCC"][2].str(15), co["BCC"][2].str(15)))
rep("a_TS in bracket", (wTS > w_minus) and (wTS < w_plusFB),
    "a_minus = a_c_hi + %s < a_TS < a_plus^FB = a_c_hi + %s ; a_TS - a_minus = %s, a_plus^FB - a_TS = %s"
    % (w_minus.str(10), w_plusFB.str(15), (wTS - w_minus).str(4), (w_plusFB - wTS).str(4)))
print("fault =", fault, "; checks failed:", [k for k, v in ok_all.items() if not v])
print("time %.1f s" % (time.time() - t0))
