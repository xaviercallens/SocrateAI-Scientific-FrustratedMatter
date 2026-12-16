"""P5 common definitions (Arb). Everything is at density one (v0 = 1) on the self-dual curve u = 1, for
f_a(r^2) = exp(-pi a r^2) + a^(-3/2) exp(-pi r^2 / a), energy per particle as in F12-H3 (pair sum, no factor 1/2):
   E_L(v) = 1/v - a^(-3/2) + m_L(v),  m_L(v) = theta_L(a v^(2/3)) - 1 + (theta_{L*}(a v^(-2/3)) - 1)/v.
At v = 1:  m_FCC(1) = m_BCC(1) = S(a) := (theta_FCC(a) - 1) + (theta_BCC(a) - 1),  m_mcc(1) = 2 (theta_mcc(a) - 1),
           D(a) = S(a) - m_mcc(1)  (F9-H2's D), and the derivatives (F12-H3 formula)
   m_L'(1) = (2/3) a theta_L'(a) - (theta_{L*}(a) - 1) - (2/3) a theta_{L*}'(a).
Isoduality of mcc gives m_mcc'(1) = -(theta_mcc(a) - 1) = -m_mcc(1)/2.

Tangent-line lemma used here (general a; F12-H3 Lemma 1 with c = m_mcc(1), sigma = m_mcc(1)/2, i.e. the tangent of
E_mcc at v = 1):  l(v) = E_mcc(1) + E_mcc'(1)(v - 1).  For L in {FCC, BCC}, on |t| <= delta (t = v - 1), by convexity
of m_L near 1 (Lemma 2 generalised, valid for a >= 10):
   E_L(v) - l(v) >= t^2/(1+delta) + beta_L t + D(a) >= D(a) - beta_L^2 (1+delta)/4,
   beta_L := m_L'(1) - m_mcc'(1) = m_L'(1) + m_mcc(1)/2.
Hence the certified margin  eta(a) := D(a) - max_L beta_L^2 (1+delta)/4.  If eta > 0 and the far-region conditions hold,
every FCC/BCC (and mcc) mixture of mean volume 1 has energy >= E_mcc(1) + eta (for FCC/BCC-only mixtures) and
>= E_mcc(1) (mixtures that also use mcc at other densities).
"""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "from_FO"))
from flint import arb, ctx
import arbtheta as T          # copied unchanged from FO F12_tropical/H3 (sha256 in LOG.md)
ctx.prec = 300
PI = arb.pi()
LAT = T.LAT
FCC, BCC, MCC = LAT["FCC"], LAT["BCC"], LAT["mcc"]
NB = arb(3) / 4 * arb(2).root(3) ** 2       # minimal norm of BCC (8 vectors)
NF = arb(2).root(3)                         # minimal norm of FCC (12 vectors)
NM = (1 + arb(2).sqrt()) / 2                # minimal norm of mcc (8 vectors)

def th(s, L):  return T.theta_m1(s, *L)     # theta_L(s) - 1
def dth(s, L): return T.dtheta(s, *L)       # theta_L'(s) (negative)

def parts(a):
    """Return dict of Arb enclosures at scale a (a may be a ball)."""
    a = arb(a)
    tF, tB, tM = th(a, FCC), th(a, BCC), th(a, MCC)
    dF, dB, dM = dth(a, FCC), dth(a, BCC), dth(a, MCC)
    S = tF + tB
    mM = 2 * tM
    D = S - mM
    mpF = arb(2) / 3 * a * dF - tB - arb(2) / 3 * a * dB       # FCC* = BCC
    mpB = arb(2) / 3 * a * dB - tF - arb(2) / 3 * a * dF
    betaF = mpF + mM / 2
    betaB = mpB + mM / 2
    Dp = dF + dB - 2 * dM                                       # D'(a)
    return dict(a=a, tF=tF, tB=tB, tM=tM, S=S, mM=mM, D=D, mpF=mpF, mpB=mpB,
                betaF=betaF, betaB=betaB, Dp=Dp)

def beta2max(p):
    """Rigorous upper bound (as an exact arb point) of max(betaF^2, betaB^2)."""
    return arb(max_upper(p["betaF"] ** 2, p["betaB"] ** 2))

def max_upper(x, y):
    ux, uy = x.upper(), y.upper()
    return ux if ux >= uy else uy

def eta(p, delta):
    return p["D"] - beta2max(p) * (1 + arb(delta)) / 4

def far_ok(p, delta):
    """Far-region conditions of the tangent-line lemma, with c = m_mcc(1), sigma = m_mcc(1)/2 > 0 and the extra
    margin eta (for the strict FCC/BCC statement we need E_L - l >= eta also for |t| >= delta):
       t >= delta:  t^2/v + sigma t - c >= delta^2/(1+delta) - c         (t^2/v increasing in v > 1, sigma > 0)
       t <= -delta: t^2/v + sigma t - c >= delta (delta - sigma) - c     (v < 1, |t| >= delta > sigma)
    and we require both >= |eta| upper bound (eta <= D <= S)."""
    delta = arb(delta); c = p["mM"]; sig = p["mM"] / 2
    need = c + p["S"]                                           # c + upper bound of eta
    r1 = delta ** 2 / (1 + delta) - need
    r2 = delta * (delta - sig) - need
    return bool(r1 > 0 and r2 > 0 and delta > sig)

def convex_ok(a, vmax=2):
    """Lemma 2 generalised: for L in {FCC, BCC, mcc}, m_L convex on (0, vmax] if y_min = pi a N(L*) vmax^(-2/3) >= 9/2.
    Dual minimal norms: FCC* = BCC: NB; BCC* = FCC: NF; mcc* = mcc: NM. The smallest is NB."""
    y = PI * arb(arb(a).lower()) * NB / arb(vmax).root(3) ** 2
    return bool(y > arb(9) / 2)

def m_at(a, L, Ls, v):
    """m_L(v) for a lattice L (A, C) with dual Ls."""
    v = arb(v); a = arb(a)
    return th(a * v.root(3) ** 2, L) + th(a / v.root(3) ** 2, Ls) / v

def chord_gap(a, s):
    """(E_FCC(1-s) + E_BCC(1+s))/2 - E_mcc(1) = s^2/(1-s^2) + (m_FCC(1-s) + m_BCC(1+s))/2 - m_mcc(1).
    Negative => that FCC/BCC coexistence (half/half, mean volume 1) is below mcc at density one."""
    a = arb(a); s = arb(s)
    return s * s / (1 - s * s) + (m_at(a, FCC, BCC, 1 - s) + m_at(a, BCC, FCC, 1 + s)) / 2 - 2 * th(a, MCC)

def chord_gap_da(a, s):
    """d/da of chord_gap at fixed s: d/da theta(a w) = w theta'(a w)."""
    a = arb(a); s = arb(s)
    out = arb(0)
    for (L, Ls, v) in ((FCC, BCC, 1 - s), (BCC, FCC, 1 + s)):
        v = arb(v); w = v.root(3) ** 2
        out += (w * dth(a * w, L) + dth(a / w, Ls) / w / v) / 2
    return out - 2 * dth(a, MCC)

def s(x, d=20):
    return x.str(d, radius=True)

def eta_FB(p, delta):
    """F12-H3 Theorem 1 form (sigma = -(m_FCC'(1) + m_BCC'(1))/2 = S/2, symmetric b = (m_FCC' - m_BCC')/2):
    env_FB(1) - E_mcc(1) >= S - b^2 (1+delta)/4 - m_mcc(1) = D - b^2 (1+delta)/4.  Sharp against the chord."""
    b = (p["mpF"] - p["mpB"]) / 2
    return p["D"] - b * b * (1 + arb(delta)) / 4

def far_ok_FB(p, delta):
    """Far conditions for the F12-H3 form: c = S - b^2(1+delta)/4 <= S, sigma = S/2 > 0."""
    delta = arb(delta); c = p["S"]; sig = p["S"] / 2
    return bool(delta ** 2 / (1 + delta) - c > 0 and delta * (delta - sig) - c > 0 and delta > sig)
