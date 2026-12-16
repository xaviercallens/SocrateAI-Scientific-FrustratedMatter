"""P5 verifier library (independent of the producer's p5lib.py and of FO arbtheta.py).
Theta functions by direct enumeration of integer coefficient vectors n in a box |n|_inf <= M for a Gram matrix G,
with an explicit rigorous tail bound; duals are obtained as G^{-1} (no use of FCC* = BCC or of mcc isoduality).

  theta_G(s) - 1 = sum_{n != 0} exp(-pi s n^T G n),   theta_G'(s) = -pi sum n^T G n exp(-pi s n^T G n).
Tail (n outside the box): with lam a certified lower bound of the smallest eigenvalue of G (G - lam I positive definite,
checked by Sylvester minors in Arb) and c = pi s_lo lam,
  sum_{n not in box} exp(-c |n|^2) = T^3 - P^3 <= 3 T^2 (T - P),  T = sum_Z exp(-c k^2) <= 1 + 2 e^-c/(1 - e^-c),
  T - P <= 2 e^{-c (M+1)^2} / (1 - e^{-c (2M+3)}).
For the derivative: x e^{-pi s x} <= e^{-pi s x/2} * 2/(e pi s), so the same bound with c/2 times 2/(e pi s_lo).

Energy (pair sum over x != 0, no factor 1/2, density 1/v, f_a(r^2) = e^{-pi a r^2} + a^{-3/2} e^{-pi r^2/a}):
  E_L(v) = sum_{x in v^{1/3} L, x != 0} f_a(|x|^2) = 1/v - a^{-3/2} + m_L(v),
  m_L(v) = theta_L(a v^{2/3}) - 1 + (theta_{L*}(a v^{-2/3}) - 1)/v      (Poisson, checked numerically in v01)."""
from flint import arb, ctx
import itertools
ctx.prec = 400
PI = arb.pi()
E = arb(1).exp()
LAM = arb("0.2")

def mat_inv(G):
    a, b, c = G[0]; d, e, f = G[1]; g, h, i = G[2]
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    adj = [[e * i - f * h, c * h - b * i, b * f - c * e],
           [f * g - d * i, a * i - c * g, c * d - a * f],
           [d * h - e * g, b * g - a * h, a * e - b * d]]
    return [[adj[r][k] / det for k in range(3)] for r in range(3)], det

def pd_shift_ok(G, lam):
    """Sylvester: all leading minors of G - lam I > 0 (rigorous in Arb)."""
    H = [[G[r][k] - (lam if r == k else 0) for k in range(3)] for r in range(3)]
    m1 = H[0][0]; m2 = H[0][0] * H[1][1] - H[0][1] * H[1][0]
    _, m3 = mat_inv(H)
    return bool(m1 > 0 and m2 > 0 and m3 > 0)

class Lat:
    def __init__(self, name, G, M=8):
        self.name, self.G, self.M = name, G, M
        assert pd_shift_ok(G, LAM), name + ": G - 0.2 I not certified PD"
        Q = []
        for n in itertools.product(range(-M, M + 1), repeat=3):
            if n <= (0, 0, 0):          # keep one of each pair +-n, drop 0
                continue
            q = sum(G[r][k] * n[r] * n[k] for r in range(3) for k in range(3))
            Q.append(q)
        self.Q = Q
        self.det = mat_inv(G)[1]

    def _tail(self, s, half=False):
        slo = arb(arb(s).lower())
        c = PI * slo * LAM
        if half: c = c / 2
        T = 1 + 2 * (-c).exp() / (1 - (-c).exp())
        TP = 2 * (-c * (self.M + 1) ** 2).exp() / (1 - (-c * (2 * self.M + 3)).exp())
        t = 3 * T * T * TP
        if half: t = t * 2 / (E * PI * slo)
        return t

    def th(self, s):
        """theta(s) - 1, enclosure (s may be a ball)."""
        s = arb(s); tot = arb(0)
        for q in self.Q:
            tot += (-PI * s * q).exp()
        t = self._tail(s)
        return 2 * tot + arb(0, t.upper())

    def dth(self, s):
        s = arb(s); tot = arb(0)
        for q in self.Q:
            tot += q * (-PI * s * q).exp()
        t = self._tail(s, half=True)
        return -PI * (2 * tot + arb(0, t.upper()))

def make(M=8):
    c3 = arb(2).root(3)
    # FCC: D3 basis (1,1,0),(1,0,1),(0,1,1) scaled by 2^{-1/3} (covolume 1)
    GF = [[arb(x) / (c3 * c3) for x in row] for row in ([2, 1, 1], [1, 2, 1], [1, 1, 2])]
    # BCC: (1,0,0),(0,1,0),(1/2,1/2,1/2) scaled by 2^{1/3}
    GB = [[arb(x) * c3 * c3 for x in row] for row in ([1, 0, arb(1) / 2], [0, 1, arb(1) / 2], [arb(1) / 2, arb(1) / 2, arb(3) / 4])]
    # mcc: tetragonal body-centred, sides al, al, ga with al^2 = sqrt2, ga^2 = 2 (c/a = 2^{1/4}); covolume al^2 ga / 2 = 1
    A = arb(2).sqrt(); C = arb(2)
    GM = [[A, 0, A / 2], [0, A, A / 2], [A / 2, A / 2, A / 2 + C / 4]]
    L = {}
    for nm, G in (("FCC", GF), ("BCC", GB), ("mcc", GM)):
        Gi, _ = mat_inv(G)
        L[nm] = Lat(nm, G, M)
        L[nm + "*"] = Lat(nm + "*", Gi, M)
    return L

class Model:
    """mcc_scale perturbs the mcc axial ratio (planted fault); dual_sign = -1 plants a Poisson sign error."""
    def __init__(self, M=8, mcc_C=None, dual_sign=1):
        self.L = make(M) if mcc_C is None else None
        if mcc_C is not None:
            self.L = make(M)
            A = 2 / mcc_C.sqrt(); C = mcc_C           # keep covolume one: A sqrt(C)/2 = 1
            GM = [[A, 0, A / 2], [0, A, A / 2], [A / 2, A / 2, A / 2 + C / 4]]
            self.L["mcc"] = Lat("mcc'", GM, M); self.L["mcc*"] = Lat("mcc'*", mat_inv(GM)[0], M)
        self.ds = dual_sign

    def m(self, nm, a, v):
        a = arb(a); v = arb(v); w = v.root(3) ** 2
        return self.L[nm].th(a * w) + self.ds * self.L[nm + "*"].th(a / w) / v

    def dm_da(self, nm, a, v):
        a = arb(a); v = arb(v); w = v.root(3) ** 2
        return w * self.L[nm].dth(a * w) + self.ds * self.L[nm + "*"].dth(a / w) / w / v

    def mprime1(self, nm, a):
        """d/dv m_L(v) at v = 1 (hand derivation): (2/3) a th_L'(a) - (th_{L*}(a) - 1) - (2/3) a th_{L*}'(a)."""
        a = arb(a); L, Ls = self.L[nm], self.L[nm + "*"]
        return arb(2) / 3 * a * L.dth(a) - self.ds * Ls.th(a) - self.ds * arb(2) / 3 * a * Ls.dth(a)

    def core(self, a):
        """Quantities at v = 1: D = m_FCC(1) - m_mcc(1) (= m_BCC(1) - m_mcc(1) checked), D' = dD/da,
        beta_L = m_L'(1) - m_mcc'(1), with m_mcc'(1) computed (not assumed = -m_mcc/2)."""
        a = arb(a)
        mF, mB, mM = self.m("FCC", a, 1), self.m("BCC", a, 1), self.m("mcc", a, 1)
        dF, dB, dM = self.dm_da("FCC", a, 1), self.dm_da("BCC", a, 1), self.dm_da("mcc", a, 1)
        pF, pB, pM = self.mprime1("FCC", a), self.mprime1("BCC", a), self.mprime1("mcc", a)
        return dict(mF=mF, mB=mB, mM=mM, D=mF - mM, DB=mB - mM, Dp=dF - dM, DpB=dB - dM,
                    pF=pF, pB=pB, pM=pM, betaF=pF - pM, betaB=pB - pM, b=(pF - pB) / 2)

    def chord(self, a, s):
        """(E_FCC(1 - s) + E_BCC(1 + s))/2 - E_mcc(1), written as s^2/(1 - s^2) + (m_F(1-s) + m_B(1+s))/2 - m_mcc(1)."""
        a = arb(a); s = arb(s)
        return s * s / (1 - s * s) + (self.m("FCC", a, 1 - s) + self.m("BCC", a, 1 + s)) / 2 - self.m("mcc", a, 1)

    def chord_da(self, a, s):
        a = arb(a); s = arb(s)
        return (self.dm_da("FCC", a, 1 - s) + self.dm_da("BCC", a, 1 + s)) / 2 - self.dm_da("mcc", a, 1)

    def Fgap(self, nm, a, t):
        """E_L(1+t) - E_mcc(1) + t  ( = t^2/(1+t) + m_L(1+t) - m_mcc(1) ); affine in t subtracted, envelope-invariant."""
        t = arb(t)
        return t * t / (1 + t) + self.m(nm, a, 1 + t) - self.m("mcc", a, 1)
