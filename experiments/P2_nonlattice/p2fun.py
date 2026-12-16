"""P2: region-B functions written for any number type (arb or Dual), and a branch and bound over angle boxes with the
centered (mean-value) form  f(box) in f(c) + sum_k df/du_k(box) (u_k - c_k)  (forward-mode gradient over Arb balls).

Angles u = (th/pi, ph/pi, ps/pi); q_hat = (sin th cos ph, sin th sin ph, cos th), w = cos ps e1 + sin ps e2 (frame()).
Symmetry: for a lattice whose point group contains 4/mmm about z (m.c.c. and simple cubic do), every function here
is invariant under (q_hat, w) -> (g q_hat, g w), so q_hat may be restricted to th in [0, pi/2], ph in [0, pi/4]
(a fundamental domain of 4/mmm on the sphere); ps runs over [0, pi] (w and -w give the same value).

Bounds (all smooth in the angles; see p2arb.py for Lemmas S, Q, Q'):
 psi_inner (0 < r <= rho):  w^T R w / r^2 >= sum_xi 4pi^2 e_xi (xi.w)^2 [2 pi^2 a^2 e^{-pi a rho^2} (xi.qh)^2 - pi a]
     + sum_l e_l [ 4pi^2 a^2 (l.w)^2 (2pi^2 (l.qh)^2 - (2pi)^4 rho^2 (l.qh)^4 / 24) - 4 pi^3 a (l.qh)^2 ] - tails
     (1 - cos x >= x^2/2 - x^4/24 for all x; 1 - cos x <= x^2/2; c cosh s - 1 >= c s^2/2 - pi a r^2).
 shell_T (r1 <= r <= r2): w^T R w >= sum_xi 4pi^2 e_xi (xi.w)^2 (e^{-pi a r2^2} cosh(2 pi a r1 xi.qh) - 1)
     + sum_{l: 4pi^2 r2^2 |l|^2 <= 6} e_l 4pi^2 a^2 (l.w)^2 g(4 pi^2 r1^2 (l.qh)^2)   [g(y) = y/2 - y^2/24, increasing on [0,6]]
     - sum_l e_l 2 pi a M_l,  M_l = 2 pi^2 r2^2 (l.qh)^2 if 2 pi^2 r2^2 |l|^2 <= 2 else 2;  minus tails.
 shell_AX: exact A = u^T R u and X = w^T R u (Lemma S) with r as the ball [r1, r2].
 shell condition (Lemma Q'): Lam + A > 0 and (Lam + A) T - X^2 > 0, Lam = 4 pi^2 r1^2 e^{-pi a r2^2}.
"""
from flint import arb
import p2arb as P
from p2arb import PI, iv

class Dual:
    __slots__ = ("v", "g")
    def __init__(self, v, g):
        self.v = v; self.g = g
    @staticmethod
    def lift(x):
        return x if isinstance(x, Dual) else Dual(x if isinstance(x, arb) else arb(x), None)
    def _gg(self, o, f):
        if self.g is None and o.g is None: return None
        if self.g is None: return [f(None, b) for b in o.g]
        if o.g is None: return [f(a_, None) for a_ in self.g]
        return [f(a_, b) for a_, b in zip(self.g, o.g)]
    def __add__(self, o):
        o = Dual.lift(o)
        return Dual(self.v + o.v, self._gg(o, lambda x, y: (x if x is not None else 0) + (y if y is not None else 0)))
    __radd__ = __add__
    def __neg__(self):
        return Dual(-self.v, None if self.g is None else [-x for x in self.g])
    def __sub__(self, o):
        return self + (-Dual.lift(o))
    def __rsub__(self, o):
        return Dual.lift(o) + (-self)
    def __mul__(self, o):
        o = Dual.lift(o)
        sv, ov = self.v, o.v
        return Dual(sv * ov, self._gg(o, lambda x, y: (x * ov if x is not None else 0) + (sv * y if y is not None else 0)))
    __rmul__ = __mul__
    def __truediv__(self, o):
        assert not isinstance(o, Dual)
        return self * (1 / arb(o) if not isinstance(o, arb) else 1 / o)
    def __pow__(self, n):
        assert n == 2
        return self * self
    def _f(self, fv, dv):
        return Dual(fv, None if self.g is None else [dv * x for x in self.g])
    def sin(self): return self._f(self.v.sin(), self.v.cos())
    def cos(self): return self._f(self.v.cos(), -self.v.sin())
    def exp(self):
        e = self.v.exp(); return self._f(e, e)
    def cosh(self): return self._f(self.v.cosh(), self.v.sinh())
    def sinh(self): return self._f(self.v.sinh(), self.v.cosh())

def fn(x, name):
    return getattr(x, name)()

def dot(x, y):
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]

def frame(u):
    th, ph, ps = (PI * x for x in u)
    st, ct = fn(th, "sin"), fn(th, "cos"); sp, cp = fn(ph, "sin"), fn(ph, "cos"); ss, cs = fn(ps, "sin"), fn(ps, "cos")
    qh = [st * cp, st * sp, ct]
    e1 = [ct * cp, ct * sp, -st]; e2 = [-sp, cp, arb(0) * cp]
    w = [cs * e1[i] + ss * e2[i] for i in range(3)]
    return qh, w

class Region:
    def __init__(self, T):
        self.T = T; a = T.a; self.a = a
        self.eX = [(x, x2, (-PI * a * x2).exp()) for x, x2, _ in T.X]
        self.eL = [(l, l2, (-PI * a * l2).exp()) for l, l2, _ in T.L]

    def psi_inner(self, qh, w, rho, narrow_sign=1):
        a = self.a; rho = arb(rho); cfac = (-PI * a * rho ** 2).exp()
        v = arb(0)
        for x, x2, e in self.eX:
            xw = dot(x, w); xq = dot(x, qh)
            v = v + (4 * PI ** 2 * e) * (xw * xw) * ((2 * PI ** 2 * a ** 2 * cfac) * (xq * xq) - PI * a)
        for l, l2, e in self.eL:
            lq = dot(l, qh); lw = dot(l, w); lq2 = lq * lq
            pos = (2 * PI ** 2) * lq2 - ((2 * PI) ** 4 * rho ** 2 / 24) * (lq2 * lq2)
            if narrow_sign > 0:
                v = v + e * ((4 * PI ** 2 * a ** 2) * (lw * lw) * pos - (4 * PI ** 3 * a) * lq2)
            else:   # planted control: Phi_n -> -Phi_n: (1-cos)(-A + 2 pi a) >= -A x^2/2 + 2 pi a (x^2/2 - x^4/24)
                v = v + e * (-(4 * PI ** 2 * a ** 2) * (lw * lw) * (2 * PI ** 2) * lq2 + (2 * PI * a) * pos)
        T = self.T
        v = v - (4 * PI ** 3 * a * (T.tail(T.nuX, 1, 1, T.R2) + T.tail(T.nuL, 1, 1, T.R2)))
        return v

    def shell_F(self, qh, w, r1, r2, lam, tl):
        a = self.a; r1a = arb(r1); r2a = arb(r2)
        cfac = (-PI * a * r2a ** 2).exp()
        Tw = arb(0)
        for x, x2, e in self.eX:
            xw = dot(x, w); xq = dot(x, qh)
            Tw = Tw + (4 * PI ** 2 * e) * (xw * xw) * (cfac * fn((2 * PI * a * r1a) * xq, "cosh") - 1)
        for l, l2, e in self.eL:
            lq = dot(l, qh); lw = dot(l, w); lq2 = lq * lq
            if (4 * PI ** 2 * r2a ** 2 * l2).upper() <= 6:
                y = (4 * PI ** 2 * r1a ** 2) * lq2
                Tw = Tw + (e * 4 * PI ** 2 * a ** 2) * (lw * lw) * (y / 2 - (y * y) / 24)
            if (2 * PI ** 2 * r2a ** 2 * l2).upper() <= 2:
                Tw = Tw - (e * 2 * PI * a * 2 * PI ** 2 * r2a ** 2) * lq2
            else:
                Tw = Tw - e * 2 * PI * a * 2
        T = self.T
        Tw = Tw - (4 * PI ** 2 * T.tail(T.nuX, 1, 1, T.R2) + 4 * PI * a * T.tail(T.nuL, 1, 0, T.R2))
        r = iv(r1, r2); c = (-PI * a * r ** 2).exp()
        A = arb(0); X = arb(0)
        for x, x2, e in self.eX:
            xu = dot(x, qh); xw = dot(x, w)
            s = (2 * PI * a) * r * xu; ch = fn(s, "cosh"); sh = fn(s, "sinh")
            A = A + (4 * PI ** 2 * e) * (xu * xu * (c * ch - 1) - 2 * r * c * xu * sh + (r * r * c) * ch)
            X = X + (4 * PI ** 2 * e) * xw * (xu * (c * ch - 1) - (r * c) * sh)
        for l, l2, e in self.eL:
            lu = dot(l, qh); lw = dot(l, w)
            omc = 1 - fn((2 * PI) * r * lu, "cos")
            A = A + e * omc * ((4 * PI ** 2 * a ** 2) * lu * lu - 2 * PI * a)
            X = X + (e * 4 * PI ** 2 * a ** 2) * omc * lw * lu
        A = A + arb(0, tl); X = X + arb(0, tl)
        return Tw, (lam + A), X

def _val(d):
    return d.v if isinstance(d, Dual) else d

def bnb(evalf, dom, init, max_boxes, min_width=2.0 ** -14):
    """evalf(u, mode) -> Arb ball of the target at angle balls u (mode 'point' with exact centres, 'dual' with Dual
    inputs carrying the gradient). Certify > 0 on dom = [(lo, hi)] * 3 (units of pi). Lower bound on a box =
    max(naive, centered)."""
    stack = []
    import itertools
    for idx in itertools.product(*[range(n) for n in init]):
        stack.append(tuple((dom[k][0] + (dom[k][1] - dom[k][0]) * idx[k] / init[k],
                            dom[k][0] + (dom[k][1] - dom[k][0]) * (idx[k] + 1) / init[k]) for k in range(3)))
    nb = 0; minlow = None; failing = []
    while stack:
        box = stack.pop(); nb += 1
        if nb > max_boxes:
            return dict(certified=False, boxes=nb, min_lower=minlow, failing=failing, reason="max_boxes")
        c = [arb((lo + hi) / 2) for lo, hi in box]
        fc = evalf(c, "point")
        ok = fc > 0
        if ok:
            ub = [iv(lo, hi) for lo, hi in box]
            du = [Dual(ub[k], [arb(1) if j == k else arb(0) for j in range(3)]) for k in range(3)]
            fd = evalf(du, "dual")
            naive = fd.v
            cent = fc
            for k in range(3):
                cent = cent + fd.g[k] * arb(0, (box[k][1] - box[k][0]) / 2)
            low = naive.lower() if naive.lower() > cent.lower() else cent.lower()
            ok = low > 0
        if ok:
            if minlow is None or low < minlow:
                minlow = low
            continue
        widths = [hi - lo for lo, hi in box]
        d = max(range(3), key=lambda k: widths[k])
        if widths[d] < min_width or fc < 0:
            failing.append((box, fc.str(5)))
            if len(failing) > 10:
                return dict(certified=False, boxes=nb, min_lower=minlow, failing=failing, reason="failing boxes")
            continue
        lo, hi = box[d]; mid = (lo + hi) / 2
        for part in ((lo, mid), (mid, hi)):
            nbx = list(box); nbx[d] = part; stack.append(tuple(nbx))
    return dict(certified=not failing, boxes=nb, min_lower=minlow, failing=failing, reason="done")

# ---------------- inner ball as a 2x2 matrix over q_hat boxes (2D branch and bound) ----------------
def frame2(u2):
    th, ph = (PI * x for x in u2)
    st, ct = th.sin(), th.cos(); sp, cp = ph.sin(), ph.cos()
    return [st * cp, st * sp, ct], [ct * cp, ct * sp, -st], [-sp, cp, arb(0)]

def inner_M2(RG, qh, e1, e2, rho, narrow_sign=1):
    """Psi_rho(qh, w) = w^T M(qh) w - tl |w|^2 (same terms as psi_inner); returns the 2x2 matrix [e_i^T M e_j] - tl I."""
    a = RG.a; rho = arb(rho); cfac = (-PI * a * rho ** 2).exp()
    m11 = arb(0); m12 = arb(0); m22 = arb(0)
    for x, x2, e in RG.eX:
        xq = dot(x, qh); c = 4 * PI ** 2 * e * (2 * PI ** 2 * a ** 2 * cfac * xq * xq - PI * a)
        x1 = dot(x, e1); x2_ = dot(x, e2)
        m11 += c * x1 * x1; m12 += c * x1 * x2_; m22 += c * x2_ * x2_
    for l, l2, e in RG.eL:
        lq = dot(l, qh); lq2 = lq * lq; l1 = dot(l, e1); l2_ = dot(l, e2)
        pos = 2 * PI ** 2 * lq2 - (2 * PI) ** 4 * rho ** 2 / 24 * lq2 * lq2
        if narrow_sign > 0:
            c = e * 4 * PI ** 2 * a ** 2 * pos; d = -e * 4 * PI ** 3 * a * lq2
        else:
            c = -e * 4 * PI ** 2 * a ** 2 * 2 * PI ** 2 * lq2; d = e * 2 * PI * a * pos
        m11 += c * l1 * l1 + d; m12 += c * l1 * l2_; m22 += c * l2_ * l2_ + d
    T = RG.T
    tl = 4 * PI ** 3 * a * (T.tail(T.nuX, 1, 1, T.R2) + T.tail(T.nuL, 1, 1, T.R2))
    return m11 - tl, m12, m22 - tl

def bnb2(RG, rho, dom, init, max_boxes, narrow_sign=1, min_width=2.0 ** -16):
    """Certify lambda_min(M2(qh)) > 0 for qh over dom (2D, units of pi); returns the certified lower bound
    min over boxes of det / tr (<= lambda_min of a positive definite 2x2)."""
    import itertools
    stack = []
    for idx in itertools.product(*[range(n) for n in init]):
        stack.append(tuple((dom[k][0] + (dom[k][1] - dom[k][0]) * idx[k] / init[k],
                            dom[k][0] + (dom[k][1] - dom[k][0]) * (idx[k] + 1) / init[k]) for k in range(2)))
    nb = 0; minlow = None; failing = []
    while stack:
        box = stack.pop(); nb += 1
        if nb > max_boxes:
            return dict(certified=False, boxes=nb, min_lower=minlow, failing=failing, reason="max_boxes")
        u = [iv(lo, hi) for lo, hi in box]
        m11, m12, m22 = inner_M2(RG, *frame2(u), rho, narrow_sign)
        det = m11 * m22 - m12 * m12; tr = m11 + m22
        if m11 > 0 and det > 0:
            low = det.lower() / tr.upper()
            if minlow is None or low < minlow:
                minlow = low
            continue
        c = [arb((lo + hi) / 2) for lo, hi in box]
        p11, p12, p22 = inner_M2(RG, *frame2(c), rho, narrow_sign)
        widths = [hi - lo for lo, hi in box]
        d = 0 if widths[0] >= widths[1] else 1
        if widths[d] < min_width or p11 < 0 or (p11 * p22 - p12 * p12) < 0:
            failing.append((box, p11.str(5), (p11 * p22 - p12 * p12).str(5)))
            if len(failing) > 10:
                return dict(certified=False, boxes=nb, min_lower=minlow, failing=failing, reason="failing boxes")
            continue
        lo, hi = box[d]; mid = (lo + hi) / 2
        for part in ((lo, mid), (mid, hi)):
            nbx = list(box); nbx[d] = part; stack.append(tuple(nbx))
    return dict(certified=not failing, boxes=nb, min_lower=minlow, failing=failing, reason="done")

# ---------------- shells as 2D branch and bound over q_hat ----------------
def shell_N(RG, r2, tails_only=False):
    """q_hat-independent part of the bound on the small, possibly negative part N of the transverse block on a shell:
    N = -4pi^2 sum_xi e_xi p_xi p_xi^T - 2 pi a sum_l e_l (1 - cos 2 pi q.l) I (+ tails). Here: 4 pi^2 lambda_max(S_0)
    (S_0 = sum_xi e_xi xi xi^T, Gershgorin in Arb) + tails; the narrow part is added per box in shell_box."""
    a = RG.a; T = RG.T
    S = [[arb(0)] * 3 for _ in range(3)]
    for x, x2, e in RG.eX:
        for i in range(3):
            for j in range(3):
                S[i][j] += e * x[i] * x[j]
    g = max((S[i][i] + sum((abs(S[i][j]) for j in range(3) if j != i), arb(0))).upper() for i in range(3))
    if tails_only:
        g = arb(0)
    n = 4 * PI ** 2 * g + 4 * PI ** 2 * T.tail(T.nuX, 1, 1, T.R2) + 4 * PI * a * T.tail(T.nuL, 1, 0, T.R2)
    return n.upper()

def shell_Nnarrow(RG, qh, r2):
    """2 pi a sum_l e_l M_l(qh), M_l = min(2, 2 pi^2 r2^2 (l.qh)^2) >= 1 - cos(2 pi r l.qh) for r <= r2 (ball, upper used)."""
    a = RG.a; r2a = arb(r2); n = arb(0)
    for l, l2, e in RG.eL:
        y = 2 * PI ** 2 * r2a ** 2 * sq2(dot(l, qh))
        M = y if y.upper() <= 2 else arb(2)
        n += 2 * PI * a * e * M
    return n.upper()

def shell_box(RG, qh, e1, e2, r1, r2, lam, Nn, tl):
    """Returns (mu_T lower bound, Lam + A ball, |x|^2 ball) for q = r qh, r in [r1, r2], qh in the box.
    Transverse block on the plane (e1, e2): w^T R w >= w^T (P + M) w with (the shell_T bound of the module docstring)
      P = sum_xi W_xi p p^T, W_xi = 4pi^2 e_xi e^{-pi a r2^2} cosh(2 pi a r1 xi.qh) (PSD, p = (xi.e1, xi.e2)),
      M = -4pi^2 sum_xi e_xi p p^T + sum_l e_l [4pi^2 a^2 g_l l_p l_p^T - 2 pi a M_l I] - Nn I (small, any sign).
    2x2: det(P + M) = det P + sum_k W_k p_k_perp^T M p_k_perp + det M (adj is linear), det P = sum_{k<j} W_k W_j (p_k x p_j)^2,
    so no large quantities cancel; if det > 0 and tr > 0 then lambda_min >= det / tr.
    Cross term: X(w) = x.w with |X(w)|^2 <= |x|^2 = X1^2 + X2^2 (Lemma S, exact formula, r as a ball).
    Lemma Q' then needs (Lam + A) mu_T - |x|^2 > 0 and Lam + A > 0."""
    a = RG.a; r1a = arb(r1); r2a = arb(r2)
    cfac = (-PI * a * r2a ** 2).exp()
    Ws = []; ps = []
    for x, x2, e in RG.eX:
        Ws.append(4 * PI ** 2 * e * cfac * (2 * PI * a * r1a * dot(x, qh)).cosh())
        ps.append((dot(x, e1), dot(x, e2)))
    # small part M (2x2 on the plane): -4pi^2 sum_xi e_xi p p^T + narrow [4pi^2 a^2 g_l (l_p l_p^T) - 2 pi a M_l I] - tails I
    M11 = arb(0); M12 = arb(0); M22 = arb(0)
    for (x, x2, e), (p1, p2) in zip(RG.eX, ps):
        k = 4 * PI ** 2 * e
        M11 -= k * p1 * p1; M12 -= k * p1 * p2; M22 -= k * p2 * p2
    for l, l2, e in RG.eL:
        lq2 = sq2(dot(l, qh)); l1 = dot(l, e1); l2_ = dot(l, e2)
        if (4 * PI ** 2 * r2a ** 2 * l2).upper() <= 6:
            y = 4 * PI ** 2 * r1a ** 2 * lq2
            k = e * 4 * PI ** 2 * a ** 2 * (y / 2 - y * y / 24)
            M11 += k * l1 * l1; M12 += k * l1 * l2_; M22 += k * l2_ * l2_
        y = 2 * PI ** 2 * r2a ** 2 * lq2
        Ml = y if y.upper() <= 2 else arb(2)
        M11 -= 2 * PI * a * e * Ml; M22 -= 2 * PI * a * e * Ml
    M11 -= Nn; M22 -= Nn       # Nn = tails only (shell_N with tails_only=True)
    # det(P + M) = det P + sum_k W_k p_k_perp^T M p_k_perp + det M ; tr = tr P + tr M  (2x2, adj linear)
    det = M11 * M22 - M12 * M12; tr = M11 + M22
    for k in range(len(Ws)):
        p1, p2 = ps[k]
        tr += Ws[k] * (sq2(p1) + sq2(p2))
        det += Ws[k] * (M11 * p2 * p2 - 2 * M12 * p1 * p2 + M22 * p1 * p1)
        for j in range(k + 1, len(Ws)):
            det += Ws[k] * Ws[j] * sq2(ps[k][0] * ps[j][1] - ps[k][1] * ps[j][0])
    muT = (det.lower() / tr.upper()) if (det > 0 and tr > 0) else arb(-1)
    r = iv(r1, r2); c = (-PI * a * r ** 2).exp()
    A = arb(0); X1 = arb(0); X2 = arb(0)
    for x, x2, e in RG.eX:
        xu = dot(x, qh)
        s = 2 * PI * a * r * xu; ch = s.cosh(); sh = s.sinh()
        A += 4 * PI ** 2 * e * (xu * xu * (c * ch - 1) - 2 * r * c * xu * sh + r * r * c * ch)
        k = 4 * PI ** 2 * e * (xu * (c * ch - 1) - r * c * sh)
        X1 += k * dot(x, e1); X2 += k * dot(x, e2)
    for l, l2, e in RG.eL:
        lu = dot(l, qh)
        omc = 1 - (2 * PI * r * lu).cos()
        A += e * omc * (4 * PI ** 2 * a ** 2 * lu * lu - 2 * PI * a)
        k = e * 4 * PI ** 2 * a ** 2 * omc * lu
        X1 += k * dot(l, e1); X2 += k * dot(l, e2)
    A += arb(0, tl); X1 += arb(0, tl); X2 += arb(0, tl)
    return muT, lam + A, sq2(X1) + sq2(X2)

def sq2(x):
    return (x * x).nonnegative_part()

def bnb2_shell(RG, r1, r2, lam, Nn, tl, dom, init, max_boxes, min_width=2.0 ** -16):
    import itertools
    stack = []
    for idx in itertools.product(*[range(n) for n in init]):
        stack.append(tuple((dom[k][0] + (dom[k][1] - dom[k][0]) * idx[k] / init[k],
                            dom[k][0] + (dom[k][1] - dom[k][0]) * (idx[k] + 1) / init[k]) for k in range(2)))
    nb = 0; minlow = None; failing = []
    while stack:
        box = stack.pop(); nb += 1
        if nb > max_boxes:
            return dict(certified=False, boxes=nb, min_lower=minlow, failing=failing, reason="max_boxes")
        u = [iv(lo, hi) for lo, hi in box]
        muT, LA, X2 = shell_box(RG, *frame2(u), r1, r2, lam, Nn, tl)
        F = LA * muT - X2
        if muT > 0 and LA > 0 and F > 0:
            low = muT.lower() if isinstance(muT, arb) else muT
            if minlow is None or low < minlow:
                minlow = low
            continue
        widths = [hi - lo for lo, hi in box]
        d = 0 if widths[0] >= widths[1] else 1
        if widths[d] < min_width:
            failing.append((box, str(muT), F.str(5)))
            if len(failing) > 10:
                return dict(certified=False, boxes=nb, min_lower=minlow, failing=failing, reason="failing boxes")
            continue
        lo, hi = box[d]; mid = (lo + hi) / 2
        for part in ((lo, mid), (mid, hi)):
            nbx = list(box); nbx[d] = part; stack.append(tuple(nbx))
    return dict(certified=not failing, boxes=nb, min_lower=minlow, failing=failing, reason="done")
