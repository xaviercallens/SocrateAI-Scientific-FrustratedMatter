"""P2 library (Arb, python-flint): rigorous lower bounds for the dynamical matrix of a covolume-one Bravais lattice
L for f_a(r^2) = e^{-pi a r^2} + a^{-3/2} e^{-pi r^2/a}, on the WHOLE Brillouin zone.

D(q) = sum_{l != 0} Phi(l) (1 - cos 2 pi q.l)  (Phi = Hessian of x -> f_a(|x|^2)); narrow part in real space, wide part
by Poisson (covolume one, f-hat of the wide Gaussian = e^{-pi a |xi|^2}):
  D(q) = D_n(q) + 4 pi^2 [ sum_{xi in L*} h(xi - q) - sum_{xi != 0} h(xi) ],   h(y) = y y^T e^{-pi a |y|^2}.
(Same formula as FO F15-N phonon.py, copied in from_FO/.)

Lemma S (split, exact). D(q) = 4 pi^2 e^{-pi a |q|^2} q q^T + R(q), and pairing +-xi,
  R(q) = D_n(q) + 4 pi^2 sum_{xi != 0} e^{-pi a|xi|^2} [ xi xi^T (c cosh s - 1) - (xi q^T + q xi^T) c sinh s + q q^T c cosh s ],
  c = e^{-pi a |q|^2}, s = 2 pi a xi.q.  For w perp q:
  w^T R w = sum_{l != 0} e^{-pi a|l|^2} (1 - cos 2 pi q.l)(4 pi^2 a^2 (l.w)^2 - 2 pi a) + 4 pi^2 sum_{xi != 0} e^{-pi a|xi|^2} (xi.w)^2 (c cosh s - 1).
Lemma Q (2x2 Schur). u unit, D = Lam u u^T + R, ||R|| <= K, w^T R w >= mu |w|^2 for w perp u. If Lam > K and
  (Lam - K) mu > K^2 then D > 0.  (v = alpha u + w: v^T D v >= alpha^2 (Lam - K) - 2|alpha||w| K + mu |w|^2.)
Region B, inner ball 0 < r = |q| <= rho: w^T R w >= r^2 Psi_rho(qh, w) (psi_inner), ||R|| <= r^2 K_in, Lam >= 4 pi^2 r^2 e^{-pi a rho^2}.
  Uses c cosh s - 1 >= c s^2/2 - pi a r^2, c >= e^{-pi a rho^2}; 1 - cos x >= max(0, x^2/2 - x^4/24); 1 - cos x <= x^2/2.
Region B, shell r1 <= r <= r2: w^T R w >= LB(qh, w) (shell_lb), using cosh(s) >= cosh(2 pi a r1 xi.qh), c >= e^{-pi a r2^2},
  1 - cos x in [m, M] (m = x1^2/2 - x1^4/24 if x2^2 <= 6 else 0; M = min(2, x2^2/2)).
Region A (any q): D(q) >= 4 pi^2 G_F(q) - eps I, G_F = sum_{xi in F} h(xi - q) (any finite F; the other dual terms are PSD
  and dropped), eps = 4 pi a (theta_L(a) - 1) + 4 pi^2 tr S_0 (narrow: D_n >= -2 pi a sum e^{-pi a|l|^2}(1 - cos) I since
  the l l^T parts are PSD with positive weights; S_0 = sum_{xi != 0} h(xi) <= tr S_0 I). lambda_min(G) >= det(G) / e2(G)
  with Cauchy-Binet: det G = sum_{i<j<k} w_i w_j w_k det(y_i, y_j, y_k)^2, e2(G) = sum_{i<j} w_i w_j |y_i x y_j|^2.
Tails: sums are truncated at |x|^2 < R2; dropped terms are bounded with a packing count (balls of radius sqrt(nu)/2
around lattice points are disjoint, nu = certified minimal norm): #{x : |x| < r} <= ((r + rho0)/rho0)^3.
"""
import itertools, math
from flint import arb, ctx

ctx.prec = 128
PI = arb.pi()

def iv(lo, hi):
    """Exact ball [lo, hi] for Python floats that are dyadic (bisection endpoints)."""
    return arb((lo + hi) / 2) + arb(0, (hi - lo) / 2)

def sq(x):
    return (x * x).nonnegative_part()

def dot(x, y):
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]

def cross(x, y):
    return [x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]]

def det3(M):
    a, b, c = M[0]; d, e, f = M[1]; g, h, i = M[2]
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)

def inv3(M):
    a, b, c = M[0]; d, e, f = M[1]; g, h, i = M[2]
    det = det3(M)
    adj = [[e * i - f * h, c * h - b * i, b * f - c * e],
           [f * g - d * i, a * i - c * g, c * d - a * f],
           [d * h - e * g, b * g - a * h, a * e - b * d]]
    return [[adj[r][s] / det for s in range(3)] for r in range(3)]

def vec(n, M):
    return [sum((M[i][c] * n[i] for i in range(3)), arb(0)) for c in range(3)]

def mcc_basis():
    S2 = arb(2).sqrt(); A4 = S2.sqrt()
    return [[A4, arb(0), arb(0)], [arb(0), A4, arb(0)], [A4 / 2, A4 / 2, S2 / 2]]

def sc_basis():
    return [[arb(1), arb(0), arb(0)], [arb(0), arb(1), arb(0)], [arb(0), arb(0), arb(1)]]

class Lat:
    """Covolume-one lattice: enumerations of L and L* below R2 (complete), certified minimal norms."""
    def __init__(self, B, a, R2=3.5, R2A=11.0):
        self.a = arb(a); self.B = B
        d = det3(B)
        assert abs(float(d.mid()) - 1) < 1e-12 and d.rad() < 1e-20, "covolume must be one"
        Binv = inv3(B)
        self.BS = [[Binv[c][r] for c in range(3)] for r in range(3)]
        self.R2 = R2; self.R2A = R2A
        self.L = self._enum(self.B, R2)
        self.X = self._enum(self.BS, R2)
        self.XA = self._enum(self.BS, R2A, keep_zero=True)
        self.nuL = min(p[1] for p in self.L).lower(); self.nuX = min(p[1] for p in self.X).lower()

    @staticmethod
    def _enum(M, R2, keep_zero=False):
        # box from |n_c| <= R |row c of M^{-T}|, i.e. columns of M^{-1}: n = x M^{-1}
        Mi = inv3(M)
        R = math.sqrt(R2)
        box = [int(math.ceil(R * math.sqrt(sum(float(Mi[r][c].mid()) ** 2 for r in range(3))))) + 1 for c in range(3)]
        out = []
        for n in itertools.product(*[range(-b, b + 1) for b in box]):
            if not any(n) and not keep_zero:
                continue
            x = vec(n, M); x2 = dot(x, x)
            if x2.upper() < R2 or (not any(n)):
                out.append((x, x2, n))
            elif x2.lower() < R2:
                raise RuntimeError("undecided enumeration boundary")
        return out

    def tail(self, nu, kappa, p, R2):
        """Upper bound of sum_{x in lattice, |x|^2 >= R2} (|x|^2)^p e^{-kappa pi a |x|^2} (packing count, rho0 = sqrt(nu)/2)."""
        rho0 = nu.sqrt() / 2; tot = arb(0)
        for j in range(400):
            r2 = arb(R2 + j + 1)
            cnt = ((r2.sqrt() + rho0) / rho0) ** 3
            tot += cnt * (-kappa * PI * self.a * arb(R2 + j)).exp() * r2 ** p
        return tot.upper()

    # ---------------- region A ----------------
    def eps(self):
        a = self.a
        th = sum(((-PI * a * x2).exp() for _, x2, _ in self.L), arb(0)) + self.tail(self.nuL, 1, 0, self.R2)
        tr = sum((x2 * (-PI * a * x2).exp() for _, x2, _ in self.X), arb(0)) + self.tail(self.nuX, 1, 1, self.R2)
        return (4 * PI * a * th + 4 * PI ** 2 * tr).upper()

    def eps_parts(self):
        """Box-independent part of eps: 4 pi^2 lambda_max(S_0) (Gershgorin in Arb) + 4 pi^2 tail of tr S_0
        + narrow tail 4 pi a sum_{|l|^2 >= R2} e_l."""
        a = self.a
        S = [[arb(0)] * 3 for _ in range(3)]
        for x, x2, _ in self.X:
            e = (-PI * a * x2).exp()
            for i in range(3):
                for j in range(3):
                    S[i][j] += e * x[i] * x[j]
        g = max((S[i][i] + sum((abs(S[i][j]) for j in range(3) if j != i), arb(0))).upper() for i in range(3))
        return (4 * PI ** 2 * (g + self.tail(self.nuX, 1, 1, self.R2)) + 4 * PI * a * self.tail(self.nuL, 1, 0, self.R2)).upper()

    def eps_box(self, Q, eps0):
        """eps(Q) = eps0 + 2 pi a sum_{|l|^2 < R2} e_l (1 - cos 2 pi q.l), upper bound over the box Q:
        D_n(q) >= -2 pi a sum_l e_l (1 - cos 2 pi q.l) I (the l l^T parts are PSD with weights >= 0)."""
        a = self.a; n = arb(0)
        for l, l2, _ in self.L:
            n += (-PI * a * l2).exp() * (1 - (2 * PI * dot(Q, l)).cos())
        return (eps0 + 2 * PI * a * n).upper()

    def regionA(self, Q, F, eps_hi):
        """Q: Arb 3-vector (box). F: list of dual vectors (Arb). Returns (certified?, log10 margin estimate)."""
        a = self.a
        Y = [[f[c] - Q[c] for c in range(3)] for f in F]
        # monotone endpoint weights (every factor below is >= 0): W_lo = e^{-pi a |y|^2_up}, W_hi = e^{-pi a |y|^2_lo}
        n2 = [dot(y, y) for y in Y]
        Wl = [(-PI * a * x.upper()).exp().lower() for x in n2]
        Wh = [(-PI * a * x.nonnegative_part().lower()).exp().upper() for x in n2]
        num = arb(0); den = arb(0)
        m = len(F)
        for i, j, k in itertools.combinations(range(m), 3):
            num += Wl[i] * Wl[j] * Wl[k] * sq(det3([Y[i], Y[j], Y[k]])).lower()
        for i, j in itertools.combinations(range(m), 2):
            cr = cross(Y[i], Y[j])
            den += Wh[i] * Wh[j] * (sq(cr[0]) + sq(cr[1]) + sq(cr[2])).upper()
        lhs = 4 * PI ** 2 * num.lower(); rhs = eps_hi * den.upper()
        ok = (lhs - rhs) > 0
        return ok, (float((lhs / rhs).log().mid()) / math.log(10) if (lhs > 0 and rhs > 0) else -99.0)

    # ---------------- region B ----------------
    def psi_inner(self, qh, w, rho, narrow_sign=1):
        a = self.a; rho = arb(rho)
        cfac = (-PI * a * rho ** 2).exp()
        v = arb(0)
        for x, x2, _ in self.X:
            v += 4 * PI ** 2 * (-PI * a * x2).exp() * sq(dot(x, w)) * (2 * PI ** 2 * a ** 2 * cfac * sq(dot(x, qh)) - PI * a)
        for l, l2, _ in self.L:
            lq2 = sq(dot(l, qh)); e = (-PI * a * l2).exp()
            pos = 4 * PI ** 2 * lq2 * (arb(0.5) - 4 * PI ** 2 * rho ** 2 * lq2 / 24).nonnegative_part()
            if narrow_sign > 0:
                v += e * (4 * PI ** 2 * a ** 2 * sq(dot(l, w)) * pos - 4 * PI ** 3 * a * lq2)
            else:   # planted control: Phi_n -> -Phi_n, i.e. (1-cos)(-A + 2 pi a); lower bound -A x^2/2 + 2 pi a * pos
                v += e * (-4 * PI ** 2 * a ** 2 * sq(dot(l, w)) * 4 * PI ** 2 * lq2 / 2 + 2 * PI * a * pos)
        v -= 4 * PI ** 3 * a * (self.tail(self.nuX, 1, 1, self.R2) + self.tail(self.nuL, 1, 1, self.R2))
        return v

    def K_inner(self, rho):
        """||R(q)|| <= r^2 K_in for 0 < r <= rho (crude). Tail: for |x|^2 >= R2 the cosh factor is <= e^{2 pi a |x| rho}
        <= e^{(2 rho / sqrt(R2)) pi a |x|^2}; polynomial factors bounded by (|x|^2)^2 * const."""
        a = self.a; rho = arb(rho); K = arb(0)
        for l, l2, _ in self.L:
            K += (-PI * a * l2).exp() * (4 * PI ** 2 * a ** 2 * l2 + 2 * PI * a) * 2 * PI ** 2 * l2
        for x, x2, _ in self.X:
            nx = x2.sqrt(); C = (2 * PI * a * nx * rho).cosh()
            K += 4 * PI ** 2 * (-PI * a * x2).exp() * (x2 * (PI * a + 2 * PI ** 2 * a ** 2 * x2 * C) + 4 * PI * a * x2 * C + C)
        kap = 1 - 2 * float(rho.upper()) / math.sqrt(self.R2) - 1e-9
        const = 4 * PI ** 2 * a ** 2 + 2 * PI * a + 4 * PI ** 2 * (PI * a + 2 * PI ** 2 * a ** 2 + 4 * PI * a + 1)
        K += const * 2 * PI ** 2 * (self.tail(self.nuL, 1, 2, self.R2) + self.tail(self.nuX, kap, 2, self.R2) * 2)
        return K

    def shell_lb(self, qh, w, r1, r2):
        a = self.a; r1 = arb(r1); r2 = arb(r2)
        cfac = (-PI * a * r2 ** 2).exp()
        v = arb(0)
        for x, x2, _ in self.X:
            v += 4 * PI ** 2 * (-PI * a * x2).exp() * sq(dot(x, w)) * (cfac * (2 * PI * a * r1 * dot(x, qh)).cosh() - 1)
        for l, l2, _ in self.L:
            lq2 = sq(dot(l, qh)); e = (-PI * a * l2).exp()
            x1s = 4 * PI ** 2 * r1 ** 2 * lq2; x2s = 4 * PI ** 2 * r2 ** 2 * lq2
            m = (x1s / 2 - x1s ** 2 / 24) if x2s.upper() <= 6 else arb(0)
            M = x2s / 2 if x2s.upper() <= 2 else arb(2)
            v += e * (4 * PI ** 2 * a ** 2 * sq(dot(l, w)) * m - 2 * PI * a * M)
        v -= 4 * PI ** 2 * self.tail(self.nuX, 1, 1, self.R2) + 4 * PI * a * self.tail(self.nuL, 1, 0, self.R2)
        return v

    def shell_AX(self, qh, w, r1, r2, tl):
        """Enclosures (balls) of A = u^T R(q) u and X = w^T R(q) u over q = r qh, r in [r1, r2] (r as a ball), from the
        exact Lemma S formula; tl = rigorous bound of the dropped tails (added as radius).
        Lemma Q' (per direction): for unit v = cos(al) u + sin(al) w, v^T D v = cos^2 (Lam + A) + 2 sin cos X + sin^2 T,
        positive for all al iff Lam + A > 0 and (Lam + A) T > X^2."""
        a = self.a; r = iv(r1, r2)
        c = (-PI * a * r ** 2).exp()
        A = arb(0); X = arb(0)
        for x, x2, _ in self.X:
            e = (-PI * a * x2).exp(); xu = dot(x, qh); xw = dot(x, w)
            s = 2 * PI * a * r * xu; ch = s.cosh(); sh = s.sinh()
            A += 4 * PI ** 2 * e * (xu * xu * (c * ch - 1) - 2 * xu * r * c * sh + r * r * c * ch)
            X += 4 * PI ** 2 * e * xw * (xu * (c * ch - 1) - r * c * sh)
        for l, l2, _ in self.L:
            e = (-PI * a * l2).exp(); lu = dot(l, qh); lw = dot(l, w)
            omc = 1 - (2 * PI * r * lu).cos()
            A += e * omc * (4 * PI ** 2 * a ** 2 * lu * lu - 2 * PI * a)
            X += e * omc * 4 * PI ** 2 * a ** 2 * lw * lu
        return A + arb(0, tl), X + arb(0, tl)

    def shell_tail(self, r2):
        """Bound on the dropped (|x|^2 >= R2) contributions to |A|, |X| (same crude terms as K_shell's tails)."""
        a = self.a
        kap = 1 - 2 * float(r2) / math.sqrt(self.R2) - 1e-9
        return ((4 * PI ** 2 * a ** 2 + 2 * PI * a) * 2 * self.tail(self.nuL, 1, 1, self.R2)
                + 4 * PI ** 2 * 3 * self.tail(self.nuX, kap, 1, self.R2)).upper()

    def K_shell(self, r2):
        a = self.a; r2 = arb(r2); K = arb(0)
        for l, l2, _ in self.L:
            x2s = 4 * PI ** 2 * r2 ** 2 * l2
            M = x2s / 2 if x2s.upper() <= 2 else arb(2)
            K += (-PI * a * l2).exp() * (4 * PI ** 2 * a ** 2 * l2 + 2 * PI * a) * M
        for x, x2, _ in self.X:
            nx = x2.sqrt(); C = (2 * PI * a * nx * r2).cosh()
            K += 4 * PI ** 2 * (-PI * a * x2).exp() * (x2 * C + 2 * nx * r2 * C + r2 ** 2 * C)
        kap = 1 - 2 * float(r2.upper()) / math.sqrt(self.R2) - 1e-9
        K += (4 * PI ** 2 * a ** 2 + 2 * PI * a) * 2 * self.tail(self.nuL, 1, 1, self.R2)
        K += 4 * PI ** 2 * 3 * self.tail(self.nuX, kap, 1, self.R2)
        return K

def frame(u):
    """u = (th/pi, ph/pi, ps/pi) as Arb balls -> (qh, w), orthonormal, w perp qh; covers all such pairs up to w -> -w."""
    th, ph, ps = (PI * x for x in u)
    st, ct = th.sin(), th.cos(); sp, cp = ph.sin(), ph.cos(); ss, cs = ps.sin(), ps.cos()
    qh = [st * cp, st * sp, ct]
    e1 = [ct * cp, ct * sp, -st]; e2 = [-sp, cp, arb(0)]
    w = [cs * e1[i] + ss * e2[i] for i in range(3)]
    return qh, w

def bnb_angles(fun, max_boxes=200000, min_width=2.0 ** -12, init=(4, 8, 4)):
    """Branch and bound over (th/pi, ph/pi, ps/pi) in [0,1] x [0,2] x [0,1]: certify fun(qh, w) > 0.
    Returns dict(certified, boxes, min_lower, failing)."""
    stack = []
    n0 = init
    for i in range(n0[0]):
        for j in range(n0[1]):
            for k in range(n0[2]):
                stack.append(((i / n0[0], (i + 1) / n0[0]), (2 * j / n0[1], 2 * (j + 1) / n0[1]), (k / n0[2], (k + 1) / n0[2])))
    nb = 0; minlow = None; failing = []
    while stack:
        box = stack.pop(); nb += 1
        if nb > max_boxes:
            return dict(certified=False, boxes=nb, min_lower=minlow, failing=failing, reason="max_boxes")
        u = [iv(lo, hi) for lo, hi in box]
        qh, w = frame(u)
        v = fun(qh, w)
        if v > 0:
            lo = v.lower()          # exact lower end (rigorous); compared as Arb
            if minlow is None or lo < minlow:
                minlow = lo
            continue
        widths = [hi - lo for lo, hi in box]
        d = max(range(3), key=lambda k: widths[k] / (2 if k == 1 else 1))
        if widths[d] < min_width:
            failing.append((box, v.str(5)))
            if len(failing) > 20:
                return dict(certified=False, boxes=nb, min_lower=minlow, failing=failing, reason="failing boxes")
            continue
        lo, hi = box[d]; mid = (lo + hi) / 2
        for part in ((lo, mid), (mid, hi)):
            nbx = list(box); nbx[d] = part; stack.append(tuple(nbx))
    return dict(certified=not failing, boxes=nb, min_lower=minlow, failing=failing, reason="done")
