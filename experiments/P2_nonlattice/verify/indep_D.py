"""P2 verifier, independent re-implementation (mpmath only for the truth; the producer's bound functions are imported only
to be TESTED against it).

Truth [X, high precision]: the dynamical matrix computed DIRECTLY in real space for the full potential
  f(r^2) = e^{-pi a r^2} + a^{-3/2} e^{-pi r^2 / a}   (a = 16, density one),
  D(q) = sum_{l != 0} Phi(l) (1 - cos 2 pi q.l),  Phi = Hessian of x -> f(|x|^2) = sum_g C e^{-k|x|^2} (4 k^2 x x^T - 2 k I),
with NO Poisson summation (the wide Gaussian is summed in real space up to |l|^2 < RW2; dropped terms < 1e-40, far below
the e^{-pi a N} = 4.45e-27 scale), 1 - cos x written as 2 sin^2(x/2), mp.dps = 50.

Modes:
  poisson  : compare the real-space D(q) with an own implementation of the Poisson form D_n + 4pi^2 [sum h(xi-q) - sum h(xi)]
  gamma    : random q near Gamma in the inner ball and in each region-B shell; check lambda_min(D) > 0 and that the
             producer's pointwise lower bounds (inner_M2, shell_box) lie BELOW the true transverse eigenvalue of R(q),
             and that the true A = u^T R u and |x|^2 lie inside the producer's enclosures; planted fault: the producer's
             inner bound inflated by +INFL must be flagged somewhere.
  cell     : random q in the whole cell (+ special points); check lambda_min(D) > 0 and the region-A inequality
             lambda_min(D) >= 4 pi^2 det(G_F)/e2(G_F) - eps(q) (F = all dual points with |xi - q|^2 < 1.45, eps from the
             producer's eps_box); planted fault: eps -> 0 must be flagged somewhere.
  faults   : the detector must find negative eigenvalues for (i) simple cubic, (ii) m.c.c. with the narrow part sign flipped.
Usage: python indep_D.py MODE [n] [seed]"""
import sys, os, json, math, random, time
import mpmath as mp
from mpmath import mpf

mp.mp.dps = 50
A_ = mpf(16)
PI = mp.pi
RW2 = 520.0      # real-space cutoff for the wide Gaussian: e^{-pi 520/16} = 6e-45

def mcc_rows():
    s = mpf(2) ** mpf("0.25")
    return [[s, 0, 0], [0, s, 0], [s / 2, s / 2, mp.sqrt(2) / 2]]

def sc_rows():
    return [[mpf(1), 0, 0], [0, mpf(1), 0], [0, 0, mpf(1)]]

def dual_rows(Bm):
    M = mp.matrix(Bm)
    Mi = M ** -1                      # rows of B^{-T} = columns of B^{-1}
    return [[Mi[r, c] for r in range(3)] for c in range(3)]

def enum(Bm, R2, half=True):
    Bd = dual_rows(Bm)
    Bf = [[float(x) for x in r] for r in Bm]
    R = math.sqrt(R2)
    N = [int(math.ceil(R * math.sqrt(sum(float(x) ** 2 for x in Bd[c])))) + 1 for c in range(3)]
    out = []
    for n0 in range(-N[0], N[0] + 1):
        for n1 in range(-N[1], N[1] + 1):
            for n2 in range(-N[2], N[2] + 1):
                n = (n0, n1, n2)
                if n == (0, 0, 0):
                    continue
                if half and n < (0, 0, 0):
                    continue
                xf = [n0 * Bf[0][c] + n1 * Bf[1][c] + n2 * Bf[2][c] for c in range(3)]
                if sum(v * v for v in xf) < R2:
                    out.append(n)
    return out

class RealSpace:
    def __init__(self, Bm, narrow_sign=1):
        self.B = Bm
        pts = enum(Bm, RW2, half=True)
        kn = PI * A_; kw = PI / A_; Cw = A_ ** mpf("-1.5")
        self.data = []
        for n in pts:
            l = [n[0] * Bm[0][c] + n[1] * Bm[1][c] + n[2] * Bm[2][c] for c in range(3)]
            r2 = l[0] ** 2 + l[1] ** 2 + l[2] ** 2
            en = narrow_sign * mp.exp(-kn * r2); ew = Cw * mp.exp(-kw * r2)
            c1 = 4 * kn ** 2 * en + 4 * kw ** 2 * ew
            c2 = 2 * kn * en + 2 * kw * ew
            # factor 2 for the pair +-l
            self.data.append((l, 2 * c1, 2 * c2, [l[0] * l[0], l[0] * l[1], l[0] * l[2], l[1] * l[1], l[1] * l[2], l[2] * l[2]]))

    def D(self, q):
        S = [mpf(0)] * 6; d = mpf(0)
        for l, c1, c2, ll in self.data:
            sn = mp.sin(PI * (q[0] * l[0] + q[1] * l[1] + q[2] * l[2]))
            om = 2 * sn * sn
            w1 = om * c1
            for k in range(6):
                S[k] += w1 * ll[k]
            d += om * c2
        M = mp.matrix([[S[0] - d, S[1], S[2]], [S[1], S[3] - d, S[4]], [S[2], S[4], S[5] - d]])
        return M

def D_poisson(Bm, q):
    """Own implementation of the Poisson form (narrow in real space, wide in dual space)."""
    kn = PI * A_
    M = mp.matrix(3, 3)
    for n in enum(Bm, 8.0, half=False):
        l = [n[0] * Bm[0][c] + n[1] * Bm[1][c] + n[2] * Bm[2][c] for c in range(3)]
        r2 = sum(v * v for v in l)
        om = 1 - mp.cos(2 * PI * sum(q[c] * l[c] for c in range(3)))
        e = mp.exp(-kn * r2)
        for i in range(3):
            for j in range(3):
                M[i, j] += om * e * (4 * kn ** 2 * l[i] * l[j] - (2 * kn if i == j else 0))
    Bd = dual_rows(Bm)
    for n in enum(Bd, 8.0, half=False) + [(0, 0, 0)]:
        xi = [n[0] * Bd[0][c] + n[1] * Bd[1][c] + n[2] * Bd[2][c] for c in range(3)]
        y = [xi[c] - q[c] for c in range(3)]
        ey = mp.exp(-kn * sum(v * v for v in y)); ex = mp.exp(-kn * sum(v * v for v in xi))
        for i in range(3):
            for j in range(3):
                M[i, j] += 4 * PI ** 2 * (ey * y[i] * y[j] - (ex * xi[i] * xi[j] if any(n) else 0))
    return M

def lam_min(M):
    E, _ = mp.eigsy(M)
    return min(E[i] for i in range(3))

def frame(qh):
    # any orthonormal e1, e2 perpendicular to qh
    t = [mpf(1), 0, 0] if abs(qh[0]) < 0.6 else [0, mpf(1), 0]
    e1 = [t[c] - (sum(t[k] * qh[k] for k in range(3))) * qh[c] for c in range(3)]
    n1 = mp.sqrt(sum(v * v for v in e1)); e1 = [v / n1 for v in e1]
    e2 = [qh[1] * e1[2] - qh[2] * e1[1], qh[2] * e1[0] - qh[0] * e1[2], qh[0] * e1[1] - qh[1] * e1[0]]
    return e1, e2

def quad(M, u, v):
    return sum(u[i] * M[i, j] * v[j] for i in range(3) for j in range(3))

def transverse(Dm, q):
    r = mp.sqrt(sum(v * v for v in q)); qh = [v / r for v in q]
    R = Dm.copy()
    c = 4 * PI ** 2 * mp.exp(-PI * A_ * r * r)
    for i in range(3):
        for j in range(3):
            R[i, j] -= c * q[i] * q[j]
    e1, e2 = frame(qh)
    t11 = quad(R, e1, e1); t12 = quad(R, e1, e2); t22 = quad(R, e2, e2)
    lt = (t11 + t22 - mp.sqrt((t11 - t22) ** 2 + 4 * t12 ** 2)) / 2
    Au = quad(R, qh, qh); x2 = quad(R, e1, qh) ** 2 + quad(R, e2, qh) ** 2
    return r, qh, e1, e2, lt, Au, x2

SCALE = mp.exp(-PI * A_ * (1 + mp.sqrt(2)) / 2)

def to_arb(v):
    from flint import arb
    return [arb(mp.nstr(x, 45)) for x in v]

def run_gamma(n, seed):
    from flint import arb
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    import p2arb as P, p2fun as PF
    T = P.Lat(P.mcc_basis(), 16.0); RG = PF.Region(T); PIa = P.PI; Aa = arb(16)
    RS = RealSpace(mcc_rows())
    rng = random.Random(seed)
    shells = [(0.0, 0.15), (0.15, 0.175), (0.175, 0.2), (0.2, 0.225), (0.225, 0.25), (0.25, 0.275)]
    shellpar = {}
    for r1, r2 in shells[1:]:
        lam = 4 * PIa ** 2 * arb(r1) ** 2 * (-PIa * Aa * arb(r2) ** 2).exp()
        shellpar[(r1, r2)] = (lam, PF.shell_N(RG, r2, tails_only=True), T.shell_tail(r2))
    INFL = 1e-23
    out = dict(points=0, negD=0, min_lamD_over_scale=None, inner_viol=0, inner_fault_flagged=0, shell_viol=0,
               shell_encl_viol=0, min_ratio_true_over_bound_inner=None, min_ratio_true_over_bound_shell=None,
               min_trueT_over_r2_inner_over_scale=None, per_shell_min_trueT_over_scale={})
    dirs = [[0, 0, 1], [1, 0, 0], [1, 1, 0], [1, 1, 1], [1, 0, 1]]
    jobs = []
    for (r1, r2) in shells:
        for k in range(n):
            if k < len(dirs):
                d = [mpf(x) for x in dirs[k]]
            else:
                d = [mpf(rng.gauss(0, 1)) for _ in range(3)]
            nd = mp.sqrt(sum(v * v for v in d)); d = [v / nd for v in d]
            u = rng.random()
            if r1 > 0:
                r = mpf(r1 + 1e-9) if k == 0 else (mpf(r2) if k == 1 else mpf(r1) + (mpf(r2) - mpf(r1)) * mpf(u))
            else:
                r = mpf("1e-3") if k == 0 else (mpf("0.15") if k == 1 else min(mpf("0.15"), mpf("0.15") * mpf(u) ** (mpf(1) / 3) + mpf("1e-4")))
            jobs.append(((r1, r2), [r * v for v in d]))
    t0 = time.time()
    for (r1, r2), q in jobs:
        Dm = RS.D(q); lm = lam_min(Dm)
        out["points"] += 1
        if lm <= 0:
            out["negD"] += 1
        v = float(lm / SCALE)
        out["min_lamD_over_scale"] = v if out["min_lamD_over_scale"] is None else min(v, out["min_lamD_over_scale"])
        r, qh, e1, e2, lt, Au, x2 = transverse(Dm, q)
        qa, e1a, e2a = to_arb(qh), to_arb(e1), to_arb(e2)
        if r1 == 0.0:
            m11, m12, m22 = PF.inner_M2(RG, qa, e1a, e2a, 0.15)
            f11, f12, f22 = float(m11.mid()), float(m12.mid()), float(m22.mid())
            psi = (f11 + f22 - math.sqrt((f11 - f22) ** 2 + 4 * f12 ** 2)) / 2
            true = float(lt / r ** 2)
            if true < psi:
                out["inner_viol"] += 1
            if true < psi + INFL:
                out["inner_fault_flagged"] += 1
            rat = true / psi if psi > 0 else float("inf")
            out["min_ratio_true_over_bound_inner"] = rat if out["min_ratio_true_over_bound_inner"] is None else min(rat, out["min_ratio_true_over_bound_inner"])
            s = true / float(SCALE)
            out["min_trueT_over_r2_inner_over_scale"] = s if out["min_trueT_over_r2_inner_over_scale"] is None else min(s, out["min_trueT_over_r2_inner_over_scale"])
        else:
            lam, Nn, tl = shellpar[(r1, r2)]
            muT, LA, X2 = PF.shell_box(RG, qa, e1a, e2a, r1, r2, lam, Nn, tl)
            mu = float(muT.mid()) if hasattr(muT, "mid") else float(muT)
            true = float(lt)
            if true < mu:
                out["shell_viol"] += 1
            Atrue = arb(mp.nstr(Au, 40)); xtrue = arb(mp.nstr(x2, 40))
            if not ((LA - lam).contains(Atrue) and X2.contains(xtrue)):
                # allow for the 40-digit rounding of the truth: compare with mid +- rad
                LAm = LA - lam
                okA = abs(float((LAm.mid() - Atrue.mid()))) <= float(LAm.rad()) * 1.0000001
                okX = abs(float((X2.mid() - xtrue.mid()))) <= float(X2.rad()) * 1.0000001
                if not (okA and okX):
                    out["shell_encl_viol"] += 1
            rat = true / mu if mu > 0 else float("inf")
            out["min_ratio_true_over_bound_shell"] = rat if out["min_ratio_true_over_bound_shell"] is None else min(rat, out["min_ratio_true_over_bound_shell"])
            key = f"{r1}-{r2}"
            s = true / float(SCALE)
            out["per_shell_min_trueT_over_scale"][key] = min(s, out["per_shell_min_trueT_over_scale"].get(key, s))
    out["sec"] = round(time.time() - t0, 1)
    return out

def run_cell(n, seed):
    from flint import arb
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    import p2arb as P
    T = P.Lat(P.mcc_basis(), 16.0); eps0 = T.eps_parts()
    Bm = mcc_rows(); Bd = dual_rows(Bm); RS = RealSpace(Bm)
    duals = []
    for nn in enum(Bd, 12.0, half=False) + [(0, 0, 0)]:
        duals.append([nn[0] * Bd[0][c] + nn[1] * Bd[1][c] + nn[2] * Bd[2][c] for c in range(3)])
    rng = random.Random(seed)
    ts = [[0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5], [0.5, 0.5, 0.5],
          [0.25, 0.25, 0.25], [0.25, 0, 0], [0.5, 0.25, 0]]
    while len(ts) < n:
        ts.append([rng.random() for _ in range(3)])
    out = dict(points=0, negD=0, min_lamD_over_scale=None, regionA_viol=0, regionA_fault_eps0_flagged=0,
               min_ratio_lamD_over_boundA=None, boundA_positive_points=0, min_dist_to_dual=None, max_dist_to_dual=None)
    t0 = time.time()
    for t in ts:
        q = [sum(mpf(t[i]) * Bd[i][c] for i in range(3)) for c in range(3)]
        dd = min(mp.sqrt(sum((x[c] - q[c]) ** 2 for c in range(3))) for x in duals)
        out["min_dist_to_dual"] = float(dd) if out["min_dist_to_dual"] is None else min(float(dd), out["min_dist_to_dual"])
        out["max_dist_to_dual"] = float(dd) if out["max_dist_to_dual"] is None else max(float(dd), out["max_dist_to_dual"])
        Dm = RS.D(q); lm = lam_min(Dm)
        out["points"] += 1
        if lm <= 0:
            out["negD"] += 1
        v = float(lm / SCALE)
        out["min_lamD_over_scale"] = v if out["min_lamD_over_scale"] is None else min(v, out["min_lamD_over_scale"])
        # region-A bound with F = all dual points within |xi - q|^2 < 1.45
        Y = []
        for x in duals:
            y = [x[c] - q[c] for c in range(3)]; y2 = sum(v * v for v in y)
            if y2 < 1.45 and y2 > mpf("1e-30"):
                Y.append((y, mp.exp(-PI * A_ * y2)))
        G = mp.matrix(3, 3)
        for y, w in Y:
            for i in range(3):
                for j in range(3):
                    G[i, j] += w * y[i] * y[j]
        det = mp.det(G)
        e2 = G[0, 0] * G[1, 1] - G[0, 1] ** 2 + G[0, 0] * G[2, 2] - G[0, 2] ** 2 + G[1, 1] * G[2, 2] - G[1, 2] ** 2
        epsq = T.eps_box(to_arb(q), eps0)
        epsf = mpf(epsq.upper().str(30, radius=False))
        bound = 4 * PI ** 2 * det / e2 - epsf
        if bound > lm:
            out["regionA_viol"] += 1
        if 4 * PI ** 2 * det / e2 > lm:
            out["regionA_fault_eps0_flagged"] += 1
        if bound > 0:
            out["boundA_positive_points"] += 1
            rat = float(lm / bound)
            out["min_ratio_lamD_over_boundA"] = rat if out["min_ratio_lamD_over_boundA"] is None else min(rat, out["min_ratio_lamD_over_boundA"])
    out["sec"] = round(time.time() - t0, 1)
    return out

def run_poisson():
    Bm = mcc_rows(); Bd = dual_rows(Bm); RS = RealSpace(Bm)
    res = []
    for t in ([0.01, 0, 0], [0, 0, 0.2], [0.13, 0.07, 0.31], [0.5, 0.5, 0.5], [0.37, 0.81, 0.12], [0.5, 0, 0]):
        q = [sum(mpf(t[i]) * Bd[i][c] for i in range(3)) for c in range(3)]
        M1 = RS.D(q); M2 = D_poisson(Bm, q)
        diff = max(abs(M1[i, j] - M2[i, j]) for i in range(3) for j in range(3))
        nrm = max(abs(M1[i, j]) for i in range(3) for j in range(3))
        res.append(dict(t=t, max_abs_diff_over_scale=mp.nstr(diff / SCALE, 5), max_entry_over_scale=mp.nstr(nrm / SCALE, 6),
                        lam_min_over_scale=mp.nstr(lam_min(M1) / SCALE, 8)))
    return res

def run_faults():
    out = {}
    # (i) simple cubic: scan a coarse grid, report the most negative eigenvalue
    for name, Bm, sgn in (("simple_cubic", sc_rows(), 1), ("mcc_narrow_sign_flip", mcc_rows(), -1)):
        RS = RealSpace(Bm, narrow_sign=sgn); Bd = dual_rows(Bm)
        worst = None; nneg = 0; npts = 0
        ts = [[0.5, 0, 0], [0.5, 0.5, 0], [0.5, 0.5, 0.5], [0.25, 0, 0], [0.05, 0, 0], [0, 0, 0.05], [0.03, 0.03, 0]]
        ts += [[i / 4, j / 4, k / 4] for i in range(3) for j in range(3) for k in range(3) if (i, j, k) != (0, 0, 0)][:12]
        for t in ts:
            q = [sum(mpf(t[i]) * Bd[i][c] for i in range(3)) for c in range(3)]
            lm = lam_min(RS.D(q)); npts += 1
            if lm < 0:
                nneg += 1
            if worst is None or lm < worst[0]:
                worst = (lm, t)
        out[name] = dict(points=npts, negative=nneg, most_negative=mp.nstr(worst[0], 6), at_t=worst[1])
    return out

if __name__ == "__main__":
    mode = sys.argv[1]; n = int(sys.argv[2]) if len(sys.argv) > 2 else 20; seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    t0 = time.time()
    if mode == "poisson":
        r = run_poisson()
    elif mode == "gamma":
        r = run_gamma(n, seed)
    elif mode == "cell":
        r = run_cell(n, seed)
    elif mode == "faults":
        r = run_faults()
    print(json.dumps(dict(mode=mode, n=n, seed=seed, result=r, total_sec=round(time.time() - t0, 1)), default=str), flush=True)
