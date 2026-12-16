"""P2 verifier, independent re-implementation (mpmath, real space, no Poisson, no producer code).
(1) Strain Hessian of the energy per particle E(L) = sum_{l != 0} f(|l|^2) of m.c.c. at a = 16, density one, over the
    5 covolume-one symmetric traceless strains L -> L e^X, by central finite differences of the REAL-SPACE energy
    (wide Gaussian summed directly to |l|^2 < RW2), h = 1e-6, mp.dps = 70. Reports B = Hessian / 2 (the producer's
    normalisation Q(X) = B(X, X)), its eigenvalues, and the gradient. [X, high precision]
(2) Cluster constants: m_mcc = (theta_L(a) - 1) + (theta_L*(a) - 1) by direct sums, delta_c = -log(m_mcc)/(pi a),
    pair thresholds. And a check of the F15-N energy formula used in the P2-cluster proof on k = 2 configurations of a
    covolume-2 cell: real-space energy vs 1 - a^{-3/2} + narrow + (1/k^2) sum_{xi != 0} e^{-pi a|xi|^2}|S(xi)|^2, and the
    lower bound m >= (1/k) sum_i e^{-pi a d_i^2}.
Usage: python indep_strain_cluster.py [strain|cluster]"""
import sys, json, math, time
import mpmath as mp
from mpmath import mpf

mp.mp.dps = 70
PI = mp.pi
RW2 = 560.0

def mcc_rows():
    s = mpf(2) ** mpf("0.25")
    return mp.matrix([[s, 0, 0], [0, s, 0], [s / 2, s / 2, mp.sqrt(2) / 2]])

def enum_n(Bm, R2, half=True):
    Bi = Bm ** -1
    R = math.sqrt(R2)
    N = [int(math.ceil(R * math.sqrt(sum(float(Bi[r, c]) ** 2 for r in range(3))))) + 1 for c in range(3)]
    Bf = [[float(Bm[r, c]) for c in range(3)] for r in range(3)]
    out = []
    for n0 in range(-N[0], N[0] + 1):
        for n1 in range(-N[1], N[1] + 1):
            for n2 in range(-N[2], N[2] + 1):
                n = (n0, n1, n2)
                if n == (0, 0, 0) or (half and n < (0, 0, 0)):
                    continue
                x = [n0 * Bf[0][c] + n1 * Bf[1][c] + n2 * Bf[2][c] for c in range(3)]
                if sum(v * v for v in x) < R2:
                    out.append(n)
    return out

def f(r2, a):
    return mp.exp(-PI * a * r2) + a ** mpf("-1.5") * mp.exp(-PI * r2 / a)

S2 = mp.sqrt(2); S6 = mp.sqrt(6)
EB = [mp.matrix([[1, 0, 0], [0, -1, 0], [0, 0, 0]]) / S2,
      mp.matrix([[1, 0, 0], [0, 1, 0], [0, 0, -2]]) / S6,
      mp.matrix([[0, 1, 0], [1, 0, 0], [0, 0, 0]]) / S2,
      mp.matrix([[0, 0, 1], [0, 0, 0], [1, 0, 0]]) / S2,
      mp.matrix([[0, 0, 0], [0, 0, 1], [0, 1, 0]]) / S2]

def strain():
    a = mpf(16); B0 = mcc_rows()
    ns = enum_n(B0, RW2 + 5)
    N = mp.matrix([[n[0], n[1], n[2]] for n in ns])
    def E(s):
        X = sum((s[i] * EB[i] for i in range(5)), mp.matrix(3, 3))
        Bm = B0 * mp.expm(X)
        tot = mpf(0)
        for k in range(len(ns)):
            n = ns[k]
            l = [n[0] * Bm[0, c] + n[1] * Bm[1, c] + n[2] * Bm[2, c] for c in range(3)]
            tot += 2 * f(l[0] ** 2 + l[1] ** 2 + l[2] ** 2, a)
        return tot
    h = mpf("1e-6"); z = [mpf(0)] * 5
    t0 = time.time()
    E0 = E(z)
    H = mp.matrix(5, 5); G = [None] * 5
    for i in range(5):
        sp = list(z); sp[i] = 2 * h; sm = list(z); sm[i] = -2 * h
        ep, em = E(sp), E(sm)
        H[i, i] = (ep - 2 * E0 + em) / (4 * h * h)
        G[i] = (ep - em) / (4 * h)
    for i in range(5):
        for j in range(i + 1, 5):
            vals = []
            for si, sj in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                s = list(z); s[i] = si * h; s[j] = sj * h
                vals.append(E(s))
            H[i, j] = H[j, i] = (vals[0] - vals[1] - vals[2] + vals[3]) / (4 * h * h)
    scale = mp.exp(-PI * a * (1 + S2) / 2)
    Bh = H / 2
    ev, _ = mp.eigsy(Bh)
    # energy check: E0 = 1 - a^{-3/2} + m_mcc
    return dict(E0_minus_1_plus_a32=mp.nstr(E0 - 1 + a ** mpf("-1.5"), 15),
                B_diag_over_scale=[mp.nstr(Bh[i, i] / scale, 8) for i in range(5)],
                B_offdiag_max_over_scale=mp.nstr(max(abs(Bh[i, j]) for i in range(5) for j in range(5) if i != j) / scale, 5),
                B_eigs_over_scale=[mp.nstr(ev[i] / scale, 8) for i in range(5)],
                leading_minors_over_scale_pow=[mp.nstr(mp.det(Bh[0:k, 0:k]) / scale ** k, 8) for k in range(1, 6)],
                gradient_over_scale=[mp.nstr(g / scale, 3) for g in G], h=str(h), sec=round(time.time() - t0, 1))

def theta_minus_1(Bm, a):
    return sum((2 * mp.exp(-PI * a * sum((n[0] * Bm[0, c] + n[1] * Bm[1, c] + n[2] * Bm[2, c]) ** 2 for c in range(3)))
                for n in enum_n(Bm, 8.0)), mpf(0))

def cluster():
    out = {}
    B0 = mcc_rows(); Bd = (B0 ** -1).T
    for a in (16, 24, 40):
        a = mpf(a)
        tL = theta_minus_1(B0, a); tD = theta_minus_1(Bd, a)
        m = tL + tD
        out[int(a)] = dict(m_mcc=mp.nstr(m, 12), isodual_diff_rel=mp.nstr((tL - tD) / tL, 3),
                           delta_c=mp.nstr(-mp.log(m) / (PI * a), 12),
                           delta_pair={k: mp.nstr((mp.log(mpf(2) / k) - mp.log(m)) / (PI * a), 8) for k in (1, 2, 8)})
    # F15-N formula check, a = 16, k = 2, cell Lam = rows (b1, b2, 2 b3), covolume 2
    a = mpf(16)
    Lam = mp.matrix([[B0[0, c] for c in range(3)], [B0[1, c] for c in range(3)], [2 * B0[2, c] for c in range(3)]])
    Lamd = (Lam ** -1).T
    nsL = enum_n(Lam, RW2, half=False) + [(0, 0, 0)]
    nsD = enum_n(Lamd, 10.0, half=False)
    def vecL(n, M):
        return [n[0] * M[0, c] + n[1] * M[1, c] + n[2] * M[2, c] for c in range(3)]
    Lpts = [vecL(n, Lam) for n in nsL]; Dpts = [vecL(n, Lamd) for n in nsD]
    b3 = [B0[2, c] for c in range(3)]
    configs = {"mcc_as_k2": [[mpf(0)] * 3, b3],
               "mcc_k2_perturbed": [[mpf(0)] * 3, [b3[0] + mpf("0.03"), b3[1] - mpf("0.02"), b3[2] + mpf("0.01")]],
               "close_pair_d2_0.14": [[mpf(0)] * 3, [mpf("0.3"), mpf("0.2"), mpf("0.1")]],
               "pair_at_d2_1.10": [[mpf(0)] * 3, [mp.sqrt(mpf("1.10")), mpf(0), mpf(0)]]}
    k = 2
    E_mcc = None
    res = {}
    for name, P in configs.items():
        Er = mpf(0); narrow = mpf(0); dmin = [None, None]
        for i in range(k):
            for j in range(k):
                for l in Lpts:
                    y = [P[j][c] - P[i][c] + l[c] for c in range(3)]
                    r2 = sum(v * v for v in y)
                    if r2 == 0:
                        continue
                    Er += f(r2, a); narrow += mp.exp(-PI * a * r2)
                    if dmin[i] is None or r2 < dmin[i]:
                        dmin[i] = r2
        Er /= k; narrow /= k
        dual = mpf(0)
        for xi in Dpts:
            S = sum((mp.expj(2 * PI * sum(xi[c] * P[i][c] for c in range(3))) for i in range(k)), mpf(0))
            dual += mp.exp(-PI * a * sum(v * v for v in xi)) * abs(S) ** 2
        dual /= k * k
        formula = 1 - a ** mpf("-1.5") + narrow + dual
        mval = narrow + dual
        lb = sum(mp.exp(-PI * a * d) for d in dmin) / k
        res[name] = dict(E_realspace_minus_formula=mp.nstr(Er - formula, 5), m=mp.nstr(mval, 10), lower_bound=mp.nstr(lb, 10),
                         bound_holds=bool(mval >= lb), dmin2=[mp.nstr(d, 8) for d in dmin])
        if name == "mcc_as_k2":
            E_mcc = mval
    for name in res:
        res[name]["m_minus_m_mcc"] = mp.nstr(mp.mpf(res[name]["m"]) - E_mcc, 5)
    out["formula_check_k2_a16"] = res
    return out

if __name__ == "__main__":
    t0 = time.time()
    r = strain() if sys.argv[1] == "strain" else cluster()
    print(json.dumps(dict(part=sys.argv[1], result=r, total_sec=round(time.time() - t0, 1)), default=str), flush=True)
