"""P2 it12 (Arb): (1) H-strain: Hessian of the lattice energy m(L) = (theta_L(a) - 1) + (theta_{L*}(a) - 1) of m.c.c. on
covolume-one homogeneous strains L -> e^X L, X symmetric traceless (5 dims; L* -> e^{-X} L*). Second-order term:
  Q(X) = sum_{x in L \\ 0} e^{-pi a|x|^2} [2 pi^2 a^2 (x^T X x)^2 - 2 pi a x^T X^2 x]  + the same sum over L* \\ 0
(|e^X x|^2 = |x|^2 + 2 x^T X x + 2 x^T X^2 x + O(X^3); the dual sum is even in X). Bilinear form
B(X, Y) = sum e [2 pi^2 a^2 (x^T X x)(x^T Y x) - pi a x^T (XY + YX) x]; Sylvester minors of the 5x5 Gram matrix in Arb,
tails (|x|^2 >= R2) bounded by sum e^{-pi a|x|^2}(2 pi^2 a^2 |x|^4 + 2 pi a |x|^2) and added to every entry as a radius.
Also the gradient G(X) = -2 pi a [sum_L e x^T X x - sum_L* e xi^T X xi] (must be a ball around 0: m.c.c. is critical).
(2) H-cluster: m_mcc = 2 (theta_mcc(a) - 1) (isodual) and delta_c(a) = -log(m_mcc) / (pi a); pair form
delta_pair(a, k) = (log(2/k) - log m_mcc) / (pi a).
Usage: python strain_cluster.py"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, ctx
import p2arb as P
from p2arb import PI
ctx.prec = 200

S2 = arb(2).sqrt(); S6 = arb(6).sqrt()
Z = arb(0)
def M(rows): return [[arb(v) if not isinstance(v, arb) else v for v in r] for r in rows]
E = [M([[1 / S2, Z, Z], [Z, -1 / S2, Z], [Z, Z, Z]]),
     M([[1 / S6, Z, Z], [Z, 1 / S6, Z], [Z, Z, -2 / S6]]),
     M([[Z, 1 / S2, Z], [1 / S2, Z, Z], [Z, Z, Z]]),
     M([[Z, Z, 1 / S2], [Z, Z, Z], [1 / S2, Z, Z]]),
     M([[Z, Z, Z], [Z, Z, 1 / S2], [Z, 1 / S2, Z]])]

def quad(x, X):
    return sum((x[i] * X[i][j] * x[j] for i in range(3) for j in range(3)), arb(0))

def matmul(X, Y):
    return [[sum((X[i][k] * Y[k][j] for k in range(3)), arb(0)) for j in range(3)] for i in range(3)]

def minors(H):
    out = []
    for n in range(1, 6):
        out.append(det([row[:n] for row in H[:n]]))
    return out

def det(Mx):
    n = len(Mx)
    if n == 1:
        return Mx[0][0]
    return sum(((-1) ** j * Mx[0][j] * det([r[:j] + r[j + 1:] for r in Mx[1:]]) for j in range(n)), arb(0))

def strain(a, R2=4.0):
    T = P.Lat(P.mcc_basis(), a, R2=R2)
    A = arb(a)
    H = [[arb(0)] * 5 for _ in range(5)]
    G = [arb(0)] * 5
    XY = [[matmul(E[i], E[j]) for j in range(5)] for i in range(5)]
    for pts, sgn in ((T.L, 1), (T.X, -1)):
        for x, x2, _ in pts:
            e = (-PI * A * x2).exp()
            qs = [quad(x, E[i]) for i in range(5)]
            for i in range(5):
                G[i] += -2 * PI * A * sgn * e * qs[i]
                for j in range(5):
                    H[i][j] += e * (2 * PI ** 2 * A ** 2 * qs[i] * qs[j] - PI * A * (quad(x, XY[i][j]) + quad(x, XY[j][i])))
    tl = arb(0)
    for nu in (T.nuL, T.nuX):
        tl += 2 * PI ** 2 * A ** 2 * T.tail(nu, 1, 2, R2) + 2 * PI * A * T.tail(nu, 1, 1, R2)
    tlu = tl.upper()
    H = [[H[i][j] + arb(0, tlu) for j in range(5)] for i in range(5)]
    G = [g + arb(0, tlu) for g in G]
    m = minors(H)
    scale = (-PI * A * arb((1 + 2 ** 0.5) / 2)).exp()
    return dict(a=a, minors_over_scale_pow=[(m[k] / scale ** (k + 1)).str(6) for k in range(5)],
                positive_definite=all(bool(x > 0) for x in m), any_negative=any(bool(x < 0) for x in m),
                diag_over_scale=[(H[i][i] / scale).str(6) for i in range(5)],
                gradient_contains_zero=all(g.contains(0) for g in G), gradient_over_scale=[(g / scale).str(3) for g in G],
                tail=str(tlu))

def cluster(a, R2=6.0):
    T = P.Lat(P.mcc_basis(), a, R2=R2)
    A = arb(a)
    th = sum(((-PI * A * x2).exp() for _, x2, _ in T.L), arb(0)) + arb(0, T.tail(T.nuL, 1, 0, R2))
    thd = sum(((-PI * A * x2).exp() for _, x2, _ in T.X), arb(0)) + arb(0, T.tail(T.nuX, 1, 0, R2))
    m = th + thd
    dc = -m.log() / (PI * A)
    pair = {k: ((arb(2) / k).log() - m.log()) / (PI * A) for k in range(1, 9)}
    return dict(a=a, m_mcc=m.str(12), theta_L_minus_1=th.str(12), theta_dual_minus_1=thd.str(12),
                delta_c=dc.str(12), delta_pair={k: v.str(8) for k, v in pair.items()},
                N_mcc=arb((1 + 2 ** 0.5) / 2).str(12) if False else ((1 + S2) / 2).str(12))

def expm(X, t, terms=30):
    R = [[arb(1) if i == j else arb(0) for j in range(3)] for i in range(3)]
    Tm = [r[:] for r in R]
    for n in range(1, terms):
        Tm = matmul(Tm, X); Tm = [[v * t / n for v in r] for r in Tm]
        R = [[R[i][j] + Tm[i][j] for j in range(3)] for i in range(3)]
    return R

def energy(Bm, a, R2=4.0):
    T = P.Lat(Bm, a, R2=R2)
    A = arb(a)
    return (sum(((-PI * A * x2).exp() for _, x2, _ in T.L), arb(0)) + sum(((-PI * A * x2).exp() for _, x2, _ in T.X), arb(0))), T

def fd_check(a):
    """Control of the Hessian formula: (m(t) + m(-t) - 2 m(0)) / t^2 -> 2 Q(X) (and (m(t) - m(-t)) / (2t) -> G(X)),
    for X = E2 (the c/a direction) and X = E1 + E3 + E5, t = 1e-8; truncated sums (same R2), [X]-level comparison."""
    B0 = P.mcc_basis(); out = {}
    for name, X in (("E2", E[1]), ("E1+E3+E5", [[E[0][i][j] + E[2][i][j] + E[4][i][j] for j in range(3)] for i in range(3)])):
        t = arb("1e-8")
        ms = []
        for tt in (t, -t, arb(0)):
            Ex = expm(X, tt)
            Bt = [[sum((B0[r][k] * Ex[k][c] for k in range(3)), arb(0)) for c in range(3)] for r in range(3)]
            ms.append(energy(Bt, a)[0])
        sd = (ms[0] + ms[1] - 2 * ms[2]) / t ** 2
        _, T = energy(B0, a)
        A = arb(a); Q = arb(0)
        X2 = matmul(X, X)
        for pts in (T.L, T.X):
            for x, x2, _ in pts:
                Q += (-PI * A * x2).exp() * (2 * PI ** 2 * A ** 2 * quad(x, X) * quad(x, X) - 2 * PI * A * quad(x, X2))
        out[name] = dict(second_difference=sd.str(8), two_Q=(2 * Q).str(8))
    return out

if __name__ == "__main__":
    print(json.dumps(dict(part="strain", **strain(16.0))), flush=True)
    print(json.dumps(dict(part="strain-fd-check", **fd_check(16.0))), flush=True)
    for a in (16.0, 24.0, 40.0):
        print(json.dumps(dict(part="cluster", **cluster(a))), flush=True)
