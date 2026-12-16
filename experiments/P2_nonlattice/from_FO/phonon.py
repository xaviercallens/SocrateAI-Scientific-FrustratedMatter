"""F15-N N1: dynamical matrix of the mcc lattice for f_a, on a grid of wave vectors q (Arb, python-flint).
D(q) = sum_{l in L, l != 0} Phi(l) (1 - cos 2 pi q.l),  Phi = Hessian of x -> f_a(|x|^2)  (covolume one, f-hat = f).
Narrow Gaussian in real space:  Phi_n(x) = e^{-pi a |x|^2} (4 pi^2 a^2 x x^T - 2 pi a I).
Wide Gaussian by Poisson:        D_w(q) = 4 pi^2 [ sum_xi (xi - q)(xi - q)^T e^{-pi a |xi - q|^2} - sum_xi xi xi^T e^{-pi a |xi|^2} ].
D(q) is positive definite iff its three leading principal minors are positive (Sylvester); each minor is an Arb ball.
Truncation: terms with |x|^2 > R2 (real) or |xi - q|^2, |xi|^2 > R2 (dual) are dropped. Their total is bounded by
TAIL(R2) below and added to every entry as a radius, so the balls are rigorous for the matrix entries [B at each q].
Usage: python phonon.py a n   (grid n^3 over the reciprocal cell, q = t B*, t in [0,1)^3 minus 0)
"""
import sys, json, itertools, os
from flint import arb, ctx
ctx.prec = int(os.environ.get("PHONON_PREC", 400))   # constants below are built at this precision
PI = arb.pi()
S2 = arb(2).sqrt(); A4 = S2.sqrt()          # a = 2^{1/4}, c = sqrt2
# mcc rows (covolume one): (A,0,0), (0,A,0), (A/2, A/2, c/2); mcc* is mcc rotated (isodual) but we compute B* = B^{-T}
B = [[A4, arb(0), arb(0)], [arb(0), A4, arb(0)], [A4 / 2, A4 / 2, S2 / 2]]

def inv3(M):
    a, b, c = M[0]; d, e, f = M[1]; g, h, i = M[2]
    det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    adj = [[e * i - f * h, c * h - b * i, b * f - c * e],
           [f * g - d * i, a * i - c * g, c * d - a * f],
           [d * h - e * g, b * g - a * h, a * e - b * d]]
    return [[adj[r][s] / det for s in range(3)] for r in range(3)]

Binv = inv3(B)
Bstar = [[Binv[c][r] for c in range(3)] for r in range(3)]   # rows of B^{-T}

def vec(n, M):
    return [sum((M[i][c] * n[i] for i in range(3)), arb(0)) for c in range(3)]

def dot(x, y):
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]

def points(M, R2, box):
    out = []
    for n in itertools.product(range(-box, box + 1), repeat=3):
        x = vec(n, M)
        out.append((n, x, dot(x, x)))
    return out

R2 = 6.0
BOX = 5
LPTS = [p for p in points(B, R2, BOX) if any(p[0]) and p[2] < R2 + 3]
DPTS = points(Bstar, R2, BOX + 1)

def tail(a, R2):
    """Crude rigorous bound for dropped terms: every dropped term has weight <= e^{-pi a r^2}(4 pi^2 a^2 r^2 + 2 pi a + 4 pi^2 r^2)
    times at most 2 (1 - cos); number of lattice points with r^2 in [R2 + j, R2 + j + 1) is <= (4/3) pi ((r+1)^3) (packing
    bound with covering by unit-covolume cells of diameter <= 3). We sum j = 0..inf with r^2 = R2 + j + 1 as upper bound."""
    a = arb(a); tot = arb(0)
    for j in range(0, 400):
        r2 = arb(R2 + j + 1); r = r2.sqrt()
        cnt = 4 * PI / 3 * (r + 3) ** 3
        w = (-PI * a * arb(R2 + j)).exp() * (4 * PI ** 2 * a ** 2 * r2 + 2 * PI * a + 4 * PI ** 2 * r2 + 4 * PI ** 2 * r2 * a ** 2)
        tot += 2 * cnt * w
    return tot

def D(q, a, tl):
    a = arb(a)
    M = [[arb(0)] * 3 for _ in range(3)]
    for n, x, r2 in LPTS:
        if not (r2 < R2):
            continue
        ph = 2 * PI * dot(q, x)
        w = (-PI * a * r2).exp() * (1 - ph.cos())
        for i in range(3):
            for j in range(3):
                M[i][j] += w * (4 * PI ** 2 * a ** 2 * x[i] * x[j] - (2 * PI * a if i == j else 0))
    for n, xi, r2 in DPTS:
        y = [xi[c] - q[c] for c in range(3)]
        y2 = dot(y, y)
        if y2 < R2:
            w = 4 * PI ** 2 * (-PI * a * y2).exp()
            for i in range(3):
                for j in range(3):
                    M[i][j] += w * y[i] * y[j]
        if r2 < R2 and any(n):
            w = 4 * PI ** 2 * (-PI * a * r2).exp()
            for i in range(3):
                for j in range(3):
                    M[i][j] -= w * xi[i] * xi[j]
    for i in range(3):
        for j in range(3):
            M[i][j] += arb(0, tl.upper())
    return M

def minors(M):
    m1 = M[0][0]
    m2 = M[0][0] * M[1][1] - M[0][1] * M[1][0]
    a, b, c = M[0]; d, e, f = M[1]; g, h, i = M[2]
    m3 = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
    return m1, m2, m3

if __name__ == "__main__":
    a = float(sys.argv[1]); n = int(sys.argv[2])
    tl = 3 * tail(a, R2)      # three sums (narrow real, wide shifted dual, wide dual), each bounded by tail()
    scale = (-PI * arb(a) * arb((1 + 2 ** 0.5) / 2)).exp()
    worst = None; nok = 0; nfail = 0; nunk = 0
    for t in itertools.product(range(n), repeat=3):
        if not any(t):
            continue
        tt = [arb(x) / n for x in t]
        q = vec(tt, Bstar)
        mm = minors(D(q, a, tl))
        if all(x > 0 for x in mm):
            nok += 1
        elif any(x < 0 for x in mm):
            nfail += 1; print("NEGATIVE", t, [x.str(5) for x in mm])
        else:
            nunk += 1; print("UNDECIDED", t, [x.str(5) for x in mm])
        # smallest eigenvalue proxy: m3 / m2 (Schur), normalised by e^{-pi a N_mcc}
        rho = (mm[2] / mm[1]) / scale
        if worst is None or rho.mid() < worst[0].mid():
            worst = (rho, t)
    print(json.dumps(dict(a=a, n=n, points=n ** 3 - 1, positive=nok, negative=nfail, undecided=nunk,
                          tail=tl.str(3), min_schur_over_scale=worst[0].str(8), at=worst[1])))
