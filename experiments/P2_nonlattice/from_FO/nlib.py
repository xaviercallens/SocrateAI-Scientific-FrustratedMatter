"""F15-N common code (float64, numpy/scipy; tier X). Energy of a k-point periodic configuration at density one for
f_a(r^2) = exp(-pi a r^2) + a^{-3/2} exp(-pi r^2/a).

Configuration: cell rows B (3x3, |det B| = k after normalisation), fractional points s (k x 3), positions p_i = s_i B.
Energy per particle (pair sum, no factor 1/2, the F12-H3 normalisation):
  E = (1/k) sum_{i,j} sum_{l in Lambda} ' f(|p_j - p_i + l|^2)            (' : drop i = j, l = 0)
Poisson on the wide Gaussian (f-hat = f, Lambda* = rows of B^{-T}, covolume 1/k):
  sum_l a^{-3/2} exp(-pi |y + l|^2 / a) = (1/k) sum_{xi in Lambda*} exp(-pi a |xi|^2) e^{2 pi i xi.y}
so
  E = 1 - a^{-3/2} + m,
  m = (1/k) sum_{i,j} sum_l ' exp(-pi a |p_j - p_i + l|^2) + (1/k^2) sum_{xi != 0} exp(-pi a |xi|^2) |S(xi)|^2,
  S(xi) = sum_i exp(2 pi i xi.p_i) = sum_i exp(2 pi i h.s_i)  (xi = h B^{-T}).
For k = 1 this is m_L = (theta_L(a) - 1) + (theta_{L*}(a) - 1) (F12-H3 Lemma 0 at v = 1).
All terms of m are positive, so m (and log m) is computed without cancellation.
"""
import numpy as np

PI = np.pi
R2_BASE = 1.25


def cutoff2(a):
    # dropped terms are <= exp(-pi a R2) <= exp(-45) * exp(-pi a 1.25): relative 1e-20 of any m at mcc level or above
    return R2_BASE + 45.0 / (PI * a)


def normalise(B, k):
    d = abs(np.linalg.det(B))
    return B * (k / d) ** (1.0 / 3.0)


def _box(R, w):
    M = np.ceil(R * w).astype(int) + 1
    g = [np.arange(-M[c], M[c] + 1) for c in range(3)]
    return np.stack(np.meshgrid(*g, indexing="ij"), -1).reshape(-1, 3)


def terms(B, s, a, R2=None):
    """Return (u, hs) enumerations: u = s_j - s_i + n rows with pair indices, h rows (nonzero) for the dual sum."""
    if R2 is None:
        R2 = cutoff2(a)
    R = np.sqrt(R2)
    k = len(s)
    Binv = np.linalg.inv(B)
    w = np.linalg.norm(Binv, axis=0)            # |u_c| <= R |col c of B^{-1}|
    N = _box(R, w)
    I, J = np.meshgrid(np.arange(k), np.arange(k), indexing="ij")
    I, J = I.ravel(), J.ravel()
    delta = s[J] - s[I]                         # (k^2, 3)
    U = delta[:, None, :] + N[None, :, :]       # (k^2, nN, 3)
    D = U @ B
    r2 = np.einsum("pqc,pqc->pq", D, D)
    keep = r2 < R2
    same = (I == J)[:, None] & np.all(N[None, :, :] == 0, axis=2)
    keep &= ~same
    pi_, qi = np.nonzero(keep)
    real = (I[pi_], J[pi_], N[qi])
    wh = np.linalg.norm(B, axis=1)              # |h_c| <= R |row c of B|
    H = _box(R, wh)
    X = H @ Binv.T
    x2 = np.einsum("pc,pc->p", X, X)
    kh = (x2 < R2) & np.any(H != 0, axis=1)
    return real, H[kh]


def m_val(B, s, a, enum=None, grad=False):
    """m and (optionally) gradients wrt B (3x3) and s (k x 3), at the given B (no normalisation here)."""
    k = len(s)
    if enum is None:
        enum = terms(B, s, a)
    (I, J, N), H = enum
    U = s[J] - s[I] + N
    D = U @ B
    r2 = np.einsum("pc,pc->p", D, D)
    t = np.exp(-PI * a * r2)
    m_real = t.sum() / k
    Binv = np.linalg.inv(B)
    X = H @ Binv.T
    x2 = np.einsum("pc,pc->p", X, X)
    e = np.exp(-PI * a * x2)
    th = 2 * PI * (H @ s.T)                     # (nH, k)
    C, Sn = np.cos(th), np.sin(th)
    Sr, Si = C.sum(1), Sn.sum(1)
    S2 = Sr * Sr + Si * Si
    m_rec = (e * S2).sum() / k ** 2
    m = m_real + m_rec
    if not grad:
        return m
    # real part
    c = (-2 * PI * a / k) * t                   # d t/d(r2) * 1/k, times 2 below via d r2 = 2 d.dd
    gB = np.einsum("p,pa,pb->ab", c, U, D)
    gD = c[:, None] * (D @ B.T)                 # derivative wrt s_j ; minus for s_i
    gs = np.zeros_like(s)
    np.add.at(gs, J, gD)
    np.add.at(gs, I, -gD)
    # reciprocal part
    eta = X @ Binv                              # xi B^{-1}
    cr = (2 * PI * a / k ** 2) * e * S2         # d e / dB = e * 2 pi a (eta (x) xi)
    gB += np.einsum("p,pa,pb->ab", cr, eta, X)
    # dS2/ds_i = -4 pi h Im(e^{i th_i} conj S) = -4 pi h (Sn_i Sr - C_i Si)
    im = Sn * Sr[:, None] - C * Si[:, None]     # (nH, k)
    gs += np.einsum("p,pi,pc->ic", (-4 * PI / k ** 2) * e, im, H)
    return m, gB, gs


def m_norm(B, s, a, enum=None, grad=False):
    """m at density one: B is rescaled to |det| = k. Gradient is wrt the unnormalised B."""
    k = len(s)
    lam = (k / abs(np.linalg.det(B))) ** (1.0 / 3.0)
    Bn = lam * B
    if not grad:
        return m_val(Bn, s, a, enum)
    m, gBn, gs = m_val(Bn, s, a, enum, grad=True)
    G = lam * gBn - (lam / 3.0) * np.sum(gBn * B) * np.linalg.inv(B).T
    return m, G, gs


def lll(B, delta=0.99):
    """LLL-reduce rows of B. Returns (B', U) with B' = U B, U unimodular (integer)."""
    B = B.copy()
    n = 3
    U = np.eye(3)
    def gso(B):
        Bs = np.zeros_like(B); mu = np.zeros((n, n))
        for i in range(n):
            Bs[i] = B[i]
            for j in range(i):
                mu[i, j] = B[i] @ Bs[j] / (Bs[j] @ Bs[j])
                Bs[i] -= mu[i, j] * Bs[j]
        return Bs, mu
    kk = 1
    it = 0
    while kk < n and it < 1000:
        it += 1
        Bs, mu = gso(B)
        for j in range(kk - 1, -1, -1):
            q = np.round(mu[kk, j])
            if q != 0:
                B[kk] -= q * B[j]; U[kk] -= q * U[j]
                Bs, mu = gso(B)
        if Bs[kk] @ Bs[kk] >= (delta - mu[kk, kk - 1] ** 2) * (Bs[kk - 1] @ Bs[kk - 1]):
            kk += 1
        else:
            B[[kk, kk - 1]] = B[[kk - 1, kk]]; U[[kk, kk - 1]] = U[[kk - 1, kk]]
            kk = max(kk - 1, 1)
    return B, np.round(U)


def reduce_config(B, s):
    """LLL the cell, carry fractional coordinates (p = s B = s U^{-1} B'), wrap to [0,1), put s_0 at the origin."""
    B2, U = lll(B)
    s2 = s @ np.linalg.inv(U)
    s2 = s2 - s2[0]
    s2 = s2 - np.floor(s2 + 1e-12)
    if np.linalg.det(B2) < 0:
        B2 = -B2; s2 = (-s2) - np.floor(-s2 + 1e-12)
    return B2, s2


# reference lattices (rows), covolume one
def bct(A, C):
    a_, c_ = np.sqrt(A), np.sqrt(C)
    return np.array([[a_, 0, 0], [0, a_, 0], [a_ / 2, a_ / 2, c_ / 2]])

T23 = 2 ** (1 / 3)
LAT = {"mcc": bct(np.sqrt(2), 2.0), "FCC": bct(T23, 2 * T23), "BCC": bct(T23 ** 2, T23 ** 2)}
N_MCC = (1 + np.sqrt(2)) / 2


def supercell(Bl, Hm):
    """Supercell of lattice rows Bl with integer matrix Hm (det k): returns (B = Hm Bl, s) with the k coset points."""
    k = int(round(abs(np.linalg.det(Hm))))
    B = Hm @ Bl
    Hinv = np.linalg.inv(Hm)
    # coset reps of Z^3 / (rows of Hm) Z^3: for a lower-triangular HNF the box 0 <= v_c < Hm[c,c] is complete
    pts = set()
    if np.allclose(Hm, np.tril(Hm)):
        it = np.stack(np.meshgrid(*[np.arange(int(Hm[c, c])) for c in range(3)], indexing="ij"), -1).reshape(-1, 3)
    else:
        M = int(np.abs(Hm).sum(0).max()) + 1
        it = np.stack(np.meshgrid(*[np.arange(-M, M + 1)] * 3, indexing="ij"), -1).reshape(-1, 3)
    for v in it:
        f = v @ Hinv
        f = np.round(f - np.floor(f + 1e-9), 9)
        f = f - np.floor(f + 1e-9)
        pts.add(tuple(f))
    s = np.array(sorted(pts))
    assert len(s) == k, (len(s), k)
    return B, s


def hnf_list(k):
    """All Hermite normal forms (lower triangular) of determinant k: the index-k sublattices of Z^3."""
    out = []
    for d1 in range(1, k + 1):
        if k % d1: continue
        for d2 in range(1, k // d1 + 1):
            if (k // d1) % d2: continue
            d3 = k // (d1 * d2)
            for a21 in range(d2):
                for a31 in range(d3):
                    for a32 in range(d3):
                        out.append(np.array([[d1, 0, 0], [a21, d2, 0], [a31, a32, d3]], float))
    return out


# ---------------------------------------------------------------------------------------------------------------
# Precise mode (it03): fractional points s = P/q + d with P integer (k x 3), q integer, d float offsets.
# S(h) = sum_i w_i + sum_i w_i (e^{2 pi i h.d_i} - 1), w_i = exp(2 pi i (h.P_i mod q)/q).
# The first sum is a sum of q-th roots of unity: it is set to exactly 0 when |sum| < 1e-9 (tier X; for k <= 8 and
# q <= 24 a nonzero such sum is far larger). The second sum is computed with e^{i phi} - 1 = -2 sin^2(phi/2) + i sin phi,
# so its absolute error is ~1e-16 |h.d|. This removes the float64 floor of |S|^2 when d is small.
from fractions import Fraction
from math import lcm

def snap(s, maxden=12, tol=5e-3):
    k = len(s)
    fr = [[None] * 3 for _ in range(k)]
    for i in range(k):
        for c in range(3):
            f = Fraction(float(s[i, c])).limit_denominator(maxden)
            fr[i][c] = f if abs(float(f) - s[i, c]) < tol else Fraction(0)
    q = 1
    for i in range(k):
        for c in range(3):
            q = lcm(q, fr[i][c].denominator)
    P = np.array([[int(fr[i][c] * q) for c in range(3)] for i in range(k)], dtype=np.int64)
    d = s - P / q
    return P, q, d


def S_precise(H, P, q, d):
    """Returns (Sr, Si, C, Sn): S = Sr + i Si and the per-point phase factors e^{i theta_i} = C + i Sn."""
    Hi = H.astype(np.int64)
    r = np.mod(Hi @ P.T, q)                          # (nH, k)
    ang0 = 2 * PI * r / q
    w_r, w_i = np.cos(ang0), np.sin(ang0)
    s0r, s0i = w_r.sum(1), w_i.sum(1)
    z = (s0r * s0r + s0i * s0i) < 1e-18
    s0r[z] = 0.0; s0i[z] = 0.0
    phi = 2 * PI * (H @ d.T)
    em_r = -2 * np.sin(phi / 2) ** 2; em_i = np.sin(phi)
    t_r = w_r * em_r - w_i * em_i; t_i = w_r * em_i + w_i * em_r
    Sr = s0r + t_r.sum(1); Si = s0i + t_i.sum(1)
    C = w_r + t_r; Sn = w_i + t_i
    return Sr, Si, C, Sn


def m_val_p(B, P, q, d, a, enum=None, grad=False):
    """As m_val, with s = P/q + d and the precise structure factor. Gradient wrt B and d."""
    s = P / q + d
    k = len(s)
    if enum is None:
        enum = terms(B, s, a)
    (I, J, N), H = enum
    U = s[J] - s[I] + N
    D = U @ B
    r2 = np.einsum("pc,pc->p", D, D)
    t = np.exp(-PI * a * r2)
    m_real = t.sum() / k
    Binv = np.linalg.inv(B)
    X = H @ Binv.T
    x2 = np.einsum("pc,pc->p", X, X)
    e = np.exp(-PI * a * x2)
    Sr, Si, C, Sn = S_precise(H, P, q, d)
    S2 = Sr * Sr + Si * Si
    m = m_real + (e * S2).sum() / k ** 2
    if not grad:
        return m
    c = (-2 * PI * a / k) * t
    gB = np.einsum("p,pa,pb->ab", c, U, D)
    gD = c[:, None] * (D @ B.T)
    gs = np.zeros_like(s)
    np.add.at(gs, J, gD)
    np.add.at(gs, I, -gD)
    eta = X @ Binv
    cr = (2 * PI * a / k ** 2) * e * S2
    gB += np.einsum("p,pa,pb->ab", cr, eta, X)
    im = Sn * Sr[:, None] - C * Si[:, None]
    gs += np.einsum("p,pi,pc->ic", (-4 * PI / k ** 2) * e, im, H)
    return m, gB, gs


def m_norm_p(B, P, q, d, a, enum=None, grad=False):
    k = len(P)
    lam = (k / abs(np.linalg.det(B))) ** (1.0 / 3.0)
    if not grad:
        return m_val_p(lam * B, P, q, d, a, enum)
    m, gBn, gs = m_val_p(lam * B, P, q, d, a, enum, grad=True)
    G = lam * gBn - (lam / 3.0) * np.sum(gBn * B) * np.linalg.inv(B).T
    return m, G, gs
