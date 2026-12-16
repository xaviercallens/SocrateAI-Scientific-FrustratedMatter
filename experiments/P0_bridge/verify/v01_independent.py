"""P0 verifier, independent re-implementation (does NOT import the producer's arblat.py or it0x scripts).

Usage: python -I v01_independent.py [fault]
  fault in {none, lam23, uexp, noconst, Esmall, signs, d1}: plants one fault; the run must then report FAIL.

Parts
 A. Dictionary [B]: physical two-Gaussian lattice energy at density rho = r rho*, summed directly with
    |x|^2 = rho^(-2/3) y^T G1 y and the physical widths s1, s2, versus the dictionary form
      A1 [ (theta_L(alpha) - 1) + u_eff (theta_L*(q) - 1) ] + A2 (q^(3/2) - 1),
    alpha = a lam^(-1/2), q = a lam^(1/2), lam = r^(4/3), u_eff = (A2/A1) q^(3/2), a = s2/s1.
 B. Theorem T [B at sample points]: 0 < m_a - Phi_a <= E(L)/(pi a) with exact N, N*.
 C. Direction of the density slide [B]: argmin over a few Bain-arc lattices of the PHYSICAL energy (direct sum,
    no Poisson, no dictionary) at s2/s1 = 20, A2/A1 = (s1/s2)^(3/2), rho/rho* in {0.85, 1, 1.15}.

Rigour. Lattice: exact rational Gram G0 (Fractions), covolume-one Gram G1 = G0 / det(G0)^(1/3).
Finite part: all x in Z^3 with 0 < |x|_inf <= K, grouped by the exact rational value x^T G0 x.
Tail (my own bound, different from the producer's): mu0 rational with G0 - mu0 I positive definite (exact Sylvester),
mu = mu0 det(G0)^(-1/3) <= lambda_min(G1). #{x : |x|_inf = n} = 24 n^2 + 2 and |x|^2 >= n^2, so with b = c mu
  sum_{|x|_inf > K} e^{-c x^T G1 x} <= sum_{n > K} (24 n^2 + 2) e^{-b n^2} <= t(K+1) / (1 - r),
  t(n) = (24 n^2 + 2) e^{-b n^2},  r = ((K+2)/(K+1))^2 e^{-b (2K+3)} (ratio bound, decreasing in n), r < 1 asserted.
Exact minimum of a rational form: x_i^2 <= R (G0^-1)_ii for every x with x^T G0 x <= R.
"""
import sys, itertools, math
from fractions import Fraction as Fr
from flint import arb, ctx

ctx.prec = 320
PI = arb.pi()
FAULT = sys.argv[1] if len(sys.argv) > 1 else "none"


def det3(G):
    return (G[0][0] * (G[1][1] * G[2][2] - G[1][2] * G[2][1]) - G[0][1] * (G[1][0] * G[2][2] - G[1][2] * G[2][0])
            + G[0][2] * (G[1][0] * G[2][1] - G[1][1] * G[2][0]))


def inv3(G):
    d = det3(G)
    C = [[None] * 3 for _ in range(3)]
    for i in range(3):
        for j in range(3):
            m = [[G[r][c] for c in range(3) if c != j] for r in range(3) if r != i]
            C[j][i] = (-1) ** (i + j) * (m[0][0] * m[1][1] - m[0][1] * m[1][0]) / d
    return C


def posdef(G):
    return G[0][0] > 0 and G[0][0] * G[1][1] - G[0][1] * G[1][0] > 0 and det3(G) > 0


def mu_lower(G):
    """rational mu0 > 0 with G - mu0 I positive definite (bisection on rationals, exact test)."""
    lo, hi = Fr(0), min(G[i][i] for i in range(3))
    for _ in range(40):
        mid = (lo + hi) / 2
        if posdef([[G[i][j] - (mid if i == j else 0) for j in range(3)] for i in range(3)]):
            lo = mid
        else:
            hi = mid
    assert lo > 0
    return lo


def qf(G, x):
    return sum(G[i][j] * x[i] * x[j] for i in range(3) for j in range(3))


def exact_min(G):
    R = min(G[i][i] for i in range(3))
    Gi = inv3(G)
    B = [int(math.isqrt(int(math.floor(R * Gi[i][i]))) + 1) for i in range(3)]
    best = R
    for x in itertools.product(*[range(-b, b + 1) for b in B]):
        if any(x):
            v = qf(G, x)
            if v < best:
                best = v
    return best


class Lat:
    def __init__(self, name, G0):
        self.name, self.G0 = name, [[Fr(v) for v in r] for r in G0]
        self.d = det3(self.G0)
        self.Gi = inv3(self.G0)
        self.sc = arb(self.d.numerator) / arb(self.d.denominator)
        self.sc = self.sc ** (arb(-1) / 3)            # det^(-1/3)
        self.mu0, self.mui = mu_lower(self.G0), mu_lower(self.Gi)
        self.cache = {}
        n0, n1 = exact_min(self.G0), exact_min(self.Gi)
        self.N = arb(n0.numerator) / n0.denominator * self.sc
        self.Ns = arb(n1.numerator) / n1.denominator / self.sc

    def values(self, dual, K):
        key = (dual, K)
        if key not in self.cache:
            G = self.Gi if dual else self.G0
            D = 1
            for r in G:
                for v in r:
                    D = D * v.denominator // math.gcd(D, v.denominator)
            Gint = [[int(v * D) for v in r] for r in G]
            cnt = {}
            rng = range(-K, K + 1)
            g00, g01, g02, g11, g12, g22 = Gint[0][0], Gint[0][1], Gint[0][2], Gint[1][1], Gint[1][2], Gint[2][2]
            for x in rng:
                for y in rng:
                    p = g00 * x * x + 2 * g01 * x * y + g11 * y * y
                    lx = 2 * (g02 * x + g12 * y)
                    for z in rng:
                        n = p + z * (lx + g22 * z)
                        cnt[n] = cnt.get(n, 0) + 1
            cnt[0] -= 1
            if cnt[0] == 0:
                del cnt[0]
            self.cache[key] = (D, cnt)
        return self.cache[key]

    def theta_m1(self, t, dual=False, coef=None):
        """sum_{y != 0} exp(-coef * y^T G1 y) with coef = pi t (G1 = covolume-one Gram of L or L*)."""
        c = PI * t if coef is None else coef
        scale = (arb(1) / self.sc) if dual else self.sc      # G1 = scale * G (G = G0 or G0^-1)
        mu = (self.mui if dual else self.mu0)
        b = c * scale * (arb(mu.numerator) / mu.denominator)
        # choose K: b K^2 >= c*scale*(minimum) + 260  (relative tail < e^-260 of the leading term)
        Nmin = (self.Ns if dual else self.N)
        need = ((c * Nmin + 260) / b).upper()
        K = int(math.ceil(math.sqrt(float(need)))) + 1
        D, cnt = self.values(dual, K)
        cs = c * scale / D
        s = arb(0)
        for n, m in cnt.items():
            s += m * (-cs * n).exp()
        k1 = K + 1
        r = arb(k1 + 1) ** 2 / arb(k1) ** 2 * (-b * (2 * K + 3)).exp()
        assert r < 1
        T = (24 * arb(k1) ** 2 + 2) * (-b * k1 * k1).exp() / (1 - r)
        T = T.upper()
        return s + arb(0, T)


def bct(tau):
    tau = Fr(tau)
    return [[1, 0, Fr(1, 2)], [0, 1, Fr(1, 2)], [Fr(1, 2), Fr(1, 2), (2 + tau) / 4]]


LATS = [Lat("BCC", bct(1)), Lat("BCT(7/5)", bct(Fr(7, 5))), Lat("BCT(3/2)", bct(Fr(3, 2))), Lat("FCC", bct(2)),
        Lat("randA", [[Fr(13, 10), Fr(2, 7), Fr(-1, 3)], [Fr(2, 7), Fr(9, 10), Fr(1, 5)], [Fr(-1, 3), Fr(1, 5), Fr(11, 10)]]),
        Lat("randB", [[Fr(1), Fr(1, 3), Fr(1, 4)], [Fr(1, 3), Fr(17, 10), Fr(-2, 5)], [Fr(1, 4), Fr(-2, 5), Fr(7, 3)]])]

fails = 0
undec = 0


def contains0(x):
    return x.contains(0)


# sanity: N, N* of BCT against the closed forms
for L, tau in zip(LATS[:4], [1, Fr(7, 5), Fr(3, 2), 2]):
    t = arb(tau.numerator) / tau.denominator if isinstance(tau, Fr) else arb(tau)
    Nf = ((2 + t) ** 3 / (16 * t)) ** (arb(1) / 3)
    Nsf = ((t + 1) ** 3 / (4 * t * t)) ** (arb(1) / 3)
    ok = (L.N - Nf).contains(0) and (L.Ns - Nsf).contains(0)
    print(f"closed forms {L.name}: N={L.N.mid()} N*={L.Ns.mid()} match={ok}")
    fails += (not ok)

# ---------------- Part A: dictionary ----------------
print("== Part A: dictionary (physical direct sum vs dictionary form)")
params = [(Fr(1), Fr(4), Fr(1), Fr(3, 10)), (Fr(1, 2), Fr(5, 2), Fr(2), Fr(1, 7)), (Fr(3, 4), Fr(9, 4), Fr(1), Fr(5))]
ratios = [Fr(1), Fr(1, 2), Fr(3, 2)]
worstA = 0.0
for (s1q, s2q, A1q, A2q) in params:
    s1, s2, A1, A2 = [arb(v.numerator) / v.denominator for v in (s1q, s2q, A1q, A2q)]
    a = s2 / s1
    rhostar = (PI * s1 * s2) ** (arb(-3) / 2)
    for rq in ratios:
        r = arb(rq.numerator) / rq.denominator
        rho = r * rhostar
        lam = r ** (arb(4) / 3) if FAULT != "lam23" else r ** (arb(2) / 3)
        alpha, q = a / lam.sqrt(), a * lam.sqrt()
        ueff = (A2 / A1) * q ** (arb(3) / 2) if FAULT != "uexp" else (A2 / A1) * q ** (arb(-3) / 2)
        const = A2 * (q ** (arb(3) / 2) - 1) if FAULT != "noconst" else arb(0)
        for L in LATS:
            rm23 = rho ** (arb(-2) / 3)
            Ephys = A1 * L.theta_m1(None, coef=rm23 / s1 ** 2) + A2 * L.theta_m1(None, coef=rm23 / s2 ** 2)
            Edict = A1 * (L.theta_m1(alpha) + ueff * L.theta_m1(q, dual=True)) + const
            diff = Ephys - Edict
            rel = abs(diff) / abs(Ephys)
            if not contains0(diff):
                fails += 1
                print(f"  FAIL {L.name} s=({s1q},{s2q}) A=({A1q},{A2q}) r={rq}: diff={diff}")
            worstA = max(worstA, float(rel.upper()))
print(f"Part A worst relative |diff| upper bound: {worstA:.3e}")

# ---------------- Part B: Theorem T ----------------
print("== Part B: 0 < m_a - Phi_a <= E/(pi a)")
nB = 0
for L in LATS:
    K1 = max(L.theta_m1(1), L.theta_m1(1, dual=True))
    E = (2 * K1).log() + PI * max(L.N, L.Ns)
    if FAULT == "Esmall":
        E = E - PI * max(L.N, L.Ns)        # drops the e^{pi N} factor of Lemma 1: must break the bound
    for aq in (8, 20, 60):
        for lq in (Fr(9, 10), Fr(1), Fr(11, 10)):
            for uq in (Fr(1, 10), Fr(10)):
                a = arb(aq); lam = arb(lq.numerator) / lq.denominator; u = arb(uq.numerator) / uq.denominator
                W = L.theta_m1(a) + u * L.theta_m1(lam * a, dual=True)
                Phi = -W.log() / (PI * a)
                sa = u.log() / (PI * a)
                if FAULT == "signs":
                    sa = -sa
                m = min(L.N, lam * L.Ns - sa)
                g = m - Phi
                ok_lo = g > 0
                ok_hi = (E / (PI * a) - g) > 0
                nB += 1
                if not (ok_lo and ok_hi):
                    if (g > 0 or g < 0) and ((E / (PI * a) - g) > 0 or (E / (PI * a) - g) < 0):
                        fails += 1
                        print(f"  FAIL {L.name} a={aq} lam={lq} u={uq}: m-Phi={g.mid()} bound={(E/(PI*a)).mid()}")
                    else:
                        undec += 1
                        print(f"  UNDECIDED {L.name} a={aq} lam={lq} u={uq}")
print(f"Part B cases {nB}")

# ---------------- Part C: direction, physical energy directly ----------------
print("== Part C: physical argmin over arc samples, s2/s1 = 20, A2/A1 = (s1/s2)^(3/2)")
s1, s2 = arb(1), arb(20)
A1, A2 = arb(1), (s1 / s2) ** (arb(3) / 2)
rhostar = (PI * s1 * s2) ** (arb(-3) / 2)
arc = [Lat("BCC", bct(1)), Lat("BCT(6/5)", bct(Fr(6, 5))), Lat("BCT(7/5)", bct(Fr(7, 5))),
       Lat("BCT(17/10)", bct(Fr(17, 10))), Lat("FCC", bct(2))]
expect = {Fr(17, 20): "BCC", Fr(1): "BCT(7/5)", Fr(23, 20): "FCC"}
if FAULT == "d1":
    expect = {Fr(17, 20): "FCC", Fr(1): "BCT(7/5)", Fr(23, 20): "BCC"}   # D1's wording: must FAIL
for rq, exp_name in expect.items():
    rho = arb(rq.numerator) / rq.denominator * rhostar
    rm23 = rho ** (arb(-2) / 3)
    Es = []
    for L in arc:
        E = A1 * L.theta_m1(None, coef=rm23 / s1 ** 2) + A2 * L.theta_m1(None, coef=rm23 / s2 ** 2)
        Es.append((L.name, E))
    best = Es[0]
    for nm, E in Es[1:]:
        if E < best[1]:
            best = (nm, E)
    # certify strictness against all others
    strict = all((E - best[1]) > 0 for nm, E in Es if nm != best[0])
    E0 = Es[0][1]
    print(f"  rho/rho*={float(rq):.2f} lam={float(rq)**(4/3):.4f}: argmin={best[0]} (certified strict: {strict}); "
          + " ".join(f"{nm}:{((E - best[1]) / (E0 * 0 + 1)).mid().str(4, radius=False)}" for nm, E in Es))
    if best[0] != exp_name or not strict:
        fails += 1
        print(f"  FAIL direction: expected {exp_name}")

print(f"SUMMARY fault={FAULT} failures={fails} undecided={undec}")
print("VERDICT", "PASS" if fails == 0 and undec == 0 else "FAIL")
