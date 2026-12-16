"""Rigorous lattice sums in Arb (python-flint), P0_bridge.

A lattice is given by an exact RATIONAL Gram matrix G0 (fmpq_mat, positive definite) of some basis; the covolume-one
lattice L has Gram G = sc * G0 with sc = det(G0)^(-1/3) (an arb ball). The dual L* (covolume one) has Gram
G* = G0^(-1) * det(G0)^(1/3) = sc^(-1) * G0^(-1).

Theta-type sums  S(G0, sc, t) = sum_{x in Z^3, x != 0} exp(-pi t sc x^T G0 x)  are computed as
  (exact finite part over 0 < |x|_inf <= K, grouped by the exact integer value n = den * x^T G0 x)
  + a certified tail ball [0, T], with
  T = 3 * 2 * e^{-c (K+1)^2} / (1 - e^{-c (K+1)}) * (1 + sqrt(pi/c))^2,   c = pi t sc mu0,
where mu0 is a rational certified lower bound of the smallest eigenvalue of G0 (exact Sylvester test on G0 - mu0 I).
Justification: x^T G0 x >= mu0 |x|^2; {|x|_inf > K} is inside the union over i of {|x_i| > K};
sum_{|n| > K} e^{-c n^2} <= 2 e^{-c(K+1)^2} / (1 - e^{-c(K+1)}) (n^2 >= (K+1) n for n >= K+1);
sum_{m in Z} e^{-c m^2} <= 1 + 2 * (1/2) sqrt(pi/c).
Minimal norms are exact rationals times sc (or 1/sc): the enumeration radius K' is certified by
mu0 (K'+1)^2 > (candidate minimum) exactly in Q.
"""
from flint import arb, fmpq, fmpq_mat, fmpz, ctx
import itertools, math

ctx.prec = 200
PI = arb.pi()


def fq(x):
    return x if isinstance(x, fmpq) else fmpq(x) if not isinstance(x, tuple) else fmpq(*x)


def gram_from_basis(rows):
    """rows: list of 3 rational vectors (tuples of fmpq/int). Returns fmpq_mat Gram = B B^T."""
    B = fmpq_mat(3, 3, [fq(v) for r in rows for v in r])
    return B * B.transpose()


def leading_minors_positive(M):
    m = [[M[i, j] for j in range(3)] for i in range(3)]
    d1 = m[0][0]
    d2 = m[0][0] * m[1][1] - m[0][1] * m[1][0]
    d3 = M.det()
    return d1 > 0 and d2 > 0 and d3 > 0


def certified_mu(G0):
    """Rational mu0 > 0 with G0 - mu0 I positive definite (exact). Bisection on a rational grid."""
    assert leading_minors_positive(G0), "Gram not positive definite"
    I = fmpq_mat(3, 3, [1, 0, 0, 0, 1, 0, 0, 0, 1])
    hi = min(G0[i, i] for i in range(3))  # lambda_min <= min diagonal
    lo = fmpq(0)
    for _ in range(30):
        mid = (lo + hi) / 2
        if leading_minors_positive(G0 - mid * I):
            lo = mid
        else:
            hi = mid
    # round lo down to a simple rational, keep certification
    mu = fmpq(int(lo * 2 ** 20), 2 ** 20)
    assert mu > 0 and leading_minors_positive(G0 - mu * I)
    return mu


class Lat:
    """Covolume-one lattice from a rational Gram matrix G0 of any basis."""

    def __init__(self, G0, name=""):
        self.name = name
        self.G0 = G0
        self.D0 = G0.det()                       # exact rational > 0
        self.sc = arb(self.D0) ** (arb(-1) / 3)  # det(G0)^(-1/3)
        self.G0i = G0.inv()
        self.mu = certified_mu(G0)
        self.mui = certified_mu(self.G0i)
        self._cache = {}

    # integer form: den * x^T G0 x for a common denominator den
    @staticmethod
    def _intform(G):
        den = 1
        for i in range(3):
            for j in range(3):
                qq = int(G[i, j].q)
                den = den * qq // math.gcd(den, qq)
        Q = [[int(G[i, j] * den) for j in range(3)] for i in range(3)]
        for i in range(3):
            for j in range(3):
                assert fmpq(Q[i][j], den) == G[i, j]
        return den, Q

    def _counts(self, dual, K):
        key = (dual, K)
        if key in self._cache:
            return self._cache[key]
        G = self.G0i if dual else self.G0
        den, Q = self._intform(G)
        q00, q11, q22 = Q[0][0], Q[1][1], Q[2][2]
        q01, q02, q12 = 2 * Q[0][1], 2 * Q[0][2], 2 * Q[1][2]
        cnt = {}
        rng = range(-K, K + 1)
        for x0 in rng:
            for x1 in rng:
                base = q00 * x0 * x0 + q11 * x1 * x1 + q01 * x0 * x1
                l0 = q02 * x0 + q12 * x1
                for x2 in rng:
                    if x0 == 0 and x1 == 0 and x2 == 0:
                        continue
                    n = base + q22 * x2 * x2 + l0 * x2
                    cnt[n] = cnt.get(n, 0) + 1
        self._cache[key] = (den, cnt)
        return den, cnt

    def minnorm(self, dual=False):
        """Exact minimal squared norm of G0 (or G0^-1), as fmpq, certified by the eigenvalue bound."""
        G = self.G0i if dual else self.G0
        mu = self.mui if dual else self.mu
        K = 1
        while True:
            den, cnt = self._counts(dual, K)
            m = fmpq(min(cnt), den)
            if mu * (K + 1) ** 2 > m:
                return m
            K += 1

    def N(self):
        return arb(self.minnorm(False)) * self.sc

    def Nd(self):
        return arb(self.minnorm(True)) / self.sc

    def kiss(self, dual=False):
        G = self.G0i if dual else self.G0
        m = self.minnorm(dual)
        K = 1
        mu = self.mui if dual else self.mu
        while not (mu * (K + 1) ** 2 > m):
            K += 1
        den, cnt = self._counts(dual, K)
        return cnt[int(m * den)]

    def theta1(self, t, dual=False, bits=230):
        """Certified enclosure of theta(t) - 1 = sum_{x != 0} exp(-pi t |x|^2) on L (or L*), covolume one, t arb > 0."""
        t = arb(t)
        sc = (arb(1) / self.sc) if dual else self.sc
        mu = self.mui if dual else self.mu
        c = PI * t * sc * arb(mu)
        # choose K with c (K+1)^2 >= bits * log 2  (using the midpoint as a hint only; the tail below is rigorous)
        cm = float(c.mid())
        # target: tail <= 2^-bits relative to the leading term e^{-pi t N}
        lead = float((PI * t * (self.Nd() if dual else self.N())).mid())
        K = max(1, int(math.ceil(math.sqrt((bits * math.log(2) + lead) / cm))) - 1)
        den, cnt = self._counts(dual, K)
        C = PI * t * sc / den
        s = arb(0)
        for n, k in cnt.items():
            s += k * (-C * n).exp()
        K1 = arb(K + 1)
        T = 6 * (-c * K1 * K1).exp() / (1 - (-c * K1).exp()) * (1 + (PI / c).sqrt()) ** 2
        assert T.upper() < 1  # sanity
        return s + ball01(T)


def ball01(T):
    """A ball containing [0, T_upper] (radius rounded up by Arb, so it is a superset)."""
    h = arb(T.upper()) / 2
    b = arb(h.mid(), h.mid())
    assert b.contains(0) and b.contains(arb(T.upper()))
    return b


def bct(tau):
    """BCT lattice with (c/a)^2 = tau (rational), basis (1,0,0), (0,1,0), (1/2,1/2,sqrt(tau)/2); Gram is rational."""
    tau = fq(tau)
    h = fmpq(1, 2)
    G = fmpq_mat(3, 3, [1, 0, h, 0, 1, h, h, h, (2 + tau) / 4])
    return Lat(G, f"BCT(tau={tau})")


def random_lattice(rng, name=""):
    """Random rational basis with small integer entries / 8 (Python random.Random rng)."""
    while True:
        rows = [tuple(fmpq(rng.randint(-24, 24), 8) for _ in range(3)) for _ in range(3)]
        G0 = gram_from_basis(rows)
        if G0.det() == 0:
            continue
        L = Lat(G0, name)
        # keep moderately conditioned lattices (dual minimum not tiny) so enumeration stays small
        if float(L.N().mid()) > 0.35 and float(L.Nd().mid()) > 0.35:
            return L
