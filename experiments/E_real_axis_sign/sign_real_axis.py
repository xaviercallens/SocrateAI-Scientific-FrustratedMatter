"""Track E (prereg/E_real_axis_sign.md): sign of the charged lattice sums Z_X(sigma) on a real interval, in Arb ball arithmetic.

Z_X(s) = sum_{x != 0} q(x) |x|^(-2s), continued by splitting the Mellin integral of the theta series at 1 and integrating term
by term (Poisson summation on the period lattice P Z^3):

  pi^(-s) Gamma(s) Z(s) = sum_{n>=1} a(n) (pi n)^(-s) Gamma(s, pi n)
                         + P^(-3) sum_{m>=1} D(m) x_m^(s-3/2) Gamma(3/2 - s, x_m)  -  1/s,      x_m = pi m / P^2,
  a(n) = sum_{|x|^2=n} q(x),   D(m) = sum_{|k|^2=m} S(k),   S(k) = sum_{c in cell} q(c) exp(2 pi i k.c / P)   (S(0) = 0: neutral).

Truncation (s real in [1/2, 5/2]; proofs in RESULT.md): the first sum cut at n <= N has a tail below 2 (N+1)^(3/2) exp(-pi N);
the second cut at m <= M has a tail below 1700 (M+1)^(1/2) exp(-pi M / 16). Both are added to the ball.
python-flint: x.gamma_upper(s) is Gamma(s, x) with x = self.
Usage: sign_real_axis.py <nacl|cscl|zns> <lo> <hi> [--mutant drop_pole|flip2|plant:<sigma0>]
Exit code 0 only if every box is certified negative."""
import sys, itertools
from flint import arb, ctx
ctx.prec = 110

def charge(name):
    if name == "nacl": return 2, (lambda x: 1 if sum(x) % 2 == 0 else -1)
    if name == "cscl":
        return 4, (lambda x: 1 if all(c % 2 == 0 for c in x) else (-1 if all(c % 2 == 1 for c in x) else 0))
    if name == "zns":
        def q(x):
            if all(c % 2 == 0 for c in x): return 1 if (sum(x) // 2) % 2 == 0 else 0
            if all(c % 2 == 1 for c in x): return -1 if (sum(c - 1 for c in x) // 2) % 2 == 0 else 0
            return 0
        return 4, q
    raise SystemExit("unknown crystal")

def tables(name, N, M, flip2=False):
    P, q = charge(name)
    R = int(N ** 0.5) + 1
    a = [0] * (N + 1)
    for x in itertools.product(range(-R, R + 1), repeat=3):
        n = x[0] ** 2 + x[1] ** 2 + x[2] ** 2
        if 0 < n <= N: a[n] += q(x)
    if flip2: a[2] = -a[2]
    cell = [(c, q(c)) for c in itertools.product(range(P), repeat=3) if q(c)]
    assert sum(v for _, v in cell) == 0, "cell not neutral"
    # S(k) depends on k mod P; phases are powers of exp(2 pi i / P), P in {2, 4}: count them exactly
    S = {}
    for k in itertools.product(range(P), repeat=3):
        cnt = [0] * P
        for c, v in cell: cnt[(k[0] * c[0] + k[1] * c[1] + k[2] * c[2]) % P] += v
        if P == 2: re, im = cnt[0] - cnt[1], 0
        else: re, im = cnt[0] - cnt[2], cnt[1] - cnt[3]
        S[k] = (re, im)
    R = int(M ** 0.5) + 1
    D = [0] * (M + 1); Dim = [0] * (M + 1)
    for k in itertools.product(range(-R, R + 1), repeat=3):
        m = k[0] ** 2 + k[1] ** 2 + k[2] ** 2
        if 0 < m <= M:
            re, im = S[(k[0] % P, k[1] % P, k[2] % P)]; D[m] += re; Dim[m] += im
    assert not any(Dim), "imaginary parts do not cancel"
    return P, a, D

def hull(x, a):
    """Enclosure of x^(-a') Gamma(a', x) for every a' in the ball a (increasing in a'). Moved to module level on
    25 Dec 2026, text unchanged, so that controls_enclosure.py can test it (LOG.md, item 7)."""
    lo, hi = a.lower(), a.upper()
    L = (x ** (-lo) * x.gamma_upper(lo)).lower(); U = (x ** (-hi) * x.gamma_upper(hi)).upper()
    return (L + U) / 2 + arb(0, 1) * (U - L) / 2
class Zfun:
    def __init__(self, name, mutant=None):
        self.name = name; self.mutant = mutant
        self.N = 60; self.M = 400 if name == "nacl" else 1600
        self.P, self.a, self.D = tables(name, self.N, self.M, flip2=(mutant == "flip2"))
        self.t1 = arb(2) * arb(self.N + 1) ** arb("1.5") * (-arb.pi() * self.N).exp()
        self.t2 = arb(1700) * arb(self.M + 1).sqrt() * (-arb.pi() * self.M / 16).exp()
        self.shift = None
    def __call__(self, s):
        """s: arb ball inside [1/2, 5/2]. Returns a ball containing Z(s') for every s' in s.
        Amendment of 25 Dec 2026 (LOG.md): each term x^(-a) Gamma(a, x) = int_1^inf u^(a-1) exp(-x u) du is increasing in a,
        so on a ball of a it is enclosed by its values at the two end points. The first version evaluated gamma_upper on the
        ball itself, which loses all precision near a = 0, that is near s = 3/2."""
        assert s.lower() >= arb(1) / 2 and s.upper() <= arb(5) / 2
        pi = arb.pi(); tot = arb(0)
        for n in range(1, self.N + 1):
            if self.a[n]: tot += self.a[n] * hull(pi * n, s)
        h = arb(3) / 2 - s; sec = arb(0)
        for m in range(1, self.M + 1):
            if self.D[m]: sec += self.D[m] * hull(pi * m / (self.P * self.P), h)
        tot += sec / self.P ** 3
        if self.mutant != "drop_pole": tot -= 1 / s
        err = self.t1 + self.t2
        tot += arb(0, float(err.upper()) * 1.0000001)
        z = pi ** s / s.gamma() * tot
        return z - self.shift if self.shift is not None else z

def certify(Z, lo, hi, min_width=1e-6, first=0.01):
    """Bisect [lo, hi] (decimal strings) until Z < 0 is certified on every box. Returns (certified boxes, undecided boxes, stats)."""
    from fractions import Fraction
    lo, hi = Fraction(lo), Fraction(hi)
    n0 = max(1, int((hi - lo) / Fraction(str(first))) + 1)
    todo = [(lo + (hi - lo) * i / n0, lo + (hi - lo) * (i + 1) / n0) for i in range(n0)]
    done = 0; bad = []; evals = 0; smallest = hi - lo; worst = None
    while todo:
        a, b = todo.pop()
        A = arb(a.numerator) / a.denominator; B = arb(b.numerator) / b.denominator
        s = (A + B) / 2 + arb(0, 1) * (B - A) / 2          # ball containing [a, b]
        z = Z(s); evals += 1
        if z.upper() < 0:
            done += 1; smallest = min(smallest, b - a)
            if worst is None or z.upper() > worst: worst = z.upper()
        elif z.lower() > 0:
            bad.append((float(a), float(b), "CERTIFIED POSITIVE " + str(z)))   # a positive box refutes "negative": no refinement
        elif b - a <= Fraction(str(min_width)):
            bad.append((float(a), float(b), str(z)))
        else:
            c = (a + b) / 2; todo += [(a, c), (c, b)]
    return done, bad, dict(evals=evals, smallest_box=float(smallest), largest_upper_bound=str(worst))

if __name__ == "__main__":
    name, lo, hi = sys.argv[1], sys.argv[2], sys.argv[3]
    mutant = sys.argv[5] if len(sys.argv) > 5 and sys.argv[4] == "--mutant" else None
    plant = None
    if mutant and mutant.startswith("plant:"): plant = mutant.split(":")[1]; mutant = None
    Z = Zfun(name, mutant)
    if plant is not None:
        from fractions import Fraction as _F
        _p = _F(plant); Z.shift = Z(arb(_p.numerator) / _p.denominator)   # g = Z - Z(sigma0) has a real zero at sigma0
    print(f"crystal {name}  interval [{lo}, {hi}]  mutant {mutant or plant and 'plant:' + plant or 'none'}  N={Z.N} M={Z.M} P={Z.P}  prec={ctx.prec}")
    print(f"first coefficients a(1..8) = {Z.a[1:9]}   truncation tails: {Z.t1.upper()} + {Z.t2.upper()}")
    done, bad, st = certify(Z, lo, hi)
    print(f"boxes certified negative: {done}   undecided at width 1e-6: {len(bad)}   evaluations: {st['evals']}")
    print(f"smallest certified box: {st['smallest_box']:.3g}   largest certified upper bound of Z: {st['largest_upper_bound']}")
    for b in bad[:5]: print("  undecided box", b)
    print("RESULT:", "Z < 0 CERTIFIED on the whole interval" if not bad else "NOT CERTIFIED")
    sys.exit(0 if not bad else 1)
