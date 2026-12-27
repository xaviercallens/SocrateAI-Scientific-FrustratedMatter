"""Mutant 2 (copied from experiments/E_real_axis_sign/sign_real_axis.py):
Zeros out all direct-space shells a[n] for n >= 8 (53 out of 60 shells deleted, including the second
non-empty shell a(8) = +12 of zinc blende!) while leaving the tail bound t1 unchanged at N = 60."""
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
    # MUTATION 2: zero out all direct shells n >= 8 without adjusting tail bound t1!
    for n in range(8, N + 1):
        a[n] = 0
    cell = [(c, q(c)) for c in itertools.product(range(P), repeat=3) if q(c)]
    assert sum(v for _, v in cell) == 0, "cell not neutral"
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

class Zfun:
    def __init__(self, name, mutant=None):
        self.name = name; self.mutant = mutant
        self.N = 60; self.M = 400 if name == "nacl" else 1600
        self.P, self.a, self.D = tables(name, self.N, self.M, flip2=(mutant == "flip2"))
        self.t1 = arb(2) * arb(self.N + 1) ** arb("1.5") * (-arb.pi() * self.N).exp()
        self.t2 = arb(1700) * arb(self.M + 1).sqrt() * (-arb.pi() * self.M / 16).exp()
        self.shift = None
    def __call__(self, s):
        assert s.lower() >= arb(1) / 2 and s.upper() <= arb(5) / 2
        pi = arb.pi(); tot = arb(0)
        def hull(x, a):
            lo, hi = a.lower(), a.upper()
            L = (x ** (-lo) * x.gamma_upper(lo)).lower(); U = (x ** (-hi) * x.gamma_upper(hi)).upper()
            return (L + U) / 2 + arb(0, 1) * (U - L) / 2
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
    from fractions import Fraction
    lo, hi = Fraction(lo), Fraction(hi)
    n0 = max(1, int((hi - lo) / Fraction(str(first))) + 1)
    todo = [(lo + (hi - lo) * i / n0, lo + (hi - lo) * (i + 1) / n0) for i in range(n0)]
    done = 0; bad = []; evals = 0; smallest = hi - lo; worst = None
    while todo:
        a, b = todo.pop()
        A = arb(a.numerator) / a.denominator; B = arb(b.numerator) / b.denominator
        s = (A + B) / 2 + arb(0, 1) * (B - A) / 2
        z = Z(s); evals += 1
        if z.upper() < 0:
            done += 1; smallest = min(smallest, b - a)
            if worst is None or z.upper() > worst: worst = z.upper()
        elif z.lower() > 0:
            bad.append((float(a), float(b), "CERTIFIED POSITIVE " + str(z)))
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
        _p = _F(plant); Z.shift = Z(arb(_p.numerator) / _p.denominator)
    print(f"[MUTANT 2: zero_shells_ge8] crystal {name}  interval [{lo}, {hi}]")
    done, bad, st = certify(Z, lo, hi)
    print(f"boxes certified negative: {done}   undecided at width 1e-6: {len(bad)}   evaluations: {st['evals']}")
    print(f"smallest certified box: {st['smallest_box']:.3g}   largest certified upper bound of Z: {st['largest_upper_bound']}")
    print("RESULT:", "Z < 0 CERTIFIED on the whole interval" if not bad else "NOT CERTIFIED")
    sys.exit(0 if not bad else 1)
