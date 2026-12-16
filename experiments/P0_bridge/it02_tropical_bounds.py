"""P0 it02: Arb check of the two-sided weighted tropical bound (RESULT.md, Lemma T1/T2).

Usage: python -I it02_tropical_bounds.py SEED NRAND
W(L) = (theta_L(a) - 1) + u (theta_{L*}(lambda a) - 1),  Phi = -log W / (pi a),
s_a = log(u)/(pi a),  m = min(N(L), lambda N(L*) - s_a),
E(L) = log(2 K(L)) + pi max(N, N*),  K(L) = max(theta_L(1) - 1, theta_{L*}(1) - 1)     (needs lambda a >= 1).
Claim:  0 < m - Phi <= E(L)/(pi a).   Certified (Arb, rigorous tails) on Bain-arc points and random lattices,
a in {10, 20, 40, 80, 160}, lambda in {0.9, 1, 1.03, 1.1}, u in {1/10, 1, 10}.
Planted control: the UNWEIGHTED m_unw = min(N, N* - s_a) in place of m must be certified to violate the claim for
some lambda != 1 at large a (otherwise the check could not see the weight).
Also prints pi a (m - Phi), which should approach log(number of minimal vectors on the active side) [X, diagnostic].
"""
import sys, os, random, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, fmpq
from arblat import bct, random_lattice, PI

seed, nrand = int(sys.argv[1]), int(sys.argv[2])
rng = random.Random(seed)
A = [10, 20, 40, 80, 160]
LAMS = [fmpq(9, 10), fmpq(1), fmpq(103, 100), fmpq(11, 10)]
US = [fmpq(1, 10), fmpq(1), fmpq(10)]

lats = [bct(t) for t in (fmpq(1), fmpq(6, 5), fmpq(4, 3), fmpq(99, 70), fmpq(3, 2), fmpq(7, 4), fmpq(2))]
lats += [random_lattice(rng, f"rand{k}") for k in range(nrand)]


def amin(x, y):
    return (x + y - abs(x - y)) / 2


n_ok = n_fail = n_undec = 0
ctrl_viol = 0; ctrl_cases = 0
worst_ratio = 0.0
t0 = time.time()
for L in lats:
    N, Nd = L.N(), L.Nd()
    K = L.theta1(1)
    Kd = L.theta1(1, dual=True)
    Kmax = (K + Kd + abs(K - Kd)) / 2
    E = (2 * Kmax).log() + PI * (N + Nd + abs(N - Nd)) / 2
    kp, kd = L.kiss(), L.kiss(True)
    rows = []
    for a in A:
        for lam in LAMS:
            for u in US:
                aa, la, ua = arb(a), arb(lam), arb(u)
                W = L.theta1(aa) + ua * L.theta1(la * aa, dual=True)
                Phi = -W.log() / (PI * aa)
                sa = ua.log() / (PI * aa)
                m = amin(N, la * Nd - sa)
                gap = m - Phi
                bound = E / (PI * aa)
                lo_ok = gap > 0
                hi_ok = bound - gap > 0
                if lo_ok and hi_ok:
                    n_ok += 1
                elif (gap < 0) or (bound - gap < 0):
                    n_fail += 1
                    print("  FAIL", L.name, a, lam, u, gap, bound)
                else:
                    n_undec += 1
                    print("  UNDECIDED", L.name, a, lam, u, gap, bound)
                worst_ratio = max(worst_ratio, float((gap / bound).mid()))
                if lam != 1:
                    ctrl_cases += 1
                    gu = amin(N, Nd - sa) - Phi
                    if (gu < 0) or (bound - gu < 0):
                        ctrl_viol += 1
                if lam == 1 and u == 1 or a == 160:
                    rows.append((a, lam, u, float((PI * aa * gap).mid()), float(gap.mid()), float(bound.mid())))
    print(f"{L.name:16s} N={float(N.mid()):.6f} N*={float(Nd.mid()):.6f} kiss={kp}/{kd} E={float(E.mid()):.3f} "
          f"t={time.time() - t0:.0f}s", flush=True)
    for r in rows:
        if r[0] == 160 or r[1] == 1:
            print(f"    a={r[0]:4d} lam={str(r[1]):7s} u={str(r[2]):5s} pi*a*(m-Phi)={r[3]:9.5f} m-Phi={r[4]:.3e} "
                  f"bound={r[5]:.3e}")
print(f"SUMMARY cases={n_ok + n_fail + n_undec} certified_ok={n_ok} certified_fail={n_fail} undecided={n_undec} "
      f"max (m-Phi)/bound={worst_ratio:.3f}")
print(f"CONTROL unweighted min(N, N*-s): certified violations {ctrl_viol}/{ctrl_cases} (must be > 0)")
print("VERDICT", "PASS" if n_fail == 0 and n_undec == 0 and ctrl_viol > 0 else "FAIL")
