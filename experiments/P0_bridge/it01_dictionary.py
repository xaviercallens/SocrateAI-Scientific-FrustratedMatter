"""P0 it01: Arb check of docs/DICTIONARY.md with rigorous tail bounds.

Usage: python -I it01_dictionary.py SEED NLAT
For random rational (s1, s2, A1, A2) and random covolume-one lattices L (+ BCT points), checks:
 (i)   E_phys(rho*) = A1 * sum_{L\\0} f_{a,u}(|y|^2),  rho* = (pi s1 s2)^(-3/2), a = s2/s1, u = (A2/A1) a^(3/2)
 (ii)  sum_{L\\0} f_{a,u} = (theta_L(a) - 1) + u (theta_{L*}(a) - 1) + u (1 - a^(-3/2))        (Poisson, uses L*)
 (iii) general density rho: E_phys(rho) = A1 [(theta_L(alpha) - 1) + u_eff (theta_{L*}(q) - 1)] + A2 (q^(3/2) - 1),
       alpha = rho^(-2/3)/(pi s1^2), q = 1/beta = pi s2^2 rho^(2/3), u_eff = (A2/A1) q^(3/2), and
       lambda := q/alpha = 1/(alpha beta) = pi^2 s1^2 s2^2 rho^(4/3).
E_phys is computed by an INDEPENDENT code path: direct (ungrouped) enumeration of physical vectors rho^(-1/3) B x with
the physical Gaussians exp(-r^2/s^2), real arb basis, own tail bound. Planted controls (must be certified NONZERO):
 C1 wrong amplitude exponent u = (A2/A1) a^(-3/2); C2 density 1.01 rho*; C3 Poisson without the constant u(1-a^-3/2).
E_phys = sum over y != 0 of v(|y|) (no factor 1/2; the per-particle energy is half of it, same on both sides).
"""
import sys, os, random, time, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, fmpq, fmpq_mat
from arblat import Lat, bct, random_lattice, gram_from_basis, PI, ball01

seed, nlat = int(sys.argv[1]), int(sys.argv[2])
rng = random.Random(seed)


def rand_q(lo, hi, den=64):
    return fmpq(rng.randint(int(lo * den), int(hi * den)), den)


def e_phys_direct(L, rho, s1, s2, A1, A2, bits=170):
    """Direct sum over physical vectors with its own tail bound. Uses the rational Gram only through the
    real basis of L obtained by an arb Cholesky factorisation (independent of the grouped theta code)."""
    G = [[arb(L.G0[i, j]) * L.sc for j in range(3)] for i in range(3)]   # covolume-one Gram (arb)
    # Cholesky G = R^T R (upper R), real basis vectors are the columns of R
    r00 = G[0][0].sqrt(); r01 = G[0][1] / r00; r02 = G[0][2] / r00
    r11 = (G[1][1] - r01 * r01).sqrt(); r12 = (G[1][2] - r01 * r02) / r11
    r22 = (G[2][2] - r02 * r02 - r12 * r12).sqrt()
    sp = rho ** (arb(-1) / 3)                                            # physical length scale
    mu = arb(L.mu) * L.sc * sp * sp                                      # lambda_min of physical Gram >= mu
    assert s2 > s1
    c = mu / (s2 * s2)                                                   # slower (wider) Gaussian, s2 > s1
    cm = float(c.mid())
    K = max(1, int(math.ceil(math.sqrt(bits * math.log(2) / cm))) - 1)
    is1, is2 = 1 / (s1 * s1), 1 / (s2 * s2)
    tot = arb(0)
    for x0 in range(-K, K + 1):
        for x1 in range(-K, K + 1):
            for x2 in range(-K, K + 1):
                if x0 == 0 and x1 == 0 and x2 == 0:
                    continue
                # y = R x  (coordinates), |y|^2 physical
                y0 = (r00 * x0 + r01 * x1 + r02 * x2) * sp
                y1 = (r11 * x1 + r12 * x2) * sp
                y2 = (r22 * x2) * sp
                rr = y0 * y0 + y1 * y1 + y2 * y2
                tot += A1 * (-rr * is1).exp() + A2 * (-rr * is2).exp()
    K1 = arb(K + 1)
    T = 6 * (-c * K1 * K1).exp() / (1 - (-c * K1).exp()) * (1 + (PI / c).sqrt()) ** 2
    T = (A1 + A2) * T   # both Gaussians bounded by the slower one
    return tot + ball01(T), K


def rel(x, ref):
    d = abs(x - ref)
    return float((arb(d.upper()) / abs(ref).lower()).mid()), d


worst = 0.0; undecided = 0; ctrl_fail = 0; ctrl_total = 0
lats = [bct(fmpq(7, 5)), bct(2), bct(1)] + [random_lattice(rng, f"rand{k}") for k in range(nlat)]
t0 = time.time()
for L in lats:
    s1 = rand_q(0.25, 0.5); s2 = s1 * rand_q(3, 8); A1 = rand_q(1, 3); A2 = rand_q(0.005, 0.5, 512)
    s1a, s2a, A1a, A2a = arb(s1), arb(s2), arb(A1), arb(A2)
    a = s2a / s1a
    u = A2a / A1a * a ** (arb(3) / 2)
    rhos = (PI * s1a * s2a) ** (arb(-3) / 2)
    Ephys, K = e_phys_direct(L, rhos, s1a, s2a, A1a, A2a)
    fam_direct = A1a * (L.theta1(a) + u * a ** (arb(-3) / 2) * L.theta1(1 / a))
    r1, d1 = rel(Ephys, fam_direct)
    theta_form = L.theta1(a) + u * L.theta1(a, dual=True) + u * (1 - a ** (arb(-3) / 2))
    r2, d2 = rel(fam_direct / A1a, theta_form)
    # general densities
    r3 = 0.0
    for fac in (fmpq(1, 2), fmpq(2)):
        rho = rhos * arb(fac)
        Ep, _ = e_phys_direct(L, rho, s1a, s2a, A1a, A2a)
        alpha = rho ** (arb(-2) / 3) / (PI * s1a * s1a)
        q = PI * s2a * s2a * rho ** (arb(2) / 3)
        ueff = A2a / A1a * q ** (arb(3) / 2)
        rhs = A1a * (L.theta1(alpha) + ueff * L.theta1(q, dual=True)) + A2a * (q ** (arb(3) / 2) - 1)
        rr, dd = rel(Ep, rhs)
        r3 = max(r3, rr)
        lam_ok = abs(q / alpha - PI ** 2 * s1a ** 2 * s2a ** 2 * rho ** (arb(4) / 3)).upper() < 1e-50
        if not lam_ok:
            undecided += 1
            print("  lambda formula NOT confirmed", L.name)
    # planted controls
    uw = A2a / A1a * a ** (arb(-3) / 2)
    c1 = Ephys - A1a * (L.theta1(a) + uw * a ** (arb(-3) / 2) * L.theta1(1 / a))
    Ep101, _ = e_phys_direct(L, rhos * arb(fmpq(101, 100)), s1a, s2a, A1a, A2a)
    c2 = Ep101 - fam_direct
    c3 = fam_direct / A1a - (L.theta1(a) + u * L.theta1(a, dual=True))
    for c in (c1, c2, c3):
        ctrl_total += 1
        if c.contains(0):
            ctrl_fail += 1
    worst = max(worst, r1, r2, r3)
    for d in (d1, d2):
        if not d.contains(0):
            undecided += 1
    print(f"{L.name:16s} N={float(L.N().mid()):.4f} N*={float(L.Nd().mid()):.4f} a={float(a.mid()):.3f} "
          f"u={float(u.mid()):.4f} K={K}  (i) {r1:.1e}  (ii) {r2:.1e}  (iii) {r3:.1e}  "
          f"controls nonzero: {[not c.contains(0) for c in (c1, c2, c3)]}  E={float(Ephys.mid()):.6e}  "
          f"t={time.time() - t0:.0f}s", flush=True)
print(f"SUMMARY lattices={len(lats)} worst certified relative difference (upper bound)={worst:.2e} "
      f"identities not containing 0 (would be a failure)={undecided} controls that failed to be nonzero={ctrl_fail}/{ctrl_total}")
print("VERDICT", "PASS" if undecided == 0 and ctrl_fail == 0 and worst < 1e-40 else "FAIL")
