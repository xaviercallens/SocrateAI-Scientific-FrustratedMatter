"""Check of the dictionary (Tier X): a repulsive two-Gaussian pair potential
    v(r) = A1 exp(-r^2/s1^2) + A2 exp(-r^2/s2^2),  s2 > s1,
on a lattice of density rho* = (pi s1 s2)^(-3/2), rescaled to covolume one, equals
    A1 * [ exp(-pi a r^2) + u a^(-3/2) exp(-pi r^2 / a) ]  with  a = s2/s1,  u = (A2/A1) a^(3/2).
The lattice energy (sum over nonzero vectors) is compared both ways for random lattices.

Exit status is 0 when the two sides agree within the tolerance and 1 when they do not, so a broken
dictionary fails instead of printing a large number and exiting 0 as this script used to. The
numbers and the output are otherwise unchanged (same seed, same trials).

    python3 tools/check_dictionary.py              # as before, now with a verdict
    python3 tools/check_dictionary.py --self-test  # shows the check rejecting a wrong dictionary
"""
import argparse
import itertools
import sys

import numpy as np

# Agreement is at the 1e-15 level; 1e-9 leaves room for another BLAS or libm without ever
# admitting a dictionary that is actually wrong (the self-test below is off by 1e-2).
DEFAULT_TOL = 1e-9


def lattice_sum(B, fn, R=9):
    s = 0.0
    for n in itertools.product(range(-R, R + 1), repeat=3):
        if n == (0, 0, 0):
            continue
        v = np.array(n) @ B
        s += fn(v @ v)
    return s


def max_relative_difference(trials=5, seed=1, u_factor=1.0, verbose=True):
    """Largest relative gap between the physical energy and the family energy.

    `u_factor` perturbs the dictionary's u and is 1.0 for the real check; the self-test uses it to
    verify that a wrong dictionary is actually rejected.
    """
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(trials):
        s1, s2 = rng.uniform(0.3, 0.5), rng.uniform(1.2, 2.0)
        A1, A2 = rng.uniform(1, 3), rng.uniform(0.01, 0.5)
        rho = (np.pi * s1 * s2) ** -1.5
        B1 = rng.normal(size=(3, 3))
        B1 /= abs(np.linalg.det(B1)) ** (1 / 3)                 # covolume one
        Bphys = B1 * rho ** (-1 / 3)                            # covolume 1/rho
        E_phys = lattice_sum(Bphys, lambda r2: A1 * np.exp(-r2 / s1**2) + A2 * np.exp(-r2 / s2**2))
        a = s2 / s1
        u = (A2 / A1) * a**1.5 * u_factor
        E_fam = A1 * lattice_sum(B1, lambda r2: np.exp(-np.pi * a * r2) + u * a**-1.5 * np.exp(-np.pi * r2 / a))
        worst = max(worst, abs(E_phys - E_fam) / abs(E_fam))
        if verbose:
            print(f"a={a:.3f} u={u:.4f} E_phys={E_phys:.12e} E_family={E_fam:.12e}")
    return worst


def self_test(tol=DEFAULT_TOL):
    """The check must accept the dictionary and reject a deliberately wrong one."""
    good = max_relative_difference(verbose=False)
    bad = max_relative_difference(u_factor=1.01, verbose=False)
    ok_good, ok_bad = good <= tol, bad > tol
    print(f"  [{'ok ' if ok_good else 'FAIL'}] the dictionary agrees: {good:.3e} <= {tol:.0e}")
    print(f"  [{'ok ' if ok_bad else 'FAIL'}] a 1% error in u is rejected: {bad:.3e} > {tol:.0e}")
    if ok_good and ok_bad:
        print("self-test passed: the check can fail, so passing it means something")
        return 0
    print("SELF-TEST FAILED", file=sys.stderr)
    return 1


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--tol", type=float, default=DEFAULT_TOL, help="largest accepted relative difference")
    ap.add_argument("--self-test", action="store_true", help="check that a wrong dictionary is rejected")
    args = ap.parse_args()
    if args.self_test:
        return self_test(args.tol)
    worst = max_relative_difference()
    print("max relative difference", worst)
    if worst > args.tol:
        print(f"FAIL: the dictionary and the family disagree by {worst:.3e} > {args.tol:.0e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
