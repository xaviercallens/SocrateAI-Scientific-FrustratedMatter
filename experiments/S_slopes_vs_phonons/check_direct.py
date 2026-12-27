"""Track S control: D(q) at a few wave vectors by an independent direct sum (numpy eigvalsh, finite-difference Hessian),
compared with the Rust program's smallest eigenvalue over the same grid point. Usage: check_direct.py <pot> <r> <n> t0 t1 t2 <rcut>"""
import sys, itertools, math
import numpy as np
pot, r, n = int(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]); t = [int(v) for v in sys.argv[4:7]]; rcut = float(sys.argv[7])
phi = [lambda d: d ** -6, lambda d: d ** -12, lambda d: math.exp(-math.pi * d * d)][pot]
a = (2 / r) ** (1 / 3); c = r * a
B = np.array([[a, 0, 0], [0, a, 0], [a / 2, a / 2, c / 2]]); Bs = np.linalg.inv(B).T
q = (np.array(t) / n) @ Bs
def hess(x, h=1e-4):
    H = np.zeros((3, 3)); f = lambda y: phi(float(np.linalg.norm(y)))
    for i in range(3):
        for j in range(3):
            ei = np.eye(3)[i] * h; ej = np.eye(3)[j] * h
            H[i, j] = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * h * h)
    return H
K = int(rcut / min(a, c / 2)) + 3; D = np.zeros((3, 3)); cnt = 0
for m in itertools.product(range(-K, K + 1), repeat=3):
    if not any(m): continue
    x = np.array(m) @ B
    if x @ x <= rcut * rcut:
        D += hess(x) * (1 - math.cos(2 * math.pi * float(q @ x))); cnt += 1
print(f"pot {pot} r {r} t {t}/{n} rcut {rcut}: points {cnt}  eigenvalues {np.linalg.eigvalsh(D)}")
