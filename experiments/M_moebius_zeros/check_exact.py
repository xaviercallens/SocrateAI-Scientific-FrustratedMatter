"""Track M control: exact Dirichlet inverse of c_n = (-1)^n r_3(n) in rationals for n <= 2000, compared with the Rust
double-precision values. Stops with exit code 1 if a relative gap is >= 1e-10 (brief, section 2). Usage: check_exact.py <b2000.txt> [flip2]"""
import sys
from fractions import Fraction
N = 2000
r3 = [0] * (N + 1)
R = int(N ** 0.5) + 1
for i in range(-R, R + 1):
    for j in range(-R, R + 1):
        for k in range(-R, R + 1):
            m = i * i + j * j + k * k
            if m <= N: r3[m] += 1
c = [((-1) ** n) * r3[n] for n in range(N + 1)]
if len(sys.argv) > 2 and sys.argv[2] == "flip2": c[2] = -c[2]
b = [Fraction(0)] * (N + 1); b[1] = Fraction(1, c[1])
for n in range(2, N + 1):
    s = Fraction(0)
    for d in range(2, n + 1):
        if n % d == 0 and c[d]: s += c[d] * b[n // d]
    b[n] = -s / c[1]
worst = (0.0, 0); nz = 0; zero_mismatch = 0
small = float(min(abs(x) for x in b[1:] if x != 0))
for line in open(sys.argv[1]):
    n, v = line.split(); n = int(n); v = float(v)
    if b[n] == 0:
        # amendment of 25 Dec 2026 (LOG.md): a relative gap is undefined where the exact b_n is 0; the float value is
        # reported and must be below 1e-10 times the smallest nonzero |b_m|, m <= 2000
        if abs(v) >= 1e-10 * small: zero_mismatch += 1
        if v != 0.0: print(f"  exact b_{n} = 0, float value {v:.3e}")
        continue
    nz += 1
    gap = abs(Fraction(v) - b[n]) / abs(b[n])
    if gap > worst[0]: worst = (float(gap), n)
print(f"exact check n <= {N}: {nz} nonzero b_n, worst relative gap {worst[0]:.3e} at n = {worst[1]}, zero mismatches {zero_mismatch}")
print("b_1..b_6 =", ", ".join(str(b[n]) for n in range(1, 7)))
ok = worst[0] < 1e-10 and zero_mismatch == 0
print("EXACT CHECK", "PASSED" if ok else "FAILED"); sys.exit(0 if ok else 1)
