"""Reference values of Z_NaCl(s) = sum' (-1)^(i+j+k) (i^2+j^2+k^2)^(-s) for real s > 0 by the theta (Mellin) representation,
mpmath at 40 digits (tier X: quadrature, no rigorous error bound).
  pi^(-s) Gamma(s) Z(s) = int_1^inf t^(s-1) (th4(t)^3 - 1) dt + int_1^inf u^(-s-1) (u^(3/2) th2(u)^3 - 1) du,
  th4(t) = sum (-1)^n exp(-pi n^2 t), th2(u) = sum exp(-pi (n+1/2)^2 u), second integral from t = 1/u and th4(1/u) = sqrt(u) th2(u).
Positive control: Z(1/2) = -1.7475645946331822 (Madelung). Usage: zref.py s1 s2 ..."""
import sys
from mpmath import mp, mpf, exp, pi, gamma, quad, inf, nstr
mp.dps = 40
def th4(t): return 1 + 2 * sum((-1) ** n * exp(-pi * n * n * t) for n in range(1, 40))
def th2(u): return 2 * sum(exp(-pi * (n + mpf(1) / 2) ** 2 * u) for n in range(0, 40))
def Z(s):
    s = mpf(s)
    i1 = quad(lambda t: t ** (s - 1) * (th4(t) ** 3 - 1), [1, 2, 4, 8, 16, inf])
    i2 = quad(lambda u: u ** (-s - 1) * (u ** mpf(1.5) * th2(u) ** 3 - 1), [1, 2, 4, 8, 16, 64, inf])
    return pi ** s / gamma(s) * (i1 + i2)
m = Z("0.5"); print("Z(0.5) =", nstr(m, 20), " gap to -1.7475645946331822:", nstr(abs(m + mpf("1.7475645946331822")), 3))
for a in sys.argv[1:]: print(f"Z({a}) =", nstr(Z(a), 20))
