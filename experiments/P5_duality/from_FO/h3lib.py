"""F12-H3 common definitions (Arb, 300 bits). Energy per particle (pair sum, no factor 1/2) of the lattice v^(1/3) L,
L of covolume one, for f_a(r^2) = exp(-pi a r^2) + a^(-3/2) exp(-pi r^2/a):
   E_L(v) = sum_{x in L, x != 0} f_a(v^(2/3)|x|^2) = 1/v - a^(-3/2) + P_L(v) + Q_L(v),
   P_L(v) = theta_L(a v^(2/3)) - 1,   Q_L(v) = (theta_{L*}(a v^(-2/3)) - 1)/v      (Poisson on the wide Gaussian).
m_L(v) := P_L(v) + Q_L(v) > 0 is the lattice-dependent part.  BCT(A,C)* ~ BCT(2/A, 4/C) (F9-H2 Lemma 1)."""
from flint import arb, ctx
import arbtheta as T
ctx.prec = 300
LAT = T.LAT
def dual(AC):
    A, C = AC
    return (2 / A, 4 / C)
def P(name, a, v):
    v = arb(v); A, C = LAT[name]
    return T.theta_m1(arb(a) * v.root(3) ** 2, A, C)
def Q(name, a, v):
    v = arb(v); A, C = dual(LAT[name])
    return T.theta_m1(arb(a) / v.root(3) ** 2, A, C) / v
def m(name, a, v):
    return P(name, a, v) + Q(name, a, v)
def dm1(name, a):
    """m_L'(1) = (2/3) a theta_L'(a) - (theta_{L*}(a) - 1) - (2/3) a theta_{L*}'(a)."""
    a = arb(a); A, C = LAT[name]; As, Cs = dual(LAT[name])
    return arb(2) / 3 * a * T.dtheta(a, A, C) - T.theta_m1(a, As, Cs) - arb(2) / 3 * a * T.dtheta(a, As, Cs)
def show(x, d=25):
    return x.str(d)
