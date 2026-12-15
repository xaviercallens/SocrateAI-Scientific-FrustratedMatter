"""Check of the dictionary (Tier X): a repulsive two-Gaussian pair potential
    v(r) = A1 exp(-r^2/s1^2) + A2 exp(-r^2/s2^2),  s2 > s1,
on a lattice of density rho* = (pi s1 s2)^(-3/2), rescaled to covolume one, equals
    A1 * [ exp(-pi a r^2) + u a^(-3/2) exp(-pi r^2 / a) ]  with  a = s2/s1,  u = (A2/A1) a^(3/2).
The lattice energy (sum over nonzero vectors) is compared both ways for random lattices."""
import numpy as np, itertools
rng = np.random.default_rng(1)
def lattice_sum(B, fn, R=9):
    s = 0.0
    for n in itertools.product(range(-R, R+1), repeat=3):
        if n == (0, 0, 0): continue
        v = np.array(n) @ B; s += fn(v @ v)
    return s
worst = 0.0
for trial in range(5):
    s1, s2 = rng.uniform(0.3, 0.5), rng.uniform(1.2, 2.0); A1, A2 = rng.uniform(1, 3), rng.uniform(0.01, 0.5)
    rho = (np.pi*s1*s2)**-1.5
    B1 = rng.normal(size=(3, 3)); B1 /= abs(np.linalg.det(B1))**(1/3)      # covolume one
    Bphys = B1 * rho**(-1/3)                                                # covolume 1/rho
    E_phys = lattice_sum(Bphys, lambda r2: A1*np.exp(-r2/s1**2) + A2*np.exp(-r2/s2**2))
    a = s2/s1; u = (A2/A1)*a**1.5
    E_fam = A1*lattice_sum(B1, lambda r2: np.exp(-np.pi*a*r2) + u*a**-1.5*np.exp(-np.pi*r2/a))
    worst = max(worst, abs(E_phys-E_fam)/abs(E_fam)); print(f"a={a:.3f} u={u:.4f} E_phys={E_phys:.12e} E_family={E_fam:.12e}")
print("max relative difference", worst)
