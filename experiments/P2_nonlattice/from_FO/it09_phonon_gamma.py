"""It09: N1 near Gamma. Leading minors of D(q) (phonon.py, Arb, rigorous tails) at q = eps * u for 60 directions u
(Fibonacci sphere, Cartesian) and eps in {1e-1, 1e-2, 1e-3, 1e-4}, a = 16, 24, 40. Tier [B] at these points only.
Also reports min over directions of m3/m2 / (eps^2 e^{-pi a N_mcc}): the acoustic stiffness scale."""
import math, json
from flint import arb
import phonon as P   # run with PHONON_PREC=1100: at 400 bits a = 40, eps <= 1e-2 stays undecided (it09_output_prec400.txt)
dirs = []
n = 60
for i in range(n):
    z = 1 - 2 * (i + 0.5) / n; r = math.sqrt(1 - z * z); ph = i * math.pi * (3 - math.sqrt(5))
    dirs.append((r * math.cos(ph), r * math.sin(ph), z))
import sys
AS = [float(x) for x in sys.argv[1:]] or [16.0, 24.0, 40.0]
for a in AS:
    tl = 3 * P.tail(a, P.R2)
    scale = (-P.PI * arb(a) * arb((1 + 2 ** 0.5) / 2)).exp()
    for eps in (1e-1, 1e-2, 1e-3, 1e-4):
        npos = nneg = nund = 0; worst = None
        for u in dirs:
            q = [arb(eps) * arb(c) for c in u]
            mm = P.minors(P.D(q, a, tl))
            if all(x > 0 for x in mm): npos += 1
            elif any(x < 0 for x in mm): nneg += 1
            else: nund += 1
            rho = (mm[2] / mm[1]) / (scale * eps * eps)
            if worst is None or rho.mid() < worst.mid(): worst = rho
        print(json.dumps(dict(a=a, eps=eps, positive=npos, negative=nneg, undecided=nund,
                              min_schur_over_eps2_scale=worst.str(6))), flush=True)
