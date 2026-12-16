"""Verifier driver (P2): re-run ONE region-B shell [r1, r2] with the producer's functions and parameters exactly as in
cert_bz.py (lam, tl, Nn, DOM, init (4,4), max_boxes 200000). Used only because the full region-B run (549 s) is close to
the 600 s foreground limit of the verifier's tool; the inner ball and shells up to 0.25 are re-run with cert_bz.py itself.
Usage: python rerun_shell.py r1 r2"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from flint import arb
import p2arb as P, p2fun as PF
from p2arb import PI
r1 = float(sys.argv[1]); r2 = float(sys.argv[2]); a = 16.0
T = P.Lat(P.mcc_basis(), a); A = arb(a); RG = PF.Region(T)
DOM = [(0.0, 0.5), (0.0, 0.25), (0.0, 1.0)]
t0 = time.time()
lam = 4 * PI ** 2 * arb(r1) ** 2 * (-PI * A * arb(r2) ** 2).exp()
tl = T.shell_tail(r2); Nn = PF.shell_N(RG, r2, tails_only=True)
res = PF.bnb2_shell(RG, r1, r2, lam, Nn, tl, DOM[:2], (4, 4), max_boxes=200000)
print(json.dumps(dict(part="B-shell (verifier re-run)", r=[r1, r2], certified=res["certified"], boxes=res["boxes"],
                      min_muT=None if res["min_lower"] is None else res["min_lower"].str(6), N=Nn.str(4),
                      reason=res["reason"], failing=res["failing"][:3], sec=round(time.time() - t0, 1))), flush=True)
