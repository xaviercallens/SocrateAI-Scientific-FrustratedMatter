#!/usr/bin/env python3
"""Track B, B3: descend from sigma = TOP by strips; each strip is prepared in Arb (g3_prepare.py) and certified by the Rust
branch and bound (bohr g3cert). A strip that fails is retried at half the width; stop when the width falls below WMIN.
Written with AI assistance. Usage: run_strips.py COEFFS N K0 TOP WMIN LOGFILE [BOTTOM]"""
import sys, subprocess, os
from fractions import Fraction as Q
coef, N, K0, top, wmin, log = sys.argv[1], sys.argv[2], sys.argv[3], Q(sys.argv[4]), Q(sys.argv[5]), sys.argv[6]
bottom = Q(sys.argv[7]) if len(sys.argv) > 7 else Q(3, 2)
here = os.path.dirname(os.path.abspath(__file__)); py = sys.executable
def dec(x): return f"{float(x):.6f}"
s2 = top; w = Q(4, 100); lf = open(log, "a")
while s2 > bottom:
    s1 = max(s2 - w, bottom); f = os.path.join(here, "scratch", f"strip_{dec(s1)}_{N}.txt")
    a = subprocess.run([py, "-I", os.path.join(here, "g3_prepare.py"), coef, N, K0, dec(s1), dec(s2), "12", f], capture_output=True, text=True)
    b = subprocess.run([os.path.join(here, "rust/target/release/bohr"), "g3cert", f, "12", f.replace("strip_", "sample_")], capture_output=True, text=True)
    lf.write(a.stdout + b.stdout); lf.flush(); os.remove(f)
    if b.returncode == 0: s2 = s1; w = min(w * 2, Q(4, 100)) if False else w
    else:
        w = w / 2
        if w < wmin: lf.write(f"STOP: strip below {dec(s2)} not certified at width {dec(w * 2)}\n"); break
lf.write(f"LOWEST CERTIFIED ABSCISSA with N = {N}, K0 = {K0}: {dec(s2)}\n"); lf.close()
