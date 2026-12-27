#!/usr/bin/env python3
"""Quick supplementary mutant A-M3d: flip ZnS 2nd shell (n=8, r=sqrt(8/3), +12 -> -12)
so that e_ZnS(x) - e_NaCl(x) actually becomes NEGATIVE for small x, verifying that BOTH
the controls AND the certificate (when controls are bypassed on [0, 0.05]) reject it!"""
import os, subprocess
PY = "$VENV_ARB/bin/python3"
SRC = "$FM/experiments/ZC_all_x/zc_cert.py"
MUT_DIR = "$OUT/mutants_a"
BASE = open(SRC, encoding="utf-8").read()

# 1. Controls check
c1 = BASE.replace(
    "if i % 2 == 0 and j % 2 == 0 and k % 2 == 0 and (i + j + k) % 4 == 0: yield (i*i + j*j + k*k, True)",
    "if i % 2 == 0 and j % 2 == 0 and k % 2 == 0 and (i + j + k) % 4 == 0: yield (i*i + j*j + k*k, (i*i + j*j + k*k) != 8)",
    1,
)
p1 = os.path.join(MUT_DIR, "A_M3d_wrong_sign_shell2_neg.py")
open(p1, "w", encoding="utf-8").write(c1)
r1 = subprocess.run([PY, "-I", p1, "controls"], capture_output=True, text=True)
open(os.path.join(MUT_DIR, "A_M3d_controls.txt"), "w", encoding="utf-8").write(f"EXIT={r1.returncode}\n" + r1.stdout)
print(f"[A_M3d controls] exit={r1.returncode}, FAIL={sum(1 for l in r1.stdout.splitlines() if l.startswith('[FAIL]'))}")
for l in r1.stdout.splitlines():
    if l.startswith("[FAIL]"): print("  ", l)

# 2. Certificate check on [0, 0.02] (20 boxes of width 1/1000) with controls bypassed
c2 = c1.replace(
    'if fails or (len(sys.argv) > 1 and sys.argv[1] == "controls"): print("failed:", fails); sys.exit(1 if fails else 0)',
    'print("bypassed controls:", len(fails))',
    1,
).replace(
    "certify(grp, T1, Q(0), Q(2), Q(1, 1000))",
    "certify(grp, T1, Q(0), Q(2, 100), Q(1, 1000))",
    1,
).replace(
    "certify(sg, T2, Q(2), Q(8), Q(1, 1000))",
    "certify(sg, T2, Q(2), Q(202, 100), Q(1, 1000))",
    1,
)
p2 = os.path.join(MUT_DIR, "A_M3d_cert_slice.py")
open(p2, "w", encoding="utf-8").write(c2)
r2 = subprocess.run([PY, "-I", p2], capture_output=True, text=True)
open(os.path.join(MUT_DIR, "A_M3d_cert_slice.txt"), "w", encoding="utf-8").write(f"EXIT={r2.returncode}\n" + r2.stdout)
print(f"[A_M3d cert slice] exit={r2.returncode}")
for l in r2.stdout.splitlines():
    if l.startswith("piece ") or l.startswith("ZC-1:"): print("  ", l)
