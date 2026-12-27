#!/usr/bin/env python3
"""Part A Question 4: Independent mutant testing on zc_cert.py.
Creates patched copies ONLY inside $OUT/mutants_a/
(never touching fm/) and tests whether the 25 controls and/or the certificate catch each mutant.

Mutants tested:
- A-M1 (wrong reciprocal weight): ZnS reciprocal weight wint {0:0, 1:1, 2:2, 3:1} -> {0:0, 1:1, 2:1, 3:1}.
- A-M2a (dropped Ewald tail): ewald_tail returns arb(0).
- A-M2b (dropped shell tail): shell_tail returns arb(0).
- A-M2c (dropped tail in assembly certify() & piece 3): certify ignores `tail` and piece 3 omits `shell_tail`.
- A-M3a (wrong sign in near shell, r = 1): ZnS first shell sign flipped (False -> True in zn_gen for n == 3), tested both with controls and with controls bypassed.
- A-M3b (wrong sign in 3rd shell of ZnS, r = sqrt(11/3)): bypasses `C1 first shells of ZnS` (which checks only 2 shells), tested against C1(F0)/C2/C3.
- A-M3c (wrong sign in outer shells of ZnS, 20 < r <= 30): outside Ewald RR=14 and below C4 R=30!
"""
import os
import sys
import subprocess

PY = "$VENV_ARB/bin/python3"
SRC_PATH = "$FM/experiments/ZC_all_x/zc_cert.py"
MUT_DIR = "$OUT/mutants_a"
os.makedirs(MUT_DIR, exist_ok=True)

with open(SRC_PATH, encoding="utf-8") as f:
    BASE = f.read()

# Fast certificate sub-interval variant ONLY for testing certificate rejection when controls are bypassed on A-M3a
# (or full controls run in ~3s!)
def write_and_run(name, old, new, args=("controls",)):
    assert old in BASE, f"Target not found for {name}: {old!r}"
    code = BASE.replace(old, new, 1)
    assert code != BASE
    p = os.path.join(MUT_DIR, f"{name}.py")
    with open(p, "w", encoding="utf-8") as f:
        f.write(code)
    cmd = [PY, "-I", p] + list(args)
    res = subprocess.run(cmd, capture_output=True, text=True)
    out_p = os.path.join(MUT_DIR, f"{name}_{'_'.join(args) if args else 'full'}.txt")
    with open(out_p, "w", encoding="utf-8") as f:
        f.write(f"EXIT_CODE={res.returncode}\n")
        f.write(res.stdout)
        if res.stderr:
            f.write("\n--- STDERR ---\n" + res.stderr)
    fail_lines = [l for l in res.stdout.splitlines() if l.startswith("[FAIL]")]
    pass_lines = [l for l in res.stdout.splitlines() if l.startswith("[PASS]")]
    print(f"[{name} | args={args}] exit={res.returncode}, PASS={len(pass_lines)}, FAIL={len(fail_lines)}")
    for fl in fail_lines:
        print("   ", fl)
    for l in res.stdout.splitlines():
        if l.startswith("ZC-1:") or l.startswith("ZC-2:") or l.startswith("piece "):
            print("   ", l)
    return res

# 1. Mutant A-M1: Wrong reciprocal weight in ZnS ({0: 0, 1: 1, 2: 2, 3: 1} -> {0: 0, 1: 1, 2: 1, 3: 1})
write_and_run(
    "A_M1_wrong_rec_weight",
    "{0: 0, 1: 1, 2: 2, 3: 1}",
    "{0: 0, 1: 1, 2: 1, 3: 1}",
    args=("controls",),
)

# 2a. Mutant A-M2a: Dropped Ewald tail (ewald_tail returns arb(0))
# Check controls first!
r_m2a = write_and_run(
    "A_M2a_dropped_ewald_tail",
    "    return t\ndef F_point",
    "    return arb(0)\ndef F_point",
    args=("controls",),
)

# 2b. Mutant A-M2b: Dropped shell tail (shell_tail returns arb(0))
write_and_run(
    "A_M2b_dropped_shell_tail",
    "    return t / 2\ndef lo",
    "    return arb(0)\ndef lo",
    args=("controls",),
)

# 2c. Mutant A-M2c: Dropped tail in assembly (`certify` drops `- hi(tail)` and piece 3 drops `- shell_tail(A, B, 8)`)
code_m2c = BASE.replace(
    "low = lo((P2 - N1) / 2) - hi(tail) - (hi(shift) if shift is not None else 0)",
    "low = lo((P2 - N1) / 2) - (hi(shift) if shift is not None else 0)",
    1,
).replace(
    "bound = c1 - Na / 2 - shell_tail(A, B, 8)",
    "bound = c1 - Na / 2",
    1,
)
p_m2c = os.path.join(MUT_DIR, "A_M2c_dropped_assembly_tails.py")
with open(p_m2c, "w", encoding="utf-8") as f:
    f.write(code_m2c)
res_m2c = subprocess.run([PY, "-I", p_m2c, "controls"], capture_output=True, text=True)
with open(os.path.join(MUT_DIR, "A_M2c_dropped_assembly_tails_controls.txt"), "w", encoding="utf-8") as f:
    f.write(f"EXIT_CODE={res_m2c.returncode}\n" + res_m2c.stdout)
print(f"[A_M2c_dropped_assembly_tails | args=('controls',)] exit={res_m2c.returncode}, "
      f"PASS={sum(1 for l in res_m2c.stdout.splitlines() if l.startswith('[PASS]'))}, "
      f"FAIL={sum(1 for l in res_m2c.stdout.splitlines() if l.startswith('[FAIL]'))}")

# 3a. Mutant A-M3a: Wrong sign in ZnS 1st shell (n == 3: False -> True)
write_and_run(
    "A_M3a_wrong_sign_shell1",
    "elif i % 2 and j % 2 and k % 2 and (i + j + k) % 4 == 3: yield (i*i + j*j + k*k, False)",
    "elif i % 2 and j % 2 and k % 2 and (i + j + k) % 4 == 3: yield (i*i + j*j + k*k, (i*i + j*j + k*k) == 3)",
    args=("controls",),
)
# Also verify what the certificate itself does on A-M3a if controls do not abort (using w=Q(1,20) for speed? No, wait:
# with maxdepth=3 and negative F, 2000*8 boxes would take ~25 min; let's check Piece 3 and a 10-box slice [0, 0.01] or w=Q(1,10)!)
code_m3a_cert = BASE.replace(
    "elif i % 2 and j % 2 and k % 2 and (i + j + k) % 4 == 3: yield (i*i + j*j + k*k, False)",
    "elif i % 2 and j % 2 and k % 2 and (i + j + k) % 4 == 3: yield (i*i + j*j + k*k, (i*i + j*j + k*k) == 3)",
    1,
).replace(
    'if fails or (len(sys.argv) > 1 and sys.argv[1] == "controls"): print("failed:", fails); sys.exit(1 if fails else 0)',
    'print("controls failed (continuing to test certificate):", len(fails))',
    1,
).replace(
    "Q(1, 1000)",
    "Q(1, 10)",
)
p_m3a_cert = os.path.join(MUT_DIR, "A_M3a_cert_check.py")
with open(p_m3a_cert, "w", encoding="utf-8") as f:
    f.write(code_m3a_cert)
res_m3a_cert = subprocess.run([PY, "-I", p_m3a_cert], capture_output=True, text=True)
with open(os.path.join(MUT_DIR, "A_M3a_cert_check_out.txt"), "w", encoding="utf-8") as f:
    f.write(f"EXIT_CODE={res_m3a_cert.returncode}\n" + res_m3a_cert.stdout)
print(f"[A_M3a_cert_check (controls bypassed, w=1/10)] exit={res_m3a_cert.returncode}")
for l in res_m3a_cert.stdout.splitlines():
    if l.startswith("piece ") or l.startswith("ZC-"):
        print("   ", l)

# 3b. Mutant A-M3b: Wrong sign in ZnS 3rd shell (n == 11, r = sqrt(11/3): False -> True; bypasses C1 first-2-shells check!)
write_and_run(
    "A_M3b_wrong_sign_shell3",
    "elif i % 2 and j % 2 and k % 2 and (i + j + k) % 4 == 3: yield (i*i + j*j + k*k, False)",
    "elif i % 2 and j % 2 and k % 2 and (i + j + k) % 4 == 3: yield (i*i + j*j + k*k, (i*i + j*j + k*k) == 11)",
    args=("controls",),
)

# 3c. Mutant A-M3c: Wrong sign in ZnS outer shells 20 < r <= 30 (1200 < n <= 2700: False -> True)
write_and_run(
    "A_M3c_wrong_sign_outer_shells_20_30",
    "elif i % 2 and j % 2 and k % 2 and (i + j + k) % 4 == 3: yield (i*i + j*j + k*k, False)",
    "elif i % 2 and j % 2 and k % 2 and (i + j + k) % 4 == 3: yield (i*i + j*j + k*k, 1200 < (i*i + j*j + k*k) <= 2700)",
    args=("controls",),
)
