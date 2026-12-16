"""P1 verifier: planted faults in the producer's analysis pipeline (analyze.py, robust.py compare), on mutated COPIES of
the grid / probe files in scratch/verify/plant/ (producer files untouched). Each mutation must be reported.
Run from experiments/P1_phase_diagram:  python -I verify/plant_pipeline.py
"""
import json
import os
import re
import subprocess
import sys

PY = sys.executable
OUT = "scratch/verify/plant"
os.makedirs(OUT, exist_ok=True)


def mutate(src, dst, fn):
    with open(src) as f, open(dst, "w") as g:
        done = 0
        for line in f:
            r = json.loads(line)
            r2 = fn(r)
            if r2 is not r:
                done += 1
            g.write(json.dumps(r2 if r2 is not None else r) + "\n")
    assert done == 1, (dst, done)


def summary_row(path):
    pr = subprocess.run([PY, "-I", "analyze.py", path], capture_output=True, text=True)
    return pr.returncode, pr.stdout + pr.stderr


ok = True
# M1: one interior grid point of a = 10 relabelled BCT (fake BCT island off the self-dual point)
p = f"{OUT}/grid_a10_M1.jsonl"
mutate("scratch/verify/grid_a10.jsonl", p,
       lambda r: dict(r, **{"class": "BCT", "ca": 1.2}) if r["kind"] == "pt" and r["iy"] == 30 and r["ix"] == 10 else r)
rc, full = summary_row(p)
if rc != 0:
    det = "KeyError" in full
    print(f"M1 fake BCT grid point at a = 10 (no matching bisection record): analyze.py stops with "
          f"{full.strip().splitlines()[-1]!r} -> {'detected' if det else 'MISSED'}")
else:
    cells = re.search(r"BCT grid points (\d+) \(off \(0,0\): (\d+)\)", full)
    c2 = re.search(r"\(c2'\) whole-plane duality .*?: (\d+)/(\d+)", full)
    det = cells.group(2) != "0" and c2.group(1) != c2.group(2)
    print(f"M1 fake BCT grid point at a = 10: BCT off (0,0) = {cells.group(2)}, c2' {c2.group(1)}/{c2.group(2)} -> "
          f"{'detected' if det else 'MISSED'}")
ok &= det

# M2: one bisected boundary of a = 10 given a hidden BCT gap of width 1e-3 (fake hidden strip)
p = f"{OUT}/grid_a10_M2.jsonl"
mutate("scratch/verify/grid_a10.jsonl", p,
       lambda r: dict(r, gap_class="BCT", eb=r["ea"] + 1e-3) if r["kind"] == "bnd" and r["iy"] == 20 else r)
rc, full = summary_row(p)
A = float(re.search(r"A_BCT = ([\d.]+)", full).group(1))
det = A > 0
ok &= det
print(f"M2 fake hidden BCT strip in one row at a = 10: A_BCT = {A:.5f} -> {'detected' if det else 'MISSED'} "
      f"(expected 1e-3 * 0.1 = 1e-4 dec^2)")

# M3: self-dual point of a = 16 relabelled FCC (control c1 / c2 must fail)
p = f"{OUT}/grid_a16_M3.jsonl"
mutate("scratch/verify/grid_a16.jsonl", p,
       lambda r: dict(r, **{"class": "FCC", "ca": 2 ** 0.5}) if r["kind"] == "pt" and r["iy"] == 20 and r["ix"] == 40 else r)
rc, full = summary_row(p)
c1 = re.search(r"\(c1\) self-dual point \(0,0\): (\w+)", full).group(1)
c2 = re.search(r"\(c2\) duality on x = 0 .*?: (\d+)/(\d+)", full)
det = c1 != "BCT"
ok &= det
print(f"M3 self-dual point of a = 16 set to FCC: c1 reports {c1} (expected BCT = m.c.c.) -> "
      f"{'detected by c1' if det else 'MISSED'}; c2 still {c2.group(1)}/{c2.group(2)}: c2/c2' are BLIND here because "
      f"W(FCC) = W(BCC) exactly at (0,0) and their FCC/BCC tie exemption accepts the mislabel (c1 is printed, not asserted)")

# M4: one probe rerun at a = 16 with a changed class (robust.py compare must count it)
p = f"{OUT}/probe_gauss_a16.jsonl"
first = [True]


def m4(r):
    if first[0]:
        first[0] = False
        return dict(r, **{"class": "FCC" if r["class"] != "FCC" else "BCC"})
    return r


mutate("scratch/verify/probe_gauss_a16.jsonl", p, m4)
out = subprocess.run([PY, "-I", "robust.py", "compare", p], capture_output=True, text=True, check=True).stdout
n = int(re.search(r"TOTAL: \d+ reruns, (\d+) class changes", out).group(1))
det = n == 1
ok &= det
print(f"M4 one probe class flipped at a = 16: robust.py compare reports {n} change(s) -> {'detected' if det else 'MISSED'}")
print(f"PLANTED PIPELINE FAULTS: {'ALL DETECTED' if ok else 'SOME MISSED'}")
