#!/usr/bin/env python3
"""V3: controls of the three Rouché checkers against two mutants (right edge; arc term over M squared).
Written with AI assistance. Usage: v3_controls.py PYTHON CORE  (run from experiments/V3_checker_controls)"""
import sys, re, math, subprocess, os
py, core = sys.argv[1], sys.argv[2]
CH = {
 "B": ("../B_bohr_frontier/rouche_check.py", ["../B_bohr_frontier/out/coeffs_1e5.txt", "../B_bohr_frontier/out/ref_1e5_best_phases.txt", "100000", "1.9414", "0", "0.015"], 512, 0.015),
 "C": ("../C_cubic_frontier/rouche_lattice.py", ["sc", "../C_cubic_frontier/scratch/r3_2e5.txt", "../C_cubic_frontier/out/sc_1e5_best_phases.txt", "100000", "1.8918", "0", "0.03"], 256, 0.03),
 "D": ("../D_exact_control/rouche_dh.py", ["../D_exact_control/out/dh_1e5_best_phases.txt", "100000", "2.3814423", "0", "0.002"], 64, 0.002),
}
which = sys.argv[3]; script, args, M, r = CH[which]; bad = 0
def run(scr, m, tag):
    out = f"out/{which}_{tag}.txt"
    p = subprocess.run(["taskset", "-c", core, "nice", "-n", "19", py, "-I", scr] + args + [str(m)], capture_output=True, text=True)
    open(out, "w").write(p.stdout + p.stderr + f"exit {p.returncode}\n"); return p.returncode, p.stdout
def line(ok, msg):
    global bad; bad += 0 if ok else 1; print(f"{which} {'PASS' if ok else 'FAIL'}: {msg}", flush=True)
rc, txt = run(script, M, "baseline")
L = float(re.search(r"L = ([0-9.e+-]+),", txt).group(1)); T = float(re.search(r"tail T = ([0-9.e+-]+),", txt).group(1))
m = re.search(r"least \|Z_N\| on the samples = ([0-9.e+-]+); margin least - arc - tail >= ([0-9.e+-]+)", txt)
least = float(m.group(1)) if m else float("nan"); wind = re.search(r"winding number of Z_N = (-?\d+)", txt)
line(rc == 0, f"baseline certified (M = {M}): L = {L}, T = {T:.6e}, least = {least:.6e}, margin >= {m.group(2) if m else '?'}, winding {wind.group(1) if wind else '?'}")
Mf = max(2, math.floor(0.9 * L * r * math.pi / (least - T)))
rc, _ = run(script, Mf, f"planted_M{Mf}"); line(rc == 1, f"planted run with M_f = {Mf} samples is refused (exit {rc})")
src = open(script).read(); os.makedirs("scratch", exist_ok=True)
a = "sl = sigma0 - rr"; assert src.count(a) == 1; open(f"scratch/{which}_m1.py", "w").write(src.replace(a, "sl = sigma0 + rr"))
a = "arcerr = L * rr * arb.pi() / M\n"; assert src.count(a) == 1; open(f"scratch/{which}_m2.py", "w").write(src.replace(a, "arcerr = L * rr * arb.pi() / (M * M)\n"))
rc, txt = run(f"scratch/{which}_m1.py", M, "mutant_m1_baseline"); line(rc == 1 and "left of the abscissa" in txt, f"mutant M1 (right edge) is refused by the edge control (exit {rc})")
rc, _ = run(f"scratch/{which}_m2.py", Mf, f"mutant_m2_planted_M{Mf}"); line(rc == 0, f"mutant M2 (arc over M squared) certifies the planted run that the correct script refuses (exit {rc}): separated")
sys.exit(1 if bad else 0)
