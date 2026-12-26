#!/usr/bin/env python3
"""Track H verification helper for Tasks H(d) and H(e):
  1. Re-runs analyse.py and analyse2.py (read-only on existing out/ and out2/), compares byte-for-byte with
     out/analysis.txt and out2/analysis.txt, and quantifies the s > 1.80 vs s >= 1.80 prereg discrepancy in analyse2.py
     and the multi-radius comparison in K2 of analyse.py.
  2. Compiles bohr_mutants.rs inside verify_agy/ and evaluates Verifier Mutants H-M1 (state_dep_step)
     and H-M2 (freeze_ge7) against Controls K1, K2, and K7, plus impact at sigma = 1.90 (r = 0.002).
Usage (from <repo> root, under taskset -c 5 nice -n 19):
  python3 -I experiments/H_first_zero_height/verify_agy/eval_h_mutants_and_d.py
"""
import math
import os
import re
import subprocess
import sys

VDIR = "experiments/H_first_zero_height/verify_agy"
HDIR = "experiments/H_first_zero_height"


def run_capture(cmd: list[str], env: dict[str, str] | None = None) -> tuple[int, str]:
    merged = os.environ.copy()
    if env:
        merged.update(env)
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=merged)
    return p.returncode, p.stdout


def parse_final(text: str) -> dict[str, float] | None:
    m = re.search(
        r"FINAL sigma = ([0-9.]+) N = (\d+) level = (\d+) : log10 P\(\|F\| < ([0-9.e+-]+)\) = ([0-9.e+-]+) "
        r"\(samples below: (\d+)\), E\[\|F'\|\^2 \| \|F\| < r\] = ([0-9.e+-]+), log10 rho = ([0-9.e+-]+)",
        text,
    )
    if not m:
        return None
    return {
        "r": float(m.group(4)),
        "lp": float(m.group(5)),
        "nb": float(m.group(6)),
        "e2": float(m.group(7)),
        "lr": float(m.group(8)),
        "levels": float(m.group(3)),
    }


def step_hd() -> None:
    print("=== Task H(d): Re-run analyse.py and analyse2.py ===")
    rc1, out1 = run_capture([sys.executable, "-I", f"{HDIR}/analyse.py", f"{HDIR}/out"])
    ref1 = open(f"{HDIR}/out/analysis.txt", encoding="utf-8").read()
    with open(f"{VDIR}/h_d_analyse1_rerun.txt", "w", encoding="utf-8") as fh:
        fh.write(out1)
    print(f"analyse.py exit code = {rc1} (expected 1 due to Round-1 K3 failures); exact text match with out/analysis.txt = {out1 == ref1}")

    rc2, out2 = run_capture([sys.executable, "-I", f"{HDIR}/analyse2.py", f"{HDIR}/out", f"{HDIR}/out2"])
    ref2 = open(f"{HDIR}/out2/analysis.txt", encoding="utf-8").read()
    with open(f"{VDIR}/h_d_analyse2_rerun.txt", "w", encoding="utf-8") as fh:
        fh.write(out2)
    print(f"analyse2.py exit code = {rc2}; exact text match with out2/analysis.txt = {out2 == ref2}")

    # Quantify the s > 1.80 vs frozen prereg "with round-1 values kept for sigma <= 1.75" (s >= 1.80) difference
    r1 = {}
    for l in ref1.splitlines():
        m = re.match(r"(\d\.\d\d) \| \d+ \|.*\| (-?[0-9.]+) \+- ([0-9.]+)$", l.strip())
        if m:
            r1[float(m.group(1))] = (float(m.group(2)), float(m.group(3)))
    r2 = {}
    for l in ref2.splitlines():
        m = re.match(r"(\d\.\d\d) \| \d+ \|.*\| (-?[0-9.]+) \+- ([0-9.]+) \|", l.strip())
        if m:
            r2[float(m.group(1))] = (float(m.group(2)), float(m.group(3)))

    grid = sorted(set(list(r1) + list(r2)))
    val_script = {s: (r2[s] if s in r2 and s > 1.80 else r1[s]) for s in grid}
    val_prereg = {s: (r2[s] if s in r2 and s >= 1.80 else r1[s]) for s in grid}

    def integ(val_map: dict[float, tuple[float, float]], a: float) -> float:
        allp = [(s, val_map[s][0]) for s in grid]
        pts = [q for q in allp if q[0] >= a - 1e-9]
        tot = 0.0
        for (s1, l1), (s2, l2) in zip(pts, pts[1:]):
            k = (l2 - l1) * math.log(10) / (s2 - s1)
            tot += 10 ** l1 * (math.exp(k * (s2 - s1)) - 1) / k
        (s1, l1), (s2, l2) = allp[-2], allp[-1]
        k = (l2 - l1) * math.log(10) / (s2 - s1)
        return tot + 10 ** l2 * (math.exp(k * 0.01) - 1) / k

    print("\nComparison: analyse2.py (`s > 1.80`) vs frozen Round-2 prereg (`s >= 1.80`, keeping R1 only for sigma <= 1.75):")
    for a in (1.55, 1.75, 1.80, 1.85):
        ia = integ(val_script, a)
        ip = integ(val_prereg, a)
        print(f"  sigma_0={a:.2f}: script R={ia:.5e} (log10 H={-math.log10(ia):.3f}) vs prereg R={ip:.5e} (log10 H={-math.log10(ip):.3f})")

    # Quantify K2 multi-radius comparison at sigma = 1.60
    r_mc = 0.1402
    p_mc = 3.7550e-4
    se_mc = 1.37e-5
    raw_ps = []
    rescaled_ps = []
    for seed in (1, 2, 3):
        fin = parse_final(open(f"{HDIR}/out/dens_1.60_seed{seed}.txt", encoding="utf-8").read())
        assert fin is not None
        pk = 10 ** fin["lp"]
        raw_ps.append(pk)
        rescaled_ps.append(pk * (r_mc / fin["r"]) ** 2)
    print(
        f"\nK2 radius audit at sigma=1.60: MC at r=0.1402 gives {p_mc:.4e} +- {se_mc:.2e}; "
        f"unrescaled 3-seed mean (analyse.py) = {sum(raw_ps)/3:.4e}; "
        f"r^2-rescaled to r=0.1402 = {sum(rescaled_ps)/3:.4e}"
    )


def eval_mutant(mut_name: str, bin_path: str) -> None:
    print(f"\n=== Task H(e): Evaluating Verifier Sampler Mutant `{mut_name}` ===")
    # 1. Control K1: toy series at sigma = 0.75 (exact log10 P = -4.3025) and 0.78 (exact log10 P = -4.3587), tol 0.15
    exact_k1 = {0.75: -4.3025, 0.78: -4.3587}
    k1_pass = True
    for sg, ex in exact_k1.items():
        lps = []
        for seed in (1, 2, 3):
            _, out = run_capture(
                [bin_path, "dens", "5", f"{sg:.2f}", "4000", "5", "0.01", str(seed)],
                env={"BOHR_LATTICE": "toy", "VERIFY_MUTANT": mut_name, "BOHR_MAXLEVEL": "60"},
            )
            fin = parse_final(out)
            lp = fin["lp"] if fin else float("nan")
            lps.append(lp)
            if math.isnan(lp) or abs(lp - ex) > 0.15:
                k1_pass = False
        max_gap = max(abs(x - ex) for x in lps) if all(not math.isnan(x) for x in lps) else float("inf")
        print(f"  K1 sigma={sg:.2f} (exact {ex:.4f}): mutant log10 P = {[round(x, 4) for x in lps]}, max_gap = {max_gap:.4f}")
    print(f"  -> K1 verdict for `{mut_name}`: {'PASS (SURVIVED K1)' if k1_pass else 'FAIL (CAUGHT BY K1)'}")

    # 2. Control K2: sigma = 1.60, N = 10000, M = 2000, thin = 5, r = -0.02, seeds 1..3 vs MC P = 3.755e-4, se = 1.4e-5
    p_mc, se_mc = 3.7550e-4, 1.4e-5
    k2_ps = []
    for seed in (1, 2, 3):
        _, out = run_capture(
            [bin_path, "dens", "10000", "1.60", "2000", "5", "-0.02", str(seed)],
            env={"VERIFY_MUTANT": mut_name, "BOHR_MAXLEVEL": "60"},
        )
        fin = parse_final(out)
        k2_ps.append(10 ** fin["lp"] if fin else float("nan"))
    ps_mean = sum(k2_ps) / 3
    k2_tol = max(3 * se_mc, 0.25 * p_mc)
    k2_pass = (not math.isnan(ps_mean)) and (abs(ps_mean - p_mc) <= k2_tol)
    print(
        f"  K2 sigma=1.60: direct MC P = {p_mc:.4e} (tol +- {k2_tol:.4e}); mutant 3-seed mean P = {ps_mean:.4e} "
        f"(ratio {ps_mean / p_mc:.3f}) -> {'PASS (SURVIVED K2)' if k2_pass else 'FAIL (CAUGHT BY K2)'}"
    )

    # 3. Control K7: sigma = 1.80 continuity between Round 1 (r = -0.02) and Round 2 (r = 0.002), tol 0.15 on mean log10 rho
    lr_r1, lr_r2 = [], []
    for seed in (1, 2, 3):
        _, o1 = run_capture(
            [bin_path, "dens", "10000", "1.80", "2000", "5", "-0.02", str(seed)],
            env={"VERIFY_MUTANT": mut_name, "BOHR_MAXLEVEL": "80"},
        )
        _, o2 = run_capture(
            [bin_path, "dens", "10000", "1.80", "2000", "5", "0.002", str(seed)],
            env={"VERIFY_MUTANT": mut_name, "BOHR_MAXLEVEL": "80"},
        )
        f1, f2 = parse_final(o1), parse_final(o2)
        lr_r1.append(f1["lr"] if f1 else float("nan"))
        lr_r2.append(f2["lr"] if f2 else float("nan"))
    m1, m2 = sum(lr_r1) / 3, sum(lr_r2) / 3
    k7_gap = abs(m2 - m1)
    k7_pass = (not math.isnan(k7_gap)) and (k7_gap <= 0.15)
    print(
        f"  K7 sigma=1.80: mutant R1 log10 rho = {m1:.3f} (baseline -1.367), R2 log10 rho = {m2:.3f} (baseline -1.346), "
        f"|R2 - R1| = {k7_gap:.3f} (tol 0.15) -> {'PASS (SURVIVED K7)' if k7_pass else 'FAIL (CAUGHT BY K7)'}"
    )

    # 4. Impact at frontier sigma = 1.90, r = 0.002 (seed 1; baseline log10 rho = -8.153, log10 P = -14.893)
    lr_190 = []
    summaries_190 = []
    for seed in (1,):
        _, o190 = run_capture(
            [bin_path, "dens", "10000", "1.90", "2000", "5", "0.002", str(seed)],
            env={"VERIFY_MUTANT": mut_name, "BOHR_MAXLEVEL": "80"},
        )
        f190 = parse_final(o190)
        if f190:
            lr_190.append(f190["lr"])
            summaries_190.append(f"seed{seed}: log10_P={f190['lp']:.3f}, log10_rho={f190['lr']:.3f}")
        else:
            last = o190.strip().splitlines()[-1] if o190.strip() else "EMPTY"
            summaries_190.append(f"seed{seed}: NO_FINAL ({last})")
    print(f"  Impact at sigma=1.90 (r=0.002, baseline log10 rho = -8.153): {'; '.join(summaries_190)}")


def main() -> None:
    step_hd()
    rc, out = run_capture([sys.executable, "-I", f"{VDIR}/make_bohr_mutants.py"])
    assert rc == 0, out
    bin_path = f"{VDIR}/bohr_mutants_bin"
    rc, out = run_capture(["rustc", "-C", "opt-level=3", "--edition=2021", f"{VDIR}/bohr_mutants.rs", "-o", bin_path])
    if rc != 0:
        print("rustc failed:", out)
        sys.exit(1)
    for mut in ("state_dep_step", "freeze_ge7"):
        eval_mutant(mut, bin_path)


if __name__ == "__main__":
    main()
