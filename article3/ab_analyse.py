#!/usr/bin/env python3
"""Article 3, preregistration A+B: alignment of the zeros of new crystals with the two-shell beat, stage X (floats).
Fixed before any scan of the new crystals. Written with AI assistance.
Usage: ab_analyse.py index            (prints the frozen quantities; reads no zero)
       ab_analyse.py verdict <scan dir> <zetascan binary>"""
import math, sys, os, re, subprocess
# name: (kind, N of the scan, first three shells (n, a), sigma window, t window)
CASES = {
 "zns (control)":  ("zns", 100000, [(3, -4), (8, 12), (11, -12)], (1.55, 2.20), (200.0, 360.0)),
 "cscl (control)": ("cscl", 100000, [(3, -8), (4, 6), (8, 12)], (1.55, 2.31), (200.0, 500.0)),
 "cuprite_O":      ("cuprite", 100000, [(3, -4), (11, -12), (12, 16)], (1.55, 2.10), (10.0, 300.0)),
 "perov_A":        ("perova", 100000, [(2, -24), (3, 32), (4, 12)], (1.55, 2.25), (10.0, 300.0)),
 "perov_B":        ("perovb", 100000, [(1, -12), (3, 16), (4, 24)], (1.55, 1.97), (10.0, 300.0)),
 "perov_O":        ("perovo", 100000, [(1, 8), (2, -8), (4, -12)], (1.55, 1.96), (10.0, 300.0)),
 "wurtzite":       ("wurtzite", 450000, [(27, -4), (72, 12), (75, -1)], (1.55, 2.15), (10.0, 300.0)),
}
GOLD = (1 + 5 ** 0.5) / 2
def frozen(sh):
    (n1, a1), (n2, a2), (n3, a3) = sh
    T = 2 * math.pi / math.log(n2 / n1); phase = 0.0 if a1 * a2 < 0 else 0.5
    s2 = math.log(abs(a2 / a1)) / math.log(n2 / n1)
    rho = abs(a3) * n3 ** -s2 / (abs(a1) * n1 ** -s2)
    return T, phase, s2, rho
def binom_tail(n, x, p=0.2): return sum(math.comb(n, k) * p ** k * (1 - p) ** (n - k) for k in range(x, n + 1))
def ranks(v):
    s = sorted(range(len(v)), key=lambda k: v[k]); r = [0.0] * len(v); k = 0
    while k < len(s):
        m = k
        while m + 1 < len(s) and v[s[m + 1]] == v[s[k]]: m += 1
        for t in range(k, m + 1): r[s[t]] = (k + m) / 2 + 1
        k = m + 1
    return r
def spearman(a, b):
    ra, rb = ranks(a), ranks(b); n = len(a); ma = sum(ra) / n; mb = sum(rb) / n
    den = (sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb)) ** 0.5
    return float("nan") if den == 0 else sum((x - ma) * (y - mb) for x, y in zip(ra, rb)) / den
def main():
    if sys.argv[1] == "index":
        for name, (kind, N, sh, sw, tw) in CASES.items():
            T, ph, s2, rho = frozen(sh)
            print(f"{name:<15} shells {sh}  T2 = {T:.10f}  zeros expected near (k + {ph}) T2  sigma_2 = {s2:.4f}  rho = {rho:.4f}")
        return
    d, Z = sys.argv[2], sys.argv[3]; rows = []; fail = False
    for name, (kind, N, sh, (s0, s1), (t0, t1)) in CASES.items():
        T, ph, s2, rho = frozen(sh); zs = []
        for l in open(os.path.join(d, kind + ".txt")):
            m = re.search(r"-> zero ([-\d.]+) ([-\d.]+) \|Z\|=([\d.e+-]+)", l)
            if m:
                sg, t = float(m.group(1)), float(m.group(2))
                if s0 <= sg <= s1 and t0 <= t <= t1 and not any(abs(sg - a) < 1e-6 and abs(t - b) < 1e-6 for a, b in zs): zs.append((sg, t))
        out = subprocess.run([Z, kind, str(4 * N), "evalmany"], input="".join(f"{a} {b}\n" for a, b in zs), capture_output=True, text=True).stdout.split()
        kept = [z for z, v in zip(zs, out) if float(v) < 1e-3]; dropped = len(zs) - len(kept)
        off = [t / T - ph - round(t / T - ph) for _, t in kept]; x = sum(1 for o in off if abs(o) <= 0.1); n = len(kept)
        Tw = T * GOLD; xw = sum(1 for _, t in kept if abs(t / Tw - round(t / Tw)) <= 0.1)
        verdict = "inconclusive (n < 8)" if n < 8 else ("H supported" if binom_tail(n, x) < 1e-3 else "H refuted")
        print(f"\n{name}: window sigma [{s0}, {s1}], t [{t0}, {t1}]; candidates {len(zs)}, dropped by the 4N filter {dropped}, kept n = {n}")
        print(f"   in band x = {x}; P(Bin(n, 0.2) >= x) = {binom_tail(n, x):.2e} -> {verdict}; rho = {rho:.4f}")
        print("   offsets:", " ".join(f"{o:+.3f}" for o in off))
        print(f"   wrong period (golden ratio x T2): {xw} of {n}, P = {binom_tail(n, xw):.2e}")
        print("   zeros:", " ".join(f"{a:.6f}+{b:.6f}i" for a, b in kept))
        if "control" in name:
            want = {"zns": (11, 11), "cscl": (9, 6)}[kind]
            ok = (n, x) == want; print(f"   CONTROL {'PASS' if ok else 'FAIL'}: F45 found n = {want[0]}, x = {want[1]}"); fail |= not ok
        else: rows.append((name, rho, n, x))
    use = [(r, x / n) for _, r, n, x in rows if n >= 8]
    print("\nPrediction A (Spearman between rho and the in-band fraction, new crystals with n >= 8):")
    if fail: print("   NO VERDICT: a control failed")
    elif len(use) < 4: print(f"   inconclusive: {len(use)} crystals with n >= 8 (4 needed)")
    else:
        r = spearman([u[0] for u in use], [u[1] for u in use]); print(f"   rho_S = {r:.3f} over {len(use)} crystals -> {'held' if r < -0.5 else 'refuted'}")
    sys.exit(1 if fail else 0)
main()
