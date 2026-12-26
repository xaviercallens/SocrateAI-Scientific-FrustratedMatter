#!/usr/bin/env python3
"""Independent verification of Track W3: ligand-budget grid search, tie handling,
1e-12 tolerance artifact in w23.py, and 3:4 convex-combination obstruction."""
import math
from pathlib import Path
import sys
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify_w2 import build_all_structures, check_coordination, lattice_yukawa_parts

structs = build_all_structures()
LATS = ("cscl", "th3p4", "nacl", "zns")
OBS = ("cscl", "th3p4", "nacl")
XS = [8.0, 12.0, 16.0]

Z_SITES = {}
LIKE_SUMS = {x: {} for x in XS}

for name in LATS:
    cell, coords, charges = structs[name]
    _, zp, zm, _, _ = check_coordination(cell, coords, charges)
    assert len(zp) == 1 and len(zm) == 1
    n_plus = int(np.sum(charges > 0))
    n_minus = int(np.sum(charges < 0))
    Z_SITES[name] = [zp[0]] * n_plus + [zm[0]] * n_minus
    _, elike, _ = lattice_yukawa_parts(cell, coords, charges, XS, r_cut=18.0)
    for idx, xv in enumerate(XS):
        LIKE_SUMS[xv][name] = float(elike[idx])

print("=== 1. Verify 3:4 Bonding Identity & Like-Charge Sums vs 3:4 Mean ===")
for feff in (0.0, 0.05, 0.11, 1 / 8, 1 / 7, 1 / 6, 0.21, 0.30):
    b_cs = np.mean([min(1.0, z * feff) for z in Z_SITES["cscl"]])
    b_th = np.mean([min(1.0, z * feff) for z in Z_SITES["th3p4"]])
    b_na = np.mean([min(1.0, z * feff) for z in Z_SITES["nacl"]])
    err = abs(b_th - (3.0 * b_cs + 4.0 * b_na) / 7.0)
    assert err < 1e-15, f"3:4 bonding mean failed at feff={feff}: {err}"
print("3:4 bonding identity verified to < 1e-15 across all saturation regimes.")

for xv in XS:
    rc = LIKE_SUMS[xv]["cscl"]
    rt = LIKE_SUMS[xv]["th3p4"]
    rn = LIKE_SUMS[xv]["nacl"]
    rz = LIKE_SUMS[xv]["zns"]
    m34 = (3.0 * rc + 4.0 * rn) / 7.0
    print(f"x={int(xv):>2}: r_CsCl={rc:.6e}, r_Th3P4={rt:.6e}, r_NaCl={rn:.6e}, r_ZnS={rz:.6e} | 3:4_mean={m34:.6e} | r_Th3P4 > mean: {rt > m34} (excess {rt - m34:+.4e})")

print("\n=== 2. Grid Search Replay & Tie / Tolerance Audit ===")
lams = [0.5 + 0.01 * i for i in range(101)]
rhos = [0.0] + [10 ** (-3 + 0.01 * i) for i in range(int(round((math.log10(50) + 3) / 0.01)) + 1)]
print(f"Grid dimensions: len(lams)={len(lams)}, len(rhos)={len(rhos)}, total pairs={len(lams)*len(rhos)}, rho_max={rhos[-1]:.6f}")


def energies(f, lam, rho, xv):
    feff = lam * f
    return {
        k: -float(np.mean([min(1.0, z * feff) for z in Z_SITES[k]])) + rho * LIKE_SUMS[xv][k]
        for k in LATS
    }


def prod_winner(es):
    best = None
    for k in LATS:
        e = es[k]
        if best is None or e < best[0] - 1e-12:
            best = (e, k)
    return best[1]


def exact_minimizers(es, rel_tol=1e-14):
    """Return tuple of all lattices achieving the true minimum (exact tie detection)."""
    m = min(es.values())
    # At rho = 0, saturated bonding values are exact -1.0; for rho > 0, check exact minimum up to machine eps of differences
    ties = tuple(k for k in LATS if abs(es[k] - m) <= rel_tol * max(1.0, abs(m)) and (es[k] == m or abs(es[k] - m) == 0.0))
    return ties


for label, fs in (("measured (0.11, 0.17, 0.21)", (0.11, 0.17, 0.21)), ("variant (1/8, 1/7, 1/6)", (1 / 8, 1 / 7, 1 / 6))):
    for xv in (12.0, 8.0, 16.0):
        prod_hits = 0
        strict_hits = 0
        consistent_tiebreak_hits = 0
        th3p4_tied_min_f2 = 0
        eps_1e12_misclassifications = 0

        for lam in lams:
            for rho in rhos:
                e_list = [energies(f, lam, rho, xv) for f in fs]
                pw = tuple(prod_winner(es) for es in e_list)
                if pw == OBS:
                    prod_hits += 1

                # True minimizer sets (treating exact float equality at rho=0 and strict ordering for rho>0)
                min_sets = []
                for es in e_list:
                    if rho == 0.0:
                        m = min(es.values())
                        min_sets.append(tuple(k for k in LATS if abs(es[k] - m) < 1e-15))
                    else:
                        m = min(es.values())
                        min_sets.append(tuple(k for k in LATS if es[k] == m))

                if "th3p4" in min_sets[1]:
                    th3p4_tied_min_f2 += 1

                # Strict unique winner match
                if all(len(ms) == 1 for ms in min_sets) and tuple(ms[0] for ms in min_sets) == OBS:
                    strict_hits += 1

                # Check if ANY single permutation of LATS breaking ties consistently produces OBS
                for perm in (
                    ("th3p4", "cscl", "nacl", "zns"),
                    ("th3p4", "nacl", "cscl", "zns"),
                    ("cscl", "th3p4", "nacl", "zns"),
                    ("nacl", "th3p4", "cscl", "zns"),
                ):
                    w_perm = tuple(next(k for k in perm if k in ms) for ms in min_sets)
                    if w_perm == OBS:
                        consistent_tiebreak_hits += 1
                        break

                # Check if producer's 1e-12 threshold picked a lattice that is NOT in the true minimizer set (for rho > 0)
                if rho > 0.0:
                    for pw_i, ms_i in zip(pw, min_sets):
                        if pw_i not in ms_i:
                            eps_1e12_misclassifications += 1
                            break

        # Also inspect coarse grid rhos[::20] with exact strict argmin vs producer 1e-12
        coarse_prod = {}
        coarse_exact = {}
        for lam in lams:
            for rho in rhos[::20]:
                e_list = [energies(f, lam, rho, xv) for f in fs]
                sp = tuple(prod_winner(es) for es in e_list)
                coarse_prod[sp] = coarse_prod.get(sp, 0) + 1
                # Exact argmin with LATS tie-break only on true equality (rho == 0)
                se = []
                for es in e_list:
                    if rho == 0.0:
                        m = min(es.values())
                        se.append(next(k for k in LATS if abs(es[k] - m) < 1e-15))
                    else:
                        se.append(min(LATS, key=lambda k: es[k]))
                se = tuple(se)
                coarse_exact[se] = coarse_exact.get(se, 0) + 1

        top_p = sorted(coarse_prod.items(), key=lambda t: -t[1])[:4]
        top_e = sorted(coarse_exact.items(), key=lambda t: -t[1])[:4]
        print(
            f"{label}, x={int(xv):>2}: prod_hits={prod_hits}/47672, strict_hits={strict_hits}/47672, "
            f"any_consistent_tiebreak_hits={consistent_tiebreak_hits}/47672 | "
            f"pairs with Th3P4 tied for global min at f2 (all at rho=0): {th3p4_tied_min_f2} | "
            f"pairs with rho>0 misclassified by 1e-12 tol: {eps_1e12_misclassifications}"
        )
        if top_p != top_e:
            print(f"   coarse grid producer (1e-12): {top_p}")
            print(f"   coarse grid exact    (0 tol): {top_e}")
