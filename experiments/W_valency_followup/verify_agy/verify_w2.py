#!/usr/bin/env python3
"""Independent crystallographic derivation and screened Coulomb energy computation for Track W2.
Written BEFORE reading w23.py: derives Th3P4 (space group I-43d, No. 220, 12a + 16c u=1/12),
fluorite CaF2 (Fm-3m), AlB2 (P6/mmm, c/a in {1.08, 1.0, 0.9}), NaCl, CsCl, and ZnS from scratch.
Also computes separated like-charge and opposite-charge sums for Track W3 verification."""
from fractions import Fraction as Q
import math
import numpy as np


def mod1_q(triple):
    return tuple(c - math.floor(c) for c in triple)


def build_th3p4_from_spacegroup(u_frac=Q(1, 12)):
    """Generate space group I-43d (No. 220) by closure of exact rational affine generators mod Z^3:
      - BCC centering: (x + 1/2, y + 1/2, z + 1/2)
      - 3-fold along [111]: (z, x, y)
      - 2_1 screw along x: (x + 1/2, 1/2 - y, -z)
      - d-glide on (1 -1 0): (y + 1/4, x + 1/4, z + 1/4)
    Then take orbits of 12a = (3/8, 0, 1/4) and 16c = (u, u, u)."""
    def gen_bcc(p):
        x, y, z = p
        return mod1_q((x + Q(1, 2), y + Q(1, 2), z + Q(1, 2)))

    def gen_c3(p):
        x, y, z = p
        return mod1_q((z, x, y))

    def gen_21x(p):
        x, y, z = p
        return mod1_q((x + Q(1, 2), Q(1, 2) - y, -z))

    def gen_dglide(p):
        x, y, z = p
        return mod1_q((y + Q(1, 4), x + Q(1, 4), z + Q(1, 4)))

    gens = [gen_bcc, gen_c3, gen_21x, gen_dglide]

    def orbit(seed):
        seen = {mod1_q(seed)}
        queue = [mod1_q(seed)]
        while queue:
            cur = queue.pop()
            for g in gens:
                nxt = g(cur)
                if nxt not in seen:
                    seen.add(nxt)
                    queue.append(nxt)
        return sorted(seen)

    # Also verify group order = 48 by acting on a generic asymmetric point
    asym_orbit = orbit((Q(1, 17), Q(3, 19), Q(5, 23)))
    assert len(asym_orbit) == 48, f"Expected |I-43d / Z^3| = 48, got {len(asym_orbit)}"

    th_12a = orbit((Q(3, 8), Q(0), Q(1, 4)))
    p_16c = orbit((u_frac, u_frac, u_frac))
    return th_12a, p_16c


def make_cubic_crystal(pos_plus_frac, pos_minus_frac):
    """Given fractional coordinates in [0,1)^3 of +1 and -1 species in a cubic cell,
    find the exact minimum opposite-charge distance d_min_frac, scale cell side a = 1 / d_min_frac
    so nearest opposite-charge contact distance d = 1."""
    p_plus = np.array([[float(c) for c in p] for p in pos_plus_frac], dtype=np.float64)
    p_minus = np.array([[float(c) for c in p] for p in pos_minus_frac], dtype=np.float64)
    # Minimum image convention in [-0.5, 0.5)^3 for fractional cell
    diff = p_plus[:, None, :] - p_minus[None, :, :]
    diff -= np.round(diff)
    dists = np.linalg.norm(diff, axis=-1)
    d_min = float(np.min(dists))
    a = 1.0 / d_min
    coords = np.vstack([p_plus, p_minus]) * a
    charges = np.array([1.0] * len(p_plus) + [-1.0] * len(p_minus), dtype=np.float64)
    cell = np.diag([a, a, a])
    return cell, coords, charges, a


def build_all_structures():
    structures = {}

    # 1. CsCl: simple cubic a = 2/sqrt(3), +1 at (0,0,0), -1 at (1/2,1/2,1/2)
    structures["cscl"] = make_cubic_crystal([(0, 0, 0)], [(0.5, 0.5, 0.5)])[:3]

    # 2. NaCl: FCC conventional cell (4 + 4), +1 at FCC, -1 at (1/2,0,0) + FCC
    fcc = [(0, 0, 0), (0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)]
    nacl_minus = [((x + 0.5) % 1.0, y, z) for x, y, z in fcc]
    structures["nacl"] = make_cubic_crystal(fcc, nacl_minus)[:3]

    # 3. ZnS (sphalerite): +1 at FCC, -1 at (1/4,1/4,1/4) + FCC
    zns_minus = [((x + 0.25) % 1.0, (y + 0.25) % 1.0, (z + 0.25) % 1.0) for x, y, z in fcc]
    structures["zns"] = make_cubic_crystal(fcc, zns_minus)[:3]

    # 4. Th3P4: I-43d, 12a and 16c (u = 1/12)
    th_12a, p_16c = build_th3p4_from_spacegroup(Q(1, 12))
    assert len(th_12a) == 12 and len(p_16c) == 16
    cell_th, coords_th, q_th, a_th = make_cubic_crystal(th_12a, p_16c)
    assert abs(a_th - 24.0 / math.sqrt(69.0)) < 1e-14, f"a_th mismatch: {a_th}"
    structures["th3p4"] = (cell_th, coords_th, q_th)

    # 5. CaF2 (fluorite): +1 on 4a (FCC), -1 on 8c ((1/4,1/4,1/4)+FCC and (3/4,3/4,3/4)+FCC)
    caf2_minus = [
        ((x + s) % 1.0, (y + s) % 1.0, (z + s) % 1.0)
        for s in (0.25, 0.75)
        for x, y, z in fcc
    ]
    structures["caf2"] = make_cubic_crystal(fcc, caf2_minus)[:3]

    # 6. AlB2: hexagonal P6/mmm, Al on 1a (0,0,0), B on 2d (1/3,2/3,1/2), (2/3,1/3,1/2)
    for ca in (1.08, 1.0, 0.9):
        a = 1.0 / math.sqrt(1.0 / 3.0 + (ca ** 2) / 4.0)
        c = ca * a
        # Lattice vectors rows: a1, a2 (120 deg), a3
        cell = np.array([
            [a, 0.0, 0.0],
            [-0.5 * a, 0.5 * math.sqrt(3.0) * a, 0.0],
            [0.0, 0.0, c],
        ], dtype=np.float64)
        frac = np.array([
            [0.0, 0.0, 0.0],
            [1.0 / 3.0, 2.0 / 3.0, 0.5],
            [2.0 / 3.0, 1.0 / 3.0, 0.5],
        ], dtype=np.float64)
        coords = frac @ cell
        charges = np.array([1.0, -1.0, -1.0], dtype=np.float64)
        structures[f"alb2_{ca}"] = (cell, coords, charges)

    return structures


def check_coordination(cell, coords, charges, tol=1e-9):
    """Verify nearest opposite-charge distance is 1 for every species, count Z_+ and Z_-,
    and check for like-charge neighbours with r < 1."""
    inv_cell = np.linalg.inv(cell)
    # Bounding integer range for r <= 2.5
    col_norms = np.linalg.norm(inv_cell, axis=0)
    nmax = [int(math.ceil(2.5 * cn)) + 2 for cn in col_norms]
    grid = np.array(
        [(i, j, k) for i in range(-nmax[0], nmax[0] + 1)
         for j in range(-nmax[1], nmax[1] + 1)
         for k in range(-nmax[2], nmax[2] + 1)],
        dtype=np.float64,
    )
    shifts = grid @ cell  # (M, 3)

    z_plus, z_minus = set(), set()
    closer_like_minus = set()
    min_unlike = 1e9
    min_like_ratio = 1e9
    N = len(coords)
    for i in range(N):
        # All images of all j
        disp = (coords[None, :, :] + shifts[:, None, :]) - coords[i]  # (M, N, 3)
        r = np.linalg.norm(disp, axis=-1).ravel()
        q_prod = (charges[i] * charges)[None, :] * np.ones((len(shifts), 1))
        q_prod = q_prod.ravel()
        mask_nonzero = r > 1e-12
        r = r[mask_nonzero]
        q_prod = q_prod[mask_nonzero]

        unlike_r = r[q_prod < 0]
        like_r = r[q_prod > 0]
        min_unlike = min(min_unlike, float(np.min(unlike_r)))
        min_like_ratio = min(min_like_ratio, float(np.min(like_r)))
        cnt_z = int(np.sum(np.abs(unlike_r - 1.0) < tol))
        if charges[i] > 0:
            z_plus.add(cnt_z)
        else:
            z_minus.add(cnt_z)
            closer_like_minus.add(int(np.sum(like_r < 1.0 - tol)))
    return min_unlike, sorted(z_plus), sorted(z_minus), sorted(closer_like_minus), min_like_ratio


def lattice_yukawa_parts(cell, coords, charges, x_list, r_cut=17.0):
    """Compute (E_total, E_like, E_unlike) per particle for each x in x_list,
    where E_total = E_like + E_unlike, E_like = (1/(2N)) sum_{like, r>0} exp(-x r)/r > 0."""
    inv_cell = np.linalg.inv(cell)
    # Tight bounding box in fractional coordinates: |n| <= (r_cut + diam) * ||inv_cell_col||
    cell_diam = float(np.sum(np.linalg.norm(cell, axis=1)))
    col_norms = np.linalg.norm(inv_cell, axis=0)
    nmax = [int(math.ceil((r_cut + cell_diam) * cn)) + 1 for cn in col_norms]
    rx = np.arange(-nmax[0], nmax[0] + 1, dtype=np.float64)
    ry = np.arange(-nmax[1], nmax[1] + 1, dtype=np.float64)
    rz = np.arange(-nmax[2], nmax[2] + 1, dtype=np.float64)
    gx, gy, gz = np.meshgrid(rx, ry, rz, indexing="ij")
    grid = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], axis=-1)
    shifts = grid @ cell
    shift_norms = np.linalg.norm(shifts, axis=-1)
    shifts = shifts[shift_norms <= r_cut + cell_diam]

    N = len(coords)
    like_sums = np.zeros(len(x_list), dtype=np.float64)
    unlike_sums = np.zeros(len(x_list), dtype=np.float64)
    x_arr = np.array(x_list, dtype=np.float64)

    for i in range(N):
        for j in range(N):
            disp = shifts + (coords[j] - coords[i])
            r = np.linalg.norm(disp, axis=-1)
            mask = (r > 1e-12) & (r <= r_cut)
            r = r[mask]
            if len(r) == 0:
                continue
            # Evaluate sum(exp(-x * r) / r) for all x
            vals = np.sum(np.exp(-x_arr[:, None] * r[None, :]) / r[None, :], axis=1)
            if charges[i] * charges[j] > 0:
                like_sums += vals
            else:
                unlike_sums -= vals

    e_like = like_sums / (2.0 * N)
    e_unlike = unlike_sums / (2.0 * N)
    return e_like + e_unlike, e_like, e_unlike


if __name__ == "__main__":
    structs = build_all_structures()
    print("=== 1. Independent Coordination & Geometry Checks ===")
    for name, (cell, coords, charges) in structs.items():
        d_un, zp, zm, cl, d_lk = check_coordination(cell, coords, charges)
        n_plus = int(np.sum(charges > 0))
        n_minus = int(np.sum(charges < 0))
        print(
            f"{name:>10}: sites {n_plus}+{n_minus}, d_unlike_min={d_un:.12f}, "
            f"Z={zp}:{zm}, B-site closer like={cl}, d_like_min={d_lk:.6f}"
        )

    # Also test u = 0.10 control for Th3P4
    th_bad, p_bad = build_th3p4_from_spacegroup(Q(1, 10))
    c_b, cr_b, q_b, _ = make_cubic_crystal(th_bad, p_bad)
    _, zp_b, zm_b, _, _ = check_coordination(c_b, cr_b, q_b)
    print(f"Th3P4 u=1/10 control: Z={zp_b}:{zm_b}")

    x_all = [6.0, 8.0, 10.0, 12.0, 14.0, 16.0]
    print("\n=== 2. Convergence Check at x = 6 (r_cut = 15 vs r_cut = 18) ===")
    for name in ("cscl", "nacl", "th3p4", "caf2", "alb2_1.08"):
        cell, coords, charges = structs[name]
        e15, _, _ = lattice_yukawa_parts(cell, coords, charges, [6.0], r_cut=15.0)
        e18, _, _ = lattice_yukawa_parts(cell, coords, charges, [6.0], r_cut=18.0)
        print(f"{name:>10}: E(6, R=15)={e15[0]:+.12e}, E(6, R=18)={e18[0]:+.12e}, |diff|={abs(e15[0]-e18[0]):.2e}")

    print("\n=== 3. Independent W2 Energies (r_cut = 18.0) ===")
    results = {}
    like_results = {}
    for name, (cell, coords, charges) in structs.items():
        etot, elike, _ = lattice_yukawa_parts(cell, coords, charges, x_all, r_cut=18.0)
        results[name] = etot
        like_results[name] = elike

    cols = ["cscl", "nacl", "zns", "th3p4", "caf2", "alb2_1.08", "alb2_1.0", "alb2_0.9"]
    header = "x    " + " ".join(f"{c:>16}" for c in cols)
    print(header)
    for idx, xv in enumerate(x_all):
        row = f"{int(xv):<4} " + " ".join(f"{results[c][idx]:+16.9e}" for c in cols)
        print(row)

    print("\n=== 4. Ordering Check: CsCl vs Th3P4 vs NaCl ===")
    for idx, xv in enumerate(x_all):
        ec, et, en = results["cscl"][idx], results["th3p4"][idx], results["nacl"][idx]
        order = sorted([("CsCl", ec), ("Th3P4", et), ("NaCl", en)], key=lambda kv: kv[1])
        ord_str = " < ".join(f"{k}({v:.6e})" for k, v in order)
        print(f"x={int(xv):>2}: {ord_str} | E_Th3P4 - E_NaCl = {et - en:+.6e}")

    print("\n=== 5. Separated Like-Charge Sums for W3 (x = 8, 12, 16) ===")
    for idx, xv in enumerate(x_all):
        if int(xv) in (8, 12, 16):
            rc = like_results["cscl"][idx]
            rt = like_results["th3p4"][idx]
            rn = like_results["nacl"][idx]
            rz = like_results["zns"][idx]
            mean_34 = (3.0 * rc + 4.0 * rn) / 7.0
            print(
                f"x={int(xv):>2}: r_CsCl={rc:.9e}, r_Th3P4={rt:.9e}, r_NaCl={rn:.9e}, r_ZnS={rz:.9e} "
                f"| 3:4 mean(CsCl,NaCl)={mean_34:.9e} | r_Th3P4 - mean = {rt - mean_34:+.6e}"
            )
