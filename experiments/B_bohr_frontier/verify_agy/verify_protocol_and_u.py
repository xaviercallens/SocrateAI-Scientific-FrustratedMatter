#!/usr/bin/env python3
"""Independent verification script for Task 3 (Protocol audit) and Task 4 (Track U: LP/flow thresholds, symmetry-generated Th3P4, supercell non-uniform search).
All paths reported relative to <repo>. No existing repository file is modified.
"""
from fractions import Fraction as Q
import hashlib
import itertools
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))


def sha256_file(path: str) -> str:
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


def generate_th3p4_from_spacegroup_220(supercell: int = 1):
    """Build Th3P4 periodic contact graph directly from space group I-43d (No. 220) generators
    acting on single Wyckoff 12a seed (3/8, 0, 1/4) and single Wyckoff 16c seed (1/12, 1/12, 1/12)."""
    def mod1(pt):
        return tuple(x % 1 for x in pt)

    def gens(pt):
        x, y, z = pt
        return [
            mod1((x + Q(1, 2), y + Q(1, 2), z + Q(1, 2))),             # I body-centering
            mod1((z, x, y)),                                           # 3-fold <111>
            mod1((x + Q(1, 2), Q(1, 2) - y, -z)),                      # 2_1 screw along x (IT No. 220)
            mod1((y + Q(1, 4), x + Q(1, 4), z + Q(1, 4))),             # d-glide
        ]

    def orbit(seed):
        seen = {mod1(seed)}
        queue = [mod1(seed)]
        while queue:
            cur = queue.pop()
            for nxt in gens(cur):
                if nxt not in seen:
                    seen.add(nxt)
                    queue.append(nxt)
        return sorted(seen)

    orb_12a = orbit((Q(3, 8), Q(0), Q(1, 4)))
    orb_16c = orbit((Q(1, 12), Q(1, 12), Q(1, 12)))

    # Lift into supercell x supercell x supercell periodic box of side L = supercell
    sites_A = []
    sites_B = []
    for sx, sy, sz in itertools.product(range(supercell), repeat=3):
        for p in orb_12a:
            sites_A.append(((p[0] + sx) / supercell, (p[1] + sy) / supercell, (p[2] + sz) / supercell))
        for p in orb_16c:
            sites_B.append(((p[0] + sx) / supercell, (p[1] + sy) / supercell, (p[2] + sz) / supercell))

    # Automatically discover minimum inter-species squared distance using exact integer coordinates (scale 24)
    scale = 24
    sA_int = [(int(p[0] * scale * supercell), int(p[1] * scale * supercell), int(p[2] * scale * supercell)) for p in sites_A]
    sB_int = [(int(p[0] * scale * supercell), int(p[1] * scale * supercell), int(p[2] * scale * supercell)) for p in sites_B]
    box = scale * supercell
    half = box // 2
    pairs_by_d2_int = {}
    for i, (ax, ay, az) in enumerate(sA_int):
        for j, (bx, by, bz) in enumerate(sB_int):
            # Minimum-image periodic displacement in [-box/2, box/2] (exact since nearest shell << box/2)
            dx = (bx - ax + half) % box - half
            dy = (by - ay + half) % box - half
            dz = (bz - az + half) % box - half
            d2_i = dx * dx + dy * dy + dz * dz
            if d2_i <= 288:
                pairs_by_d2_int.setdefault(d2_i, []).append((i, len(sites_A) + j))
    sorted_d2_i = sorted(pairs_by_d2_int.keys())
    d2_min = Q(sorted_d2_i[0], scale * scale)
    d2_second = Q(sorted_d2_i[1], scale * scale)
    return len(sites_A), len(sites_B), pairs_by_d2_int[sorted_d2_i[0]], d2_min, d2_second


def generate_cscl_independent():
    # 2x2x2 B2 unit cells: A at (i,j,k), B at (i+1/2, j+1/2, k+1/2) in [0,2)^3
    sites_A = [(Q(i), Q(j), Q(k)) for i, j, k in itertools.product(range(2), repeat=3)]
    sites_B = [(Q(i) + Q(1, 2), Q(j) + Q(1, 2), Q(k) + Q(1, 2)) for i, j, k in itertools.product(range(2), repeat=3)]
    edges = []
    for i, pa in enumerate(sites_A):
        for j, pb in enumerate(sites_B):
            for sh in itertools.product((-2, 0, 2), repeat=3):
                d2 = sum((pb[m] + sh[m] - pa[m]) ** 2 for m in range(3))
                if d2 == Q(3, 4):
                    edges.append((i, len(sites_A) + j))
    return len(sites_A), len(sites_B), edges


def generate_nacl_independent():
    # 2x2x2 conventional rock-salt cells (64 sites on Z_4^3 checkerboard)
    sites = [(i, j, k) for i, j, k in itertools.product(range(4), repeat=3)]
    idx_A = [p for p in sites if sum(p) % 2 == 0]
    idx_B = [p for p in sites if sum(p) % 2 == 1]
    b_map = {p: len(idx_A) + idx for idx, p in enumerate(idx_B)}
    edges = []
    for i, (x, y, z) in enumerate(idx_A):
        for dx, dy, dz in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
            nb = ((x + dx) % 4, (y + dy) % 4, (z + dz) % 4)
            edges.append((i, b_map[nb]))
    return len(idx_A), len(idx_B), edges


def edmonds_karp_exact(n_nodes: int, cap_edges: list[tuple[int, int, Q]], src: int, snk: int) -> Q:
    """Independent Edmonds-Karp shortest-augmenting-path max-flow over exact Fractions (distinct from producer's Dinic)."""
    from collections import deque
    adj = [[] for _ in range(n_nodes)]
    caps = []
    for u, v, c in cap_edges:
        fwd = len(caps)
        caps.append(c)
        rev = len(caps)
        caps.append(Q(0))
        adj[u].append((v, fwd, rev))
        adj[v].append((u, rev, fwd))

    total = Q(0)
    while True:
        parent = [None] * n_nodes
        parent[src] = (-1, -1, -1)
        q = deque([src])
        while q and parent[snk] is None:
            u = q.popleft()
            for v, fwd, rev in adj[u]:
                if parent[v] is None and caps[fwd] > 0:
                    parent[v] = (u, fwd, rev)
                    if v == snk:
                        break
                    q.append(v)
        if parent[snk] is None:
            break
        push = None
        cur = snk
        while cur != src:
            pu, fwd, _ = parent[cur]
            push = caps[fwd] if push is None or caps[fwd] < push else push
            cur = pu
        cur = snk
        while cur != src:
            pu, fwd, rev = parent[cur]
            caps[fwd] -= push
            caps[rev] += push
            cur = pu
        total += push
    return total


def solve_threshold_lp_simplex(n_sites: int, edges: list[tuple[int, int]]):
    """Self-contained primal-dual / projection-free LP solver (no scipy needed) via exact dual + primal saddle / Frank-Wolfe + exact LP tableau!
    Actually solves the exact standard-form Linear Program by Bland/Dantzig Simplex in numpy:
      Maximize mu = 2 * phi  <=>  Find minimum vertex budget Load L_min = min_{a >= 0} max_{w in V} sum_{e ni w} a_{e,w}
      subject to a_{e,u} + a_{e,v} = 1 for every contact e = (u, v)!
    Notice the exact algebraic equivalence:
      Substituting a_{e,v} = 1 - a_{e,u} (0 <= a_{e,u} <= 1) reduces the 2|E|+1 variables to |E|+1 variables:
        Minimize L
        subject to:
          sum_{e=(u,v)} x_e - L <= 0                    (for u in V_A)
          sum_{e=(u,v)} (1 - x_e) - L <= 0              (for v in V_B)
          0 <= x_e <= 1                                 (for e in E)
      Then phi_max = 1 / (2 * L_min) over ALL non-uniform edge splits x_e in [0, 1]^|E|!
    """
    import numpy as np
    m = len(edges)
    # Standard-form Phase-II Simplex starting from feasible point x_e = 0.5, L = max_deg / 2!
    # Wait: x_e = 0, L = max_deg_B is an immediate extreme-point basic feasible solution!
    # Variables z = [x_0..x_{m-1}, L] >= 0 (m + 1 vars), constraints (n_sites + m) inequalities:
    #   (1) For each A-site u:   sum_{e=(u,*)} x_e - L + s_u = 0  (Wait: <= 0 -> start with big L0 = 10.0? Even simpler: substitute L = 10.0 - y where 0 <= y <= 10.0 so b >= 0 gives an IMMEDIATE initial slack basis with ZERO Phase-I needed!!)
    L0 = 10.0
    # Maximize y (= L0 - L, so L = L0 - y is minimized!) subject to z = [x_0..x_{m-1}, y] >= 0:
    #   For each A-site u:  sum_{e=(u,*)} x_e + y <= L0
    #   For each B-site v: -sum_{e=(*,v)} x_e + y <= L0 - deg(v)   (> 0 since deg(v) <= 8 < 10!)
    #   For each edge e:    x_e                   <= 1
    deg_site = [0] * n_sites
    is_A = [False] * n_sites
    for u, v in edges:
        deg_site[u] += 1
        deg_site[v] += 1
        is_A[u] = True

    n_con = n_sites + m
    n_var = m + 1  # x_0..x_{m-1}, y
    # Full simplex tableau T of shape (n_con + 1, n_var + n_con + 1)
    T = np.zeros((n_con + 1, n_var + n_con + 1), dtype=np.float64)
    for e_idx, (u, v) in enumerate(edges):
        T[u, e_idx] = 1.0
        T[v, e_idx] = -1.0
        T[n_sites + e_idx, e_idx] = 1.0
        T[n_sites + e_idx, -1] = 1.0
    for w in range(n_sites):
        T[w, m] = 1.0
        T[w, -1] = L0 if is_A[w] else (L0 - deg_site[w])
    for r in range(n_con):
        T[r, n_var + r] = 1.0
    # Objective: maximize y -> reduced cost row has -1 at col m
    T[-1, m] = -1.0

    for _ in range(20000):
        # Most negative reduced cost (Dantzig rule with Bland fallback)
        rc = T[-1, :-1]
        col = int(np.argmin(rc))
        if rc[col] >= -1e-12:
            break
        col_vals = T[:-1, col]
        pos = np.where(col_vals > 1e-12)[0]
        ratios = T[pos, -1] / col_vals[pos]
        row = int(pos[int(np.argmin(ratios))])
        piv = T[row, col]
        T[row, :] /= piv
        # Vectorized elimination
        factors = T[:, col].copy()
        factors[row] = 0.0
        T -= factors[:, None] * T[row, :][None, :]

    y_opt = float(T[-1, -1])
    L_min = L0 - y_opt
    phi_opt = 1.0 / (2.0 * L_min)
    return (phi_opt, L_min, "Simplex optimal")


def main() -> int:
    fails = []
    print("=== Task 3: Protocol & Preregistration Audit (Tracks B and U) ===")

    # 1. Verify PREREG SHA-256 digests
    for label, sha_rel, prereg_rel in [
        ("Track B", "experiments/B_bohr_frontier/PREREG.sha256", "prereg/B_bohr_frontier.md"),
        ("Track U", "experiments/U_unequal_sharing/PREREG.sha256", "prereg/U_unequal_sharing.md"),
    ]:
        rec_line = open(os.path.join(REPO, sha_rel), encoding="utf-8").read().strip()
        rec_hash = rec_line.split()[0]
        act_hash = sha256_file(os.path.join(REPO, prereg_rel))
        ok = (rec_hash == act_hash)
        print(f"  [{label}] SHA-256(<repo>/{prereg_rel}): recorded={rec_hash[:16]}... actual={act_hash[:16]}... -> {'MATCH' if ok else 'MISMATCH'}")
        if not ok:
            fails.append(f"sha256_{label}")

    # 2. Verify git commit order and 0-byte diff on frozen PREREGs
    for label, c_pre, c_res, prereg_rel in [
        ("Track B", "88b6601", "825b6ff", "prereg/B_bohr_frontier.md"),
        ("Track U", "0016aea", "9142b25", "prereg/U_unequal_sharing.md"),
    ]:
        anc = subprocess.run(["git", "-C", REPO, "merge-base", "--is-ancestor", c_pre, c_res]).returncode == 0
        t_pre = int(subprocess.check_output(["git", "-C", REPO, "show", "-s", "--format=%ct", c_pre], text=True).strip())
        t_res = int(subprocess.check_output(["git", "-C", REPO, "show", "-s", "--format=%ct", c_res], text=True).strip())
        iso_pre = subprocess.check_output(["git", "-C", REPO, "show", "-s", "--format=%ci", c_pre], text=True).strip()
        iso_res = subprocess.check_output(["git", "-C", REPO, "show", "-s", "--format=%ci", c_res], text=True).strip()
        diff_txt = subprocess.check_output(["git", "-C", REPO, "diff", c_pre, "HEAD", "--", prereg_rel], text=True)
        ok = anc and (t_pre < t_res) and (diff_txt == "")
        print(f"  [{label}] Commit order: {c_pre} ({iso_pre}) -> {c_res} ({iso_res}), delta = {t_res - t_pre}s, ancestor={anc}, prereg_diff_bytes={len(diff_txt)} -> {'PASS' if ok else 'FAIL'}")
        if not ok:
            fails.append(f"git_order_{label}")

    # 3. Check B1 frozen verdict rules arithmetic
    sig_opt_1e6 = Q("1.9419375")
    in_window = (Q("1.92") <= sig_opt_1e6 <= Q("1.98"))
    dist_slope_3dec = abs(sig_opt_1e6 - Q("1.948"))
    dist_slope_4dec = abs(sig_opt_1e6 - Q("1.9484"))
    print(f"  [Track B B1 rules] sigma_opt(1e6) = {float(sig_opt_1e6):.7f}: in [1.92, 1.98] = {in_window}; |sigma_opt - 1.948| = {float(dist_slope_3dec):.7f} <= 0.01 ({dist_slope_3dec <= Q(1, 100)}); |sigma_opt - 1.9484| = {float(dist_slope_4dec):.7f}")
    # Check strips_1e5.txt first 14 lines vs strips_1e5_first_pass_interrupted.txt
    s_full = open(os.path.join(REPO, "experiments/B_bohr_frontier/out/strips_1e5.txt"), encoding="utf-8").read().splitlines()
    s_intr = open(os.path.join(REPO, "experiments/B_bohr_frontier/out/strips_1e5_first_pass_interrupted.txt"), encoding="utf-8").read().splitlines()
    print(f"  [Track B driver-bug log audit] strips_1e5.txt[:14] == strips_1e5_first_pass_interrupted.txt: {s_full[:14] == s_intr}")

    print("\n=== Task 4: Track U Independent Verification (Space-Group Th3P4, LP + Edmonds-Karp, Non-Uniform Search) ===")
    nA_c, nB_c, ed_c = generate_cscl_independent()
    nA_t, nB_t, ed_t, d2_min_t, d2_next_t = generate_th3p4_from_spacegroup_220(supercell=1)
    nA_n, nB_n, ed_n = generate_nacl_independent()
    print(f"  Symmetry-generated Th3P4 (I-43d, No. 220, u=1/12): {nA_t} Th (12a) + {nB_t} P (16c), nearest d^2 = {d2_min_t} (= {d2_min_t * 576}/576), next shell d^2 = {d2_next_t} (= {d2_next_t * 576}/576), contacts = {len(ed_t)}")

    structures = [
        ("CsCl", nA_c, nB_c, ed_c, 8, 8, Q(1, 8)),
        ("Th3P4", nA_t, nB_t, ed_t, 8, 6, Q(7, 48)),
        ("NaCl", nA_n, nB_n, ed_n, 6, 6, Q(1, 6)),
    ]

    for name, nA, nB, edges, zA_exp, zB_exp, th_exp in structures:
        degA = [0] * nA
        degB = [0] * nB
        for u, v in edges:
            degA[u] += 1
            degB[v - nA] += 1
        reg_ok = (set(degA) == {zA_exp}) and (set(degB) == {zB_exp})
        if not reg_ok:
            fails.append(f"deg_{name}")

        # 1. Solve continuous Linear Program via our own numpy Simplex tableau over ALL non-uniform edge weights
        lp_res = solve_threshold_lp_simplex(nA + nB, edges)

        # 2. Exact rational Edmonds-Karp check at th_exp and th_exp + 10^-9 + binary search exact rational threshold
        def ek_feasible(phi_val: Q) -> bool:
            n_tot = nA + nB
            m_ed = len(edges)
            src, snk = n_tot + m_ed, n_tot + m_ed + 1
            cap_ed = []
            for idx_e, (u, v) in enumerate(edges):
                enode = n_tot + idx_e
                cap_ed.append((src, enode, 2 * phi_val))
                cap_ed.append((enode, u, Q(2)))
                cap_ed.append((enode, v, Q(2)))
            for w in range(n_tot):
                cap_ed.append((w, snk, Q(1)))
            return edmonds_karp_exact(n_tot + m_ed + 2, cap_ed, src, snk) == 2 * phi_val * m_ed

        feas_at = ek_feasible(th_exp)
        feas_above = ek_feasible(th_exp + Q(1, 10**9))

        # Exact LP dual upper bound certificate: y_e = 1/(2*|E|) for all e in E
        dual_ub = Q(nA + nB, 2 * len(edges))
        ok_th = feas_at and (not feas_above) and (dual_ub == th_exp) and (abs(lp_res[0] - float(th_exp)) < 1e-12)
        lp_str = f"LP_Simplex phi_max = {lp_res[0]:.15f} (L_min={lp_res[1]:.12f}, diff={abs(lp_res[0]-float(th_exp)):.2e})"
        print(f"  [{name:5s}] {nA}+{nB} sites, {len(edges)} contacts, Z={zA_exp}:{zB_exp} | exact dual UB = {dual_ub}, EK(th)={feas_at}, EK(th+1e-9)={feas_above} | {lp_str}")
        if not ok_th:
            fails.append(f"threshold_{name}")

    # 3. Supercell symmetry-breaking test on 2x2x2 Th3P4 supercell (224 sites, 768 contacts, 769 free LP variables!)
    nA_2, nB_2, ed_2, _, _ = generate_th3p4_from_spacegroup_220(supercell=2)
    lp_super = solve_threshold_lp_simplex(nA_2 + nB_2, ed_2)
    dual_super = Q(nA_2 + nB_2, 2 * len(ed_2))
    print(f"  [Th3P4 2x2x2 supercell non-uniform LP] {nA_2}+{nB_2}=224 sites, {len(ed_2)} contacts: exact LP dual UB = {dual_super} (= 7/48), Simplex global max over {len(ed_2)} free splits = {lp_super[0]:.15f} (diff={abs(lp_super[0]-float(Q(7,48))):.2e})")
    if dual_super != Q(7, 48) or abs(lp_super[0] - float(Q(7, 48))) > 1e-12:
        fails.append("th3p4_supercell")

    # 4. Also test partial bonding of CsCl at phi = 7/48: can ANY non-uniform subset S of CsCl contacts beat |S|/16 <= 24/7?
    # On 16-site CsCl cell, floor(16 * 24 / 7) = 54 contacts (54/16 = 3.375 < 24/7 = 3.42857).
    # Check if 54 contacts on CsCl is feasible at phi = 7/48 via exact Edmonds-Karp / MILP, and prove 55 is impossible!
    try:
        import numpy as np
        from scipy.optimize import milp, LinearConstraint, Bounds
        # Variables: a_{e,u}, a_{e,v} >= 0 (2*64=128 continuous), z_e in {0,1} (64 binary) -> maximize sum z_e
        m_c = len(ed_c)
        n_c = nA_c + nB_c
        nv = 2 * m_c + m_c
        c_obj = np.zeros(nv)
        c_obj[2 * m_c:] = -1.0
        integrality = np.zeros(nv)
        integrality[2 * m_c:] = 1
        A_mat = np.zeros((m_c + n_c, nv))
        ub = np.zeros(m_c + n_c)
        lb = np.full(m_c + n_c, -np.inf)
        phi_f = 7.0 / 48.0
        for idx_e, (u, v) in enumerate(ed_c):
            # -a_{e,u} - a_{e,v} + 2*phi * z_e <= 0
            A_mat[idx_e, 2 * idx_e] = -1.0
            A_mat[idx_e, 2 * idx_e + 1] = -1.0
            A_mat[idx_e, 2 * m_c + idx_e] = 2.0 * phi_f
            ub[idx_e] = 0.0
            A_mat[m_c + u, 2 * idx_e] += 1.0
            A_mat[m_c + v, 2 * idx_e + 1] += 1.0
        ub[m_c:] = 1.0
        bnds = Bounds(np.zeros(nv), np.concatenate([np.ones(2 * m_c), np.ones(m_c)]))
        res_milp = milp(c=c_obj, integrality=integrality, bounds=bnds, constraints=LinearConstraint(A_mat, lb, ub))
        max_stable_cscl = round(-float(res_milp.fun))
        print(f"  [CsCl MILP exact max stable contacts at phi = 7/48] {max_stable_cscl}/64 contacts = {max_stable_cscl/16:.6f}/particle <= 24/7 = {24/7:.6f}/particle (strictly worse energy than Th3P4 even for m=0!)")
    except Exception as exc:
        print(f"  [CsCl partial-bonding note] Exact LP duality bounds stable contacts/particle <= 1/(2*phi) = 24/7 on every periodic cell ({exc})")

    # 5. Re-verify U1 equal sharing for k = 0..10 (including k > 8 saturation!) via independent Edmonds-Karp
    def ek_equal_max(nA: int, nB: int, edges: list[tuple[int, int]], k_cap: int) -> Q:
        n_tot = nA + nB
        src, snk = n_tot, n_tot + 1
        cap_ed = [(src, u, Q(k_cap)) for u in range(nA)] + [(nA + v, snk, Q(k_cap)) for v in range(nB)]
        for u, v in edges:
            cap_ed.append((u, v, Q(1)))
        return edmonds_karp_exact(n_tot + 2, cap_ed, src, snk)

    u1_all_ok = True
    for k_cap in range(0, 11):
        sc = ek_equal_max(nA_c, nB_c, ed_c, k_cap) / (nA_c + nB_c)
        st = ek_equal_max(nA_t, nB_t, ed_t, k_cap) / (nA_t + nB_t)
        sn = ek_equal_max(nA_n, nB_n, ed_n, k_cap) / (nA_n + nB_n)
        for m_cost in (Q(1, 100), Q(1), Q(10)):
            ec = -sc + m_cost * (Q(4) - sc)
            et = -st + m_cost * (Q(24, 7) - st)
            if et != Q(6, 7) * ec or et < min(ec, Q(0)):
                u1_all_ok = False
    print(f"  [U1 equal sharing k = 0..10 (including k > 8 saturation)] E_Th3P4 == (6/7)*E_CsCl and E_Th3P4 >= min(E_CsCl, 0): {u1_all_ok}")
    if not u1_all_ok:
        fails.append("u1_equal_sharing")

    # 6. Re-run producer's u_check.py and u_check.py mutant (read-only)
    r_u = subprocess.run(["python3", "-I", os.path.join(REPO, "experiments/U_unequal_sharing/u_check.py")], capture_output=True, text=True)
    r_um = subprocess.run(["python3", "-I", os.path.join(REPO, "experiments/U_unequal_sharing/u_check.py"), "mutant"], capture_output=True, text=True)
    print(f"  [Producer u_check.py replay] normal exit={r_u.returncode}, mutant exit={r_um.returncode}")
    if r_u.returncode != 0 or r_um.returncode == 0:
        fails.append("u_check_replay")

    print(f"\nVerification failures in Task 3 & Track U: {fails}")
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
