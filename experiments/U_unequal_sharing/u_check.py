#!/usr/bin/env python3
"""Track U (prereg/U_unequal_sharing.md): exact checks of U1-U3 on the real contact graphs. Rational arithmetic, own max-flow.
Written with AI assistance. Usage: u_check.py [mutant]"""
import sys, itertools
from fractions import Fraction as Q
from collections import deque
MUT = len(sys.argv) > 1 and sys.argv[1] == "mutant"
def maxflow(n, edges, s, t):
    """Dinic with exact capacities; edges = [(u, v, cap)]"""
    g = [[] for _ in range(n)]
    for u, v, c in edges:
        g[u].append([v, c, len(g[v])]); g[v].append([u, Q(0), len(g[u]) - 1])
    flow = Q(0)
    while True:
        lvl = [-1] * n; lvl[s] = 0; dq = deque([s])
        while dq:
            u = dq.popleft()
            for v, c, _ in g[u]:
                if c > 0 and lvl[v] < 0: lvl[v] = lvl[u] + 1; dq.append(v)
        if lvl[t] < 0: return flow
        it = [0] * n
        def dfs(u, f):
            if u == t: return f
            while it[u] < len(g[u]):
                e = g[u][it[u]]; v, c, r = e
                if c > 0 and lvl[v] == lvl[u] + 1:
                    d = dfs(v, min(f, c))
                    if d > 0: e[1] -= d; g[v][r][1] += d; return d
                it[u] += 1
            return Q(0)
        while True:
            f = dfs(s, Q(10 ** 9))
            if f == 0: break
            flow += f
def contacts(sites, cell, d2):
    """sites: list of (species, exact fractional coords); returns list of (i, j) with i of species 0, one entry per neighbour vector"""
    out = []
    for i, (si, p) in enumerate(sites):
        if si != 0: continue
        for j, (sj, q) in enumerate(sites):
            if sj != 1: continue
            for sh in itertools.product((-1, 0, 1), repeat=3):
                v = [(q[k] + sh[k] - p[k]) * cell[k] for k in range(3)]
                if sum(x * x for x in v) == d2: out.append((i, j))
    return out
def cscl():
    s = [(0, (Q(i, 2), Q(j, 2), Q(k, 2))) for i, j, k in itertools.product(range(2), repeat=3)] + [(1, (Q(2 * i + 1, 4), Q(2 * j + 1, 4), Q(2 * k + 1, 4))) for i, j, k in itertools.product(range(2), repeat=3)]
    return s, contacts(s, (4, 4, 4), 3)            # cube side 2, cell side 4, contact^2 = 3
def nacl():
    s = [((i + j + k) % 2, (Q(i, 4), Q(j, 4), Q(k, 4))) for i, j, k in itertools.product(range(4), repeat=3)]
    return s, contacts(s, (4, 4, 4), 1)
def th3p4():
    u = Q(1, 12); h, q4, t4 = Q(1, 2), Q(1, 4), Q(3, 4); md = lambda p: tuple(x % 1 for x in p)
    a = [(Q(3, 8), Q(0), q4), (Q(1, 8), Q(0), t4)]; a = a + [(p[2], p[0], p[1]) for p in a] + [(p[1], p[2], p[0]) for p in a]
    c = [(u, u, u), (-u + h, -u, u + h), (-u, u + h, -u + h), (u + h, -u + h, -u), (u + q4, u + q4, u + q4), (-u + q4, -u + t4, u + t4), (u + t4, -u + q4, -u + t4), (-u + t4, u + t4, -u + q4)]
    A = sorted(set(md(p) for p in a) | set(md((p[0] + h, p[1] + h, p[2] + h)) for p in a)); C = sorted(set(md(p) for p in c) | set(md((p[0] + h, p[1] + h, p[2] + h)) for p in c))
    s = [(0, p) for p in A] + [(1, p) for p in C]
    return s, contacts(s, (24, 24, 24), 69)        # cell side 24, contact^2 = 7^2 + 2^2 + 4^2 = 69
fails = []
def check(name, ok, detail):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}: {detail}"); 
    if not ok: fails.append(name)
S = {"CsCl": cscl(), "Th3P4": th3p4(), "NaCl": nacl()}
EXP = {"CsCl": (8, 8, 8, 8), "Th3P4": (12, 16, 8, 6), "NaCl": (32, 32, 6, 6)}
deg = {}
for name, (sites, con) in S.items():
    nA = sum(1 for s, _ in sites if s == 0); nB = len(sites) - nA; dA = {}; dB = {}
    for i, j in con: dA[i] = dA.get(i, 0) + 1; dB[j] = dB.get(j, 0) + 1
    za, zb = set(dA.values()), set(dB.values()); deg[name] = (nA, nB, len(con))
    check(f"control: {name} sites and coordination", (nA, nB) == EXP[name][:2] and za == {EXP[name][2]} and zb == {EXP[name][3]} and len(dA) == nA and len(dB) == nB, f"{nA} + {nB} sites, Z = {sorted(za)}:{sorted(zb)}, {len(con)} contacts")
def free_feasible(name, phi, ignore_budget=False):
    sites, con = S[name]; n = len(sites); E = len(con); s, t = n + E, n + E + 1; ed = []
    for e, (i, j) in enumerate(con): ed += [(s, n + e, 2 * phi), (n + e, i, Q(10 ** 6)), (n + e, j, Q(10 ** 6))]
    ed += [(i, t, Q(10 ** 6) if ignore_budget else Q(1)) for i in range(n)]
    return maxflow(n + E + 2, ed, s, t) == 2 * phi * E
def equal_max(name, k):
    """largest number of stable contacts when each endpoint must give phi: every site supports at most k = floor(1/phi) contacts"""
    sites, con = S[name]; n = len(sites); s, t = n, n + 1; mult = {}
    for i, j in con: mult[(i, j)] = mult.get((i, j), 0) + 1
    ed = [(s, i, Q(k)) for i, (sp, _) in enumerate(sites) if sp == 0] + [(j, t, Q(k)) for j, (sp, _) in enumerate(sites) if sp == 1] + [(i, j, Q(c)) for (i, j), c in mult.items()]
    return maxflow(n + 2, ed, s, t)
print("\n== U2: thresholds of full bonding under free sharing (exact max-flow) ==")
TH = {"CsCl": Q(1, 8), "Th3P4": Q(7, 48), "NaCl": Q(1, 6)}; eps = Q(1, 10 ** 6)
for name, th in TH.items():
    a, b = free_feasible(name, th, ignore_budget=MUT), free_feasible(name, th + eps, ignore_budget=MUT)
    check(f"U2 {name}: feasible at phi = {th} (1/phi = {float(1 / th):.4f}), infeasible at phi + 1e-6", a and not b, f"{a}, {b}")
print("\n== negative control: equal sharing puts the Th3P4 threshold back at 1/8 ==")
for k in (8, 7, 6):
    sT = equal_max("Th3P4", k); check(f"equal sharing, cap {k}: all 96 contacts of Th3P4 stable only if k = 8", (sT == 96) == (k == 8), f"{sT} of 96")
print("\n== U1: equal sharing, E_Th3P4 = (6/7) E_CsCl for every cap k and every m ==")
ok = True
for k in range(1, 9):
    sC, sT, sN = equal_max("CsCl", k), equal_max("Th3P4", k), equal_max("NaCl", k)
    pc, pt, pn = sC / 16, sT / 28, sN / 64
    line = f"k = {k}: stable contacts per particle CsCl {pc}, Th3P4 {pt}, NaCl {pn}"
    for m in (Q(1, 10), Q(1, 2), Q(1), Q(3), Q(10)):
        eC = -pc + m * (4 - pc); eT = -pt + m * (Q(24, 7) - pt); eN = -pn + m * (3 - pn)
        if eT != Q(6, 7) * eC or eT < min(eC, 0): ok = False
        if eT < min(eC, eN, 0): ok = False
    print("  " + line)
check("U1 on the real graphs: identity holds and Th3P4 is never strictly lowest (k = 1..8, m in {0.1, 0.5, 1, 3, 10})", ok, "exact rationals")
print("\n== U3: free sharing, Th3P4 strictly lowest at phi = 7/48 for every m > 0 ==")
ok = True; phi = Q(7, 48)
for m in (Q(1, 100), Q(1, 10), Q(1, 2), Q(1), Q(3), Q(10), Q(100)):
    eT = Q(-24, 7)                                   # all contacts stable (U2)
    eC_low = -(1 + m) * min(Q(4), 1 / (2 * phi)) + 4 * m   # lower bound: stable contacts per particle <= 1/(2 phi)
    eN = Q(-3)                                       # NaCl fully stable at 7/48 < 1/6: exact
    phi1 = (1 + m) / (2 * (Q(24, 7) + 4 * m))
    if not (eT < eC_low and eT < eN and eT < 0 and Q(1, 8) < phi1 < Q(7, 48)): ok = False
    print(f"  m = {float(m):7.2f}: E_Th3P4 = {float(eT):.4f}, E_CsCl >= {float(eC_low):.4f}, E_NaCl = {float(eN):.4f}; sufficient window ({float(phi1):.5f}, {float(phi):.5f}], i.e. 1/phi in [{float(1 / phi):.3f}, {float(1 / phi1):.3f})")
check("U3 at phi = 7/48", ok, "Th3P4 strictly below CsCl (budget bound), NaCl and the empty state")
print("\n== order of the winners as phi grows (budget bound used as an equality for partly bonded structures: mean field) ==")
def E(name, phi, m):
    c = {"CsCl": Q(4), "Th3P4": Q(24, 7), "NaCl": Q(3)}[name]; s = min(c, 1 / (2 * phi)); return -(1 + m) * s + m * c
for m in (Q(1, 10), Q(1), Q(10)):
    seq = []
    for i in range(200, 801):
        phi = Q(i, 2000); w = min(("empty", "CsCl", "Th3P4", "NaCl"), key=lambda nm: Q(0) if nm == "empty" else E(nm, phi, m))
        if not seq or seq[-1][0] != w: seq.append((w, float(phi)))
    print(f"  m = {float(m):5.2f}: " + " -> ".join(f"{w} from phi = {p:.4f}" for w, p in seq))
print("\n== exploratory (seen before freezing): the preprint's numbers ==")
f = {"CsCl": 0.11, "Th3P4": 0.17, "NaCl": 0.21}
lo = max(TH["Th3P4"] and 0, 0); 
print(f"  symmetric systems, all contacts stable in the observed lattice but not in the next denser one: lambda in ({max((1 / 8) / 0.17, (7 / 48) / 0.21):.3f}, {min((7 / 48) / 0.17, (1 / 6) / 0.21, (1 / 8) / 0.11):.3f}]")
for label, vA, zA, vB, zB in (("CaF2 (1), valencies 3.5 / 4.3 on sites 8 / 4", 3.5, 8, 4.3, 4), ("CaF2 (2), 3.2 / 6.2 on 8 / 4", 3.2, 8, 6.2, 4), ("UH3, 3.7 / 11.5 on 4 / 12", 3.7, 4, 11.5, 12), ("UH3, other assignment 3.7 / 11.5 on 12 / 4", 3.7, 12, 11.5, 4)):
    x = vA / zA + vB / zB; print(f"  {label}: v_A/Z_A + v_B/Z_B = {x:.3f}; all contacts stable iff lambda <= {x / 2:.3f}")
print("\nfailed:", fails); sys.exit(1 if fails else 0)
