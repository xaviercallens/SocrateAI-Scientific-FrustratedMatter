"""F15-N N3: Arb enclosure of m for one k-point periodic configuration, and of its gap to mcc (tier B at one point).
Input: a JSON file with B (3x3 floats, rows; any scale: rescaled exactly to |det| = k in Arb), P (k x 3 ints), q (int),
optional d (k x 3 floats). All inputs are converted exactly (floats are dyadic rationals), so the configuration is
the exact one described by the file.
  m = (1/k) sum_{i,j} sum_n ' e^{-pi a |p_j - p_i + n B|^2} + (1/k^2) sum_{h != 0} e^{-pi a |h B^{-T}|^2} |S(h)|^2.
Truncation: terms with squared length >= R2 are dropped and bounded:
  real part: for each i the points p_j - p_i + l (all j, l) form a set of density one with minimal distance >= d0, so the
  number with |x| < r is <= ((r + d0/2)/(d0/2))^3 (disjoint balls); dual part: Lambda* has minimal norm >= nu and
  |S|^2/k^2 <= 1, number of xi with |xi| < r is <= ((r + nu/2)/(nu/2))^3. Each sum over shells R2 + j <= r^2 < R2 + j + 1
  is bounded by count(sqrt(R2 + j + 1)) e^{-pi a (R2 + j)}. d0, nu are certified minima over the enumerated (complete)
  ball, which contains every vector of length < sqrt(R2) (box from |u_c| <= R |col c of B^{-1}|, plus margin).
m_mcc = 2 (theta_mcc(a) - 1) from F12-H3 arbtheta (independent code), and also recomputed here as a control.
Usage: python cert_config.py a config.json [R2]"""
import sys, json, itertools, math
from flint import arb, acb, ctx
ctx.prec = 512
PI = arb.pi()
sys.path.insert(0, __file__.rsplit("/", 1)[0] + "/../../F12_tropical/H3")
import arbtheta as T   # read-only import of the F12-H3 Arb theta functions
ctx.prec = 512        # arbtheta sets 300 at import

def det3(M):
    a, b, c = M[0]; d, e, f = M[1]; g, h, i = M[2]
    return a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)

def inv3(M):
    a, b, c = M[0]; d, e, f = M[1]; g, h, i = M[2]
    det = det3(M)
    adj = [[e * i - f * h, c * h - b * i, b * f - c * e],
           [f * g - d * i, a * i - c * g, c * d - a * f],
           [d * h - e * g, b * g - a * h, a * e - b * d]]
    return [[adj[r][s] / det for s in range(3)] for r in range(3)]

def m_config(a, Bf, P, q, d=None, R2=None):
    k = len(P)
    a = arb(a)
    if R2 is None:
        R2 = 1.25 + 60.0 / (math.pi * float(a.mid()))
    R2a = arb(R2)
    B = [[arb(x) for x in row] for row in Bf]
    dt = det3(B)
    lam = (arb(k) / abs(dt)).root(3)
    B = [[lam * x for x in row] for row in B]
    Bi = inv3(B)
    BiT = [[Bi[c][r] for c in range(3)] for r in range(3)]           # rows of B^{-T}
    s = [[arb(P[i][c]) / q + (arb(d[i][c]) if d else arb(0)) for c in range(3)] for i in range(k)]
    # floats for the box only
    Bif = [[float(x.mid()) for x in row] for row in Bi]
    Bff = [[float(x.mid()) for x in row] for row in B]
    R = math.sqrt(R2)
    w = [math.sqrt(sum(Bif[r][c] ** 2 for r in range(3))) for c in range(3)]
    M = [int(math.ceil(R * w[c])) + 2 for c in range(3)]
    real = arb(0); d0 = None; nreal = 0
    for i in range(k):
        for j in range(k):
            for n in itertools.product(*[range(-M[c], M[c] + 1) for c in range(3)]):
                if i == j and not any(n):
                    continue
                u = [s[j][c] - s[i][c] + n[c] for c in range(3)]
                x = [u[0] * B[0][c] + u[1] * B[1][c] + u[2] * B[2][c] for c in range(3)]
                r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2]
                if r2 > R2a:
                    continue
                real += (-PI * a * r2).exp(); nreal += 1
                lo = r2.lower()
                d0 = lo if (d0 is None or lo < d0) else d0
    real = real / k
    wh = [math.sqrt(sum(Bff[r][c] ** 2 for c in range(3))) for r in range(3)]
    Mh = [int(math.ceil(R * wh[c])) + 2 for c in range(3)]
    rec = arb(0); nu = None; nrec = 0; nzero = 0
    for h in itertools.product(*[range(-Mh[c], Mh[c] + 1) for c in range(3)]):
        if not any(h):
            continue
        xi = [h[0] * BiT[0][c] + h[1] * BiT[1][c] + h[2] * BiT[2][c] for c in range(3)]
        x2 = xi[0] * xi[0] + xi[1] * xi[1] + xi[2] * xi[2]
        if x2 > R2a:
            continue
        lo = x2.lower()
        nu = lo if (nu is None or lo < nu) else nu
        S = acb(0)
        for i in range(k):
            ph = 2 * PI * (h[0] * s[i][0] + h[1] * s[i][1] + h[2] * s[i][2])
            S += acb(ph.cos(), ph.sin())
        S2 = S.real * S.real + S.imag * S.imag     # not ** 2: arb pow of a ball containing 0 gives nan
        if S2.contains(0):
            nzero += 1
        term = (-PI * a * x2).exp() * S2
        if not term.is_finite():
            print('NONFINITE', h, x2, S, file=sys.stderr)
        rec += term; nrec += 1
    rec = rec / (k * k)
    # tails
    def shells(minsq):
        rad = minsq.sqrt() / 2
        tot = arb(0)
        for jj in range(0, 2000):
            r = (R2a + jj + 1).sqrt()
            tot += ((r + rad) / rad) ** 3 * (-PI * a * (R2a + jj)).exp()
        return tot
    tail = shells(d0) + shells(nu)
    m = real + rec + arb(0, tail.upper())
    return dict(m=m, real=real, rec=rec, tail=tail, d0=d0, nu=nu, nreal=nreal, nrec=nrec, nzeroS=nzero)

def m_mcc(a):
    A, C = T.LAT["mcc"]
    return 2 * T.theta_m1(arb(a), A, C)

if __name__ == "__main__":
    a = float(sys.argv[1]); cfg = json.load(open(sys.argv[2]))
    R2 = float(sys.argv[3]) if len(sys.argv) > 3 else None
    r = m_config(a, cfg["B"], cfg["P"], cfg["q"], cfg.get("d"), R2)
    mm = m_mcc(a)
    gap = r["m"] - mm
    out = dict(a=a, k=len(cfg["P"]), m=r["m"].str(25), m_mcc=mm.str(25), gap=gap.str(20),
               gap_rel=(gap / mm).str(20), gap_positive=bool(gap > 0), gap_negative=bool(gap < 0),
               tail=r["tail"].str(5), d0=r["d0"].str(15), nu=r["nu"].str(15), nreal=r["nreal"], nrec=r["nrec"],
               nzeroS=r["nzeroS"])
    print(json.dumps(out))
