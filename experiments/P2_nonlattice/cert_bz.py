"""P2: certify D(q) > 0 for every q not in L* (whole Brillouin zone) for a covolume-one lattice and f_a (see p2arb.py
for the lemmas). Region B (|q - xi0| <= rB): inner ball (0, rho] by Psi_rho + Lemma Q, shells [r_i, r_{i+1}] up to rB by
shell_lb + Lemma Q. Region A: t-boxes covering [0,1/2] x [0,1] x [0,1] (q = t B*; D(-q) = D(q) and periodicity give the
whole space); each box is certified by the Cauchy-Binet bound, or lies inside a closed rB-ball around a dual point
(region B), or is bisected.
Usage: python cert_bz.py LATTICE a rho rB dr [parts] [narrow_sign]
  LATTICE in {mcc, sc}; parts in {B, A, BA} (default BA); narrow_sign = -1 is the planted sign-flip control.
Output: one JSON line per part, and a final verdict line."""
import sys, json, time, itertools, math
from flint import arb
import os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import p2arb as P
from p2arb import PI, iv, dot

lat = sys.argv[1]; a = float(sys.argv[2]); rho = float(sys.argv[3]); rB = float(sys.argv[4]); dr = float(sys.argv[5])
parts = sys.argv[6] if len(sys.argv) > 6 else "BA"
nsign = int(sys.argv[7]) if len(sys.argv) > 7 else 1
B = P.mcc_basis() if lat == "mcc" else P.sc_basis()
T = P.Lat(B, a)
A = arb(a)
t0 = time.time()
ok_all = True
out = dict(lattice=lat, a=a, rho=rho, rB=rB, dr=dr, narrow_sign=nsign, nuL=T.nuL.str(10), nuX=T.nuX.str(10),
           nL=len(T.L), nX=len(T.X))
print(json.dumps(out), flush=True)

if "B" in parts:
    import p2fun as PF
    RG = PF.Region(T)
    DOM = [(0.0, 0.5), (0.0, 0.25), (0.0, 1.0)]     # 4/mmm fundamental domain for q_hat (see p2fun.py), full w half-circle
    res = PF.bnb2(RG, rho, DOM[:2], (4, 4), max_boxes=200000, narrow_sign=nsign)
    Kin = T.K_inner(rho)
    lam = 4 * PI ** 2 * (-PI * A * arb(rho) ** 2).exp()
    schur = bool(res["certified"]) and bool(lam - Kin > 0) and bool((lam - Kin) * res["min_lower"] - Kin ** 2 > 0)
    ok_all &= schur
    print(json.dumps(dict(part="B-inner", r=[0, rho], certified=res["certified"], schur=schur, boxes=res["boxes"],
                          min_psi=None if res["min_lower"] is None else res["min_lower"].str(6), K_in=Kin.str(4),
                          reason=res["reason"], failing=res["failing"][:3], sec=round(time.time() - t0, 1))), flush=True)
    if not schur:
        print(json.dumps(dict(verdict="NOT CERTIFIED (region B inner)")), flush=True)
        sys.exit(0)
    r1 = rho
    while r1 < rB:
        r2 = min(rB, round(r1 + dr, 12))   # exact decimal endpoints; the last shell ends exactly at rB (region A uses rB)
        lam = 4 * PI ** 2 * arb(r1) ** 2 * (-PI * A * arb(r2) ** 2).exp()
        tl = T.shell_tail(r2)
        Nn = PF.shell_N(RG, r2, tails_only=True)
        res = PF.bnb2_shell(RG, r1, r2, lam, Nn, tl, DOM[:2], (4, 4), max_boxes=200000)
        schur = bool(res["certified"])
        ok_all &= schur
        print(json.dumps(dict(part="B-shell", r=[r1, r2], certified=res["certified"], boxes=res["boxes"],
                              min_muT=None if res["min_lower"] is None else res["min_lower"].str(6), N=Nn.str(4),
                              reason=res["reason"], failing=res["failing"][:3], sec=round(time.time() - t0, 1))), flush=True)
        if not schur:
            print(json.dumps(dict(verdict="NOT CERTIFIED (region B shell)")), flush=True)
            sys.exit(0)
        r1 = r2
    assert r1 == rB, "shells must end exactly at rB"

if "A" in parts:
    import pickle
    eps = T.eps(); eps0 = T.eps_parts()
    BS = T.BS
    BSf = [[float(BS[r][c].mid()) for c in range(3)] for r in range(3)]
    XA = T.XA
    XAf = [[float(x[0][c].mid()) for c in range(3)] for x in XA]
    rB2 = arb(rB) ** 2
    ck = os.path.join(os.path.dirname(os.path.abspath(__file__)), "scratch", f"regionA_{lat}_a{a}_rB{rB}.pkl")
    if os.path.exists(ck):
        with open(ck, "rb") as fh:
            stack, nA, nBall, nund, volA, volB, nboxes, minmarg, und = pickle.load(fh)
        print(json.dumps(dict(resumed=ck, stack=len(stack), boxes=nboxes)), flush=True)
    else:
        stack = [((0.0, 0.5), (0.0, 1.0), (0.0, 1.0))]
        nA = nBall = nund = 0; volA = volB = 0.0; nboxes = 0; minmarg = None; und = []
    tlim = float(os.environ.get("P2_TLIM", "540"))
    while stack:
        if time.time() - t0 > tlim:
            with open(ck, "wb") as fh:
                pickle.dump((stack, nA, nBall, nund, volA, volB, nboxes, minmarg, und), fh)
            print(json.dumps(dict(part="A", checkpoint=ck, stack=len(stack), boxes=nboxes, volA=volA / 0.5,
                                  volB=volB / 0.5, sec=round(time.time() - t0, 1))), flush=True)
            sys.exit(0)
        box = stack.pop(); nboxes += 1
        tc = [(lo + hi) / 2 for lo, hi in box]
        qc = [sum(tc[i] * BSf[i][c] for i in range(3)) for c in range(3)]
        vol = (box[0][1] - box[0][0]) * (box[1][1] - box[1][0]) * (box[2][1] - box[2][0])
        # region B containment: all 8 vertices within rB of one dual point (convexity of the parallelepiped)
        d2c = [sum((XAf[k][c] - qc[c]) ** 2 for c in range(3)) for k in range(len(XA))]
        k0 = min(range(len(XA)), key=lambda k: d2c[k])
        if d2c[k0] < rB ** 2:
            inside = True
            for vtx in itertools.product(*box):
                qv = P.vec([arb(x) for x in vtx], BS)
                y = [qv[c] - XA[k0][0][c] for c in range(3)]
                if not (dot(y, y) < rB2):
                    inside = False; break
            if inside:
                nBall += 1; volB += vol; continue
        Q = P.vec([iv(lo, hi) for lo, hi in box], BS)
        # subset of F (dropping PSD terms is allowed): greedy by weight, keep only directions with |y_hat x s_hat| > 0.3
        cand = sorted((k for k in range(len(XA)) if d2c[k] < 1.45), key=lambda k: d2c[k])
        sel = []; dirs = []
        for k in cand:
            y = [XAf[k][c] - qc[c] for c in range(3)]; ny = math.sqrt(sum(v * v for v in y))
            if ny < 1e-12:
                continue
            yh = [v / ny for v in y]
            if all(math.sqrt(sum(v * v for v in (yh[1] * s_[2] - yh[2] * s_[1], yh[2] * s_[0] - yh[0] * s_[2],
                                                 yh[0] * s_[1] - yh[1] * s_[0]))) > 0.3 for s_ in dirs):
                sel.append(k); dirs.append(yh)
        F = [XA[k][0] for k in sel]
        ok = False
        if len(F) >= 3:
            ok, marg = T.regionA(Q, F, T.eps_box(Q, eps0))
        if ok:
            nA += 1; volA += vol
            minmarg = marg if minmarg is None else min(minmarg, marg)
            continue
        widths = [hi - lo for lo, hi in box]
        d = max(range(3), key=lambda k: widths[k])
        if widths[d] < 2.0 ** -14:
            nund += 1; und.append(box)
            if nund > 20:
                ok_all = False; break
            continue
        lo, hi = box[d]; mid = (lo + hi) / 2
        for part in ((lo, mid), (mid, hi)):
            nbx = list(box); nbx[d] = part; stack.append(tuple(nbx))
    certA = (nund == 0 and not stack)
    ok_all &= certA
    print(json.dumps(dict(part="A", eps_global=eps.str(6), eps0=eps0.str(6), boxes=nboxes, certified_boxes_A=nA,
                          boxes_in_rB_balls=nBall, undecided=nund, volume_fraction_A=volA / 0.5,
                          volume_fraction_B=volB / 0.5, covered=(volA + volB) / 0.5, min_log10_margin_A=minmarg,
                          undecided_examples=und[:3], certified=certA, sec=round(time.time() - t0, 1))), flush=True)


print(json.dumps(dict(verdict="CERTIFIED: D(q) > 0 for every q not in L*" if (ok_all and parts == "BA")
                      else ("parts certified: " + parts if ok_all else "NOT CERTIFIED"), sec=round(time.time() - t0, 1))), flush=True)
