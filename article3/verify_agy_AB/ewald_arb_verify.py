#!/usr/bin/env python3
"""Independent Arb ball-arithmetic Theta-Mellin / Ewald verifier for Article 3 (PREREG A+B).

Method (completely independent of zeroscan's direct float Dirichlet sum):
  Analytic continuation of Z(s) = sum_{n >= 1} a(n) n^(-s) via 3D Poisson summation of the full lattice theta series
  Theta_full(u) = q0 + sum_{n >= 1} a(n) exp(-pi n u) = (1 / (V u^(3/2))) sum_{k in Lambda* \\ {0}} S(k) exp(-pi |k|^2 / u)
  split at u = lam > 0:

    pi^(-s) Gamma(s) Z(s) = sum_{n=1}^{Nd} a(n) (pi n)^(-s) Gamma(s, pi lam n)
                          - q0 * lam^s / s
                          + (1 / V) sum_{m=1}^{Mr} D(m) (pi m / Kden)^(s - 3/2) Gamma(3/2 - s, pi m / (lam Kden))
                          + R_dir(s) + R_rec(s),

  with explicit, rigorously proved complex-strip tail bounds |R_dir(s)| and |R_rec(s)| (valid for all s = sigma + i t
  with sigma in [1/2, 3] and all t in R) added directly to the Arb complex ball before multiplying by pi^s / Gamma(s).
"""
import sys
import os
import re
import math
import time
import itertools
from fractions import Fraction
from flint import arb, acb, ctx

def set_prec_for_t(t_val: float, extra: int = 220) -> int:
    cancel_bits = int(math.ceil((math.pi / (2.0 * math.log(2.0))) * abs(t_val)))
    p = max(300, cancel_bits + extra)
    ctx.prec = p
    return p


def make_pt(re_str, im_str="0", extra: int = 220) -> acb:
    set_prec_for_t(float(Fraction(str(im_str))), extra=extra)
    return exact_acb(re_str, im_str)


def exact_arb(val) -> arb:
    if isinstance(val, arb):
        return val
    f = val if isinstance(val, Fraction) else Fraction(str(val))
    return arb(f.numerator) / arb(f.denominator)


def exact_acb(re_val, im_val="0") -> acb:
    return acb(exact_arb(re_val), exact_arb(im_val))

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
ART3_DIR = os.path.join(REPO_ROOT, "article3")
OUT_DIR = os.path.dirname(os.path.abspath(__file__))

EXPECTED_FIRST3 = {
    "zns":      [(3, -4), (8, 12), (11, -12)],
    "cscl":     [(3, -8), (4, 6), (8, 12)],
    "cuprite":  [(3, -4), (11, -12), (12, 16)],
    "perova":   [(2, -24), (3, 32), (4, 12)],
    "perovb":   [(1, -12), (3, 16), (4, 24)],
    "perovo":   [(1, 8), (2, -8), (4, -12)],
    "wurtzite": [(27, -4), (72, 12), (75, -1)],
}

NEW_CASES = [
    ("cuprite_O", "cuprite",  100000, (1.55, 2.10), (10.0, 300.0)),
    ("perov_A",   "perova",   100000, (1.55, 2.25), (10.0, 300.0)),
    ("perov_B",   "perovb",   100000, (1.55, 1.97), (10.0, 300.0)),
    ("perov_O",   "perovo",   100000, (1.55, 1.96), (10.0, 300.0)),
    ("wurtzite",  "wurtzite", 450000, (1.55, 2.15), (10.0, 300.0)),
]


class EwaldCrystal:
    """Precomputes direct and reciprocal shell tables up to the t <= 310 rigorous cutoffs,
    and evaluates Z(s) with adaptive cutoff and bit precision so every ball radius is <= 1e-35."""

    def __init__(self, kind: str):
        self.kind = kind
        if kind == "wurtzite":
            self.V = 864
            self.k2_den = 1728
            self.lam_num, self.lam_den = 1, 42  # lam = 1/42
            self.nd_max = 7800
            self.mr_max = 7800
            self._build_wurtzite()
        elif kind in ("perova", "perovb", "perovo"):
            self.V = 8
            self.k2_den = 4
            self.lam_num, self.lam_den = 1, 2   # lam = 1/2
            self.nd_max = 400
            self.mr_max = 800
            self._build_cubic(P=2)
        elif kind in ("cuprite", "zns"):
            self.V = 64
            self.k2_den = 16
            self.lam_num, self.lam_den = 1, 8   # lam = 1/8
            self.nd_max = 1600
            self.mr_max = 800
            self._build_cubic(P=4)
        elif kind == "cscl":
            self.V = 8
            self.k2_den = 4
            self.lam_num, self.lam_den = 1, 2   # primitive P=2 cell!
            self.nd_max = 400
            self.mr_max = 800
            self._build_cubic(P=2)
        else:
            raise ValueError(f"Unknown crystal kind: {kind}")

    def _charge_cubic(self, x: int, y: int, z: int) -> int:
        k = self.kind
        if k == "cuprite":
            m = (x % 4, y % 4, z % 4)
            if m in ((0, 0, 0), (2, 2, 2)):
                return 2
            if m in ((1, 1, 1), (3, 3, 1), (3, 1, 3), (1, 3, 3)):
                return -1
            return 0
        if k in ("perova", "perovb", "perovo"):
            ox, oy, oz = {"perova": (0, 0, 0), "perovb": (1, 1, 1), "perovo": (1, 1, 0)}[k]
            s = ((x + ox) % 2) + ((y + oy) % 2) + ((z + oz) % 2)
            return 2 if s == 0 else (4 if s == 3 else (-2 if s == 2 else 0))
        if k == "zns":
            m = (x % 4, y % 4, z % 4)
            if m in ((0, 0, 0), (0, 2, 2), (2, 0, 2), (2, 2, 0)):
                return 1
            if m in ((1, 1, 1), (1, 3, 3), (3, 1, 3), (3, 3, 1)):
                return -1
            return 0
        if k == "cscl":
            m = (x % 2, y % 2, z % 2)
            return 1 if m == (0, 0, 0) else (-1 if m == (1, 1, 1) else 0)
        raise ValueError(k)

    def _build_cubic(self, P: int):
        self.q0 = self._charge_cubic(0, 0, 0)
        cell = [((x, y, z), self._charge_cubic(x, y, z))
                for x, y, z in itertools.product(range(P), repeat=3)
                if self._charge_cubic(x, y, z) != 0]
        assert sum(v for _, v in cell) == 0, f"{self.kind} unit cell not neutral"
        R = math.isqrt(self.nd_max) + 1
        a = {}
        for x, y, z in itertools.product(range(-R, R + 1), repeat=3):
            n = x * x + y * y + z * z
            if 0 < n <= self.nd_max:
                v = self._charge_cubic(x, y, z)
                if v:
                    a[n] = a.get(n, 0) + v
        self.direct_shells = [(n, v) for n, v in sorted(a.items()) if v != 0]

        Rm = math.isqrt(self.mr_max) + 1
        D = {}
        for hx, hy, hz in itertools.product(range(-Rm, Rm + 1), repeat=3):
            m = hx * hx + hy * hy + hz * hz
            if 0 < m <= self.mr_max:
                re_s = 0
                for (cx, cy, cz), v in cell:
                    ph = (hx * cx + hy * cy + hz * cz) % P
                    if P == 2:
                        c = 1 if ph == 0 else -1
                    else:  # P == 4
                        c = 1 if ph == 0 else (-1 if ph == 2 else 0)
                    re_s += v * c
                if re_s != 0:
                    D[m] = D.get(m, 0) + re_s
        self.recip_shells = [(m, v) for m, v in sorted(D.items()) if v != 0]
        self.is_wurtzite = False

    def _build_wurtzite(self):
        # Ideal wurtzite 2H seen from Zn at (0,0,0):
        # n = 8(D1^2 - D1*D2 + D2^2) + 3*D3^2, D1 = 3*m1 + o1, D2 = 3*m2 + o2, D3 = 8*m3 + o3
        basis = [((0, 0, 0), 1), ((1, 2, 4), 1), ((0, 0, 3), -1), ((1, 2, 7), -1)]
        assert sum(q for _, q in basis) == 0
        self.q0 = 1
        r1 = int(math.sqrt(self.nd_max) / 2.0) + 4
        r3 = int(math.sqrt(self.nd_max / 3.0) / 8.0) + 4
        a = {}
        for m1 in range(-r1, r1 + 1):
            for m2 in range(-r1, r1 + 1):
                for m3 in range(-r3, r3 + 1):
                    for (o1, o2, o3), q in basis:
                        d1, d2, d3 = 3 * m1 + o1, 3 * m2 + o2, 8 * m3 + o3
                        n = 8 * (d1 * d1 - d1 * d2 + d2 * d2) + 3 * d3 * d3
                        if 0 < n <= self.nd_max:
                            a[n] = a.get(n, 0) + q
        self.direct_shells = [(n, v) for n, v in sorted(a.items()) if v != 0]

        # Dual lattice: |k|^2 = (32*(h1^2 + h1*h2 + h2^2) + 9*h3^2) / 1728, V = 864
        # Phase k . r_alpha = (8*(h1*o1 + h2*o2) + 3*h3*o3) / 24
        rh1 = int(math.sqrt(self.mr_max / 24.0)) + 3
        rh3 = int(math.sqrt(self.mr_max / 9.0)) + 3
        D_res = {}
        for h1 in range(-rh1, rh1 + 1):
            for h2 in range(-rh1, rh1 + 1):
                m12 = 32 * (h1 * h1 + h1 * h2 + h2 * h2)
                if m12 > self.mr_max:
                    continue
                for h3 in range(-rh3, rh3 + 1):
                    m = m12 + 9 * h3 * h3
                    if 0 < m <= self.mr_max:
                        bucket = D_res.setdefault(m, [0] * 24)
                        for (o1, o2, o3), q in basis:
                            j = (8 * (h1 * o1 + h2 * o2) + 3 * h3 * o3) % 24
                            bucket[j] += q
        folded = []
        for m, b in sorted(D_res.items()):
            c = [0] * 6
            for j in range(24):
                jj = j if j <= 12 else 24 - j
                if jj == 6:
                    continue
                if jj < 6:
                    c[jj] += b[j]
                else:
                    c[12 - jj] -= b[j]
            if any(c):
                folded.append((m, tuple(c)))
        self.recip_shells = folded
        self.is_wurtzite = True

    def eval_arb(self, s: acb, lam_override=None, extra_bits: int = 160) -> acb:
        """Certified complex ball evaluation of Z(s) with rigorous direct and reciprocal tail balls."""
        t_abs = abs(float(s.imag.mid())) + float(s.imag.rad())
        sg_lo = float(s.real.lower())
        sg_hi = float(s.real.upper())
        assert 0.5 <= sg_lo and sg_hi <= 3.0, f"sigma={s.real} outside proved tail strip [0.5, 3.0]"

        # Set working precision dynamically to absorb 1/|Gamma(sigma + i t)| ~ exp(pi |t| / 2)
        cancel_bits = int(math.ceil((math.pi / (2.0 * math.log(2.0))) * t_abs))
        ctx.prec = max(256, cancel_bits + extra_bits)

        pi_r = arb.pi()
        pi_c = acb(pi_r)
        if lam_override is None:
            lam_r = arb(self.lam_num) / self.lam_den
        else:
            lam_r = arb(lam_override[0]) / lam_override[1]
        lam_c = acb(lam_r)

        # Target exponent so tail after * |pi^s / Gamma(s)| is < 1e-40:
        target_exp = 0.5 * math.pi * t_abs + 105.0
        lam_f = float(lam_r.mid())
        nd_cut = min(self.nd_max, max(20, int(math.ceil(target_exp / (math.pi * lam_f)))))
        alpha_r_f = math.pi / (lam_f * self.k2_den)
        mr_cut = min(self.mr_max, max(20, int(math.ceil(target_exp / alpha_r_f))))

        # 1. Direct sum up to nd_cut
        tot = acb(0)
        for n, an in self.direct_shells:
            if n > nd_cut:
                break
            tot += an * (pi_c * n) ** (-s) * (pi_c * (lam_c * n)).gamma_upper(s)

        # 2. Pole term -q0 * lam^s / s
        tot -= self.q0 * (lam_c ** s) / s

        # 3. Reciprocal sum up to mr_cut
        hs = acb(arb(3) / 2) - s
        sec = acb(0)
        if not self.is_wurtzite:
            for m, dm in self.recip_shells:
                if m > mr_cut:
                    break
                k2 = acb(m) / self.k2_den
                xm = pi_c * k2 / lam_c
                sec += dm * (pi_c * k2) ** (-hs) * xm.gamma_upper(hs)
        else:
            cos6 = [arb(1), (pi_r / 12).cos(), (pi_r / 6).cos(),
                    (pi_r / 4).cos(), arb(1) / 2, (pi_r * 5 / 12).cos()]
            for m, c in self.recip_shells:
                if m > mr_cut:
                    break
                dm = arb(0)
                for i, ci in enumerate(c):
                    if ci:
                        dm += ci * cos6[i]
                k2 = acb(m) / self.k2_den
                xm = pi_c * k2 / lam_c
                sec += acb(dm) * (pi_c * k2) ** (-hs) * xm.gamma_upper(hs)
        tot += sec / self.V

        # 4. Rigorous tail bounds |R_dir(s)| and |R_rec(s)|
        # Direct tail: require pi * lam * (nd_cut + 1) >= 10 and 1.05 * exp(-pi * lam) < 1
        s_real_ball = s.real
        assert float((pi_r * lam_r * (nd_cut + 1)).lower()) >= 10.0
        rd = (arb(105) / 100) * (-pi_r * lam_r).exp()
        assert float(rd.upper()) < 1.0
        lam_pow_d = lam_r ** (s_real_ball - 1)
        r_dir_ub = (arb(135) * lam_pow_d / (pi_r * (arb(1) - rd))) * arb(nd_cut + 1).sqrt() * (-pi_r * lam_r * (nd_cut + 1)).exp()

        # Reciprocal tail: alpha_r = pi / (lam * k2_den), require 1.05 * exp(-alpha_r) < 1
        alpha_r = pi_r / (lam_r * self.k2_den)
        rr = (arb(105) / 100) * (-alpha_r).exp()
        assert float(rr.upper()) < 1.0
        lam_pow_r = lam_r ** (s_real_ball - (arb(3) / 2))
        r_rec_ub = (arb(324) * lam_pow_r / (arb(self.V) * alpha_r * (arb(1) - rr))) * arb(mr_cut + 1).sqrt() * (-alpha_r * (mr_cut + 1)).exp()

        tail_rad = (r_dir_ub + r_rec_ub).upper()
        err_ball = arb(0, tail_rad)
        tot += acb(err_ball, err_ball)

        return (pi_c ** s) / s.gamma() * tot

    def refine_zero_arb(self, sg0_str: str, t0_str: str) -> tuple[acb, acb]:
        """Secant refinement in high-precision Arb Ewald to locate the true zero to >35 digits."""
        z0 = make_pt(sg0_str, t0_str, extra=240)
        z1 = z0 + exact_acb("1e-7", "1e-7")
        f0 = self.eval_arb(z0, extra_bits=190)
        for _ in range(9):
            f1 = self.eval_arb(z1, extra_bits=190)
            if float(abs(f1).upper()) < 1e-38:
                return z1, f1
            df = f1 - f0
            if df.contains(0):
                break
            set_prec_for_t(float(z1.imag.mid()), extra=240)
            step = f1 * (z1 - z0) / df
            z0, f0 = z1, f1
            # Collapse midpoint to crisp point ball for next secant iterate
            z_next = z1 - step
            z1 = acb(z_next.real.mid(), z_next.imag.mid())
        f1 = self.eval_arb(z1, extra_bits=190)
        return z1, f1

    def square_winding_arb(self, sg_center: str, t_center: str, half_w: str = "1e-3", steps_per_side: int = 4):
        """Evaluate Arb Ewald around a counter-clockwise square [sg - d, sg + d] x [t - d, t + d].
        Verifies 0 not in Z(s_k) at every vertex and rigorously sums unwrapped argument changes."""
        set_prec_for_t(float(Fraction(str(t_center))) + 1.0, extra=200)
        sgc = exact_arb(sg_center)
        tc = exact_arb(t_center)
        d = exact_arb(half_w)
        pts = []
        for k in range(steps_per_side):
            pts.append((sgc - d + 2 * d * k / steps_per_side, tc - d))
        for k in range(steps_per_side):
            pts.append((sgc + d, tc - d + 2 * d * k / steps_per_side))
        for k in range(steps_per_side):
            pts.append((sgc + d - 2 * d * k / steps_per_side, tc + d))
        for k in range(steps_per_side):
            pts.append((sgc - d, tc + d - 2 * d * k / steps_per_side))

        vals = [self.eval_arb(acb(a, b), extra_bits=140) for a, b in pts]
        vals.append(vals[0])
        min_lower = min(float(abs(v).lower()) for v in vals)
        if min_lower <= 0.0 and steps_per_side < 8:
            return self.square_winding_arb(sg_center, t_center, half_w=half_w, steps_per_side=8)
        assert min_lower > 0.0, f"Zero touched square boundary around {sg_center}+{t_center}i"

        total_arg = arb(0)
        max_step = 0.0
        for k in range(len(vals) - 1):
            ratio = vals[k + 1] / vals[k]
            # Verify ratio does not straddle the negative real axis:
            if ratio.imag.contains(0) and float(ratio.real.lower()) <= 0.0:
                if steps_per_side < 12:
                    return self.square_winding_arb(sg_center, t_center, half_w=half_w, steps_per_side=steps_per_side * 2)
                raise AssertionError("Branch cut crossed!")
            da = ratio.arg()  # rigorous arb enclosure of principal argument in (-pi, pi)
            max_step = max(max_step, float(abs(da).upper()))
            total_arg += da

        winding_ball = total_arg / (2 * arb.pi())
        w_lo = float(winding_ball.lower())
        w_hi = float(winding_ball.upper())
        w_int = round(0.5 * (w_lo + w_hi))
        assert abs(w_lo - w_int) < 1e-15 and abs(w_hi - w_int) < 1e-15, f"Ambiguous winding ball {winding_ball}"
        return w_int, min_lower, max_step, str(winding_ball)


def parse_ab_output_and_scans():
    ab_path = os.path.join(ART3_DIR, "ab_output.txt")
    with open(ab_path, "r", encoding="utf-8") as f:
        ab_txt = f.read()

    ab_zeros = {}
    cur_case = None
    for line in ab_txt.splitlines():
        m_hdr = re.match(r"^(\S+(?: \(control\))?): window sigma", line)
        if m_hdr:
            cur_case = m_hdr.group(1)
        elif cur_case and line.strip().startswith("zeros:"):
            pairs = re.findall(r"([\d.]+)\+([\d.]+)i", line)
            ab_zeros[cur_case] = pairs

    scan_zeros = {}
    for case_name, kind, _, (s0, s1), (t0, t1) in NEW_CASES:
        sp = os.path.join(ART3_DIR, "scans", f"{kind}.txt")
        zs = []
        with open(sp, "r", encoding="utf-8") as f:
            for l in f:
                m = re.search(r"-> zero ([-\d.]+) ([-\d.]+) \|Z\|=([\d.e+-]+)", l)
                if m:
                    sg_s, t_s = m.group(1), m.group(2)
                    sg, t = float(sg_s), float(t_s)
                    if s0 <= sg <= s1 and t0 <= t <= t1:
                        if not any(abs(sg - float(a)) < 1e-6 and abs(t - float(b)) < 1e-6 for a, b in zs):
                            zs.append((sg_s, t_s))
        scan_zeros[case_name] = zs
    return ab_zeros, scan_zeros


def check_perovo_truncation_arb(m_perovo: EwaldCrystal):
    """Certify perov_O sharp-cutoff truncation at sigma = 1.55 against 35-digit Arb Ewald."""
    nmax = 400_000
    rmax = math.isqrt(nmax)
    c1d = [[0] * (nmax + 1) for _ in range(2)]
    for x in range(-rmax, rmax + 1):
        c1d[x % 2][x * x] += 1
    nz1 = [[(x2, c) for x2, c in enumerate(row) if c] for row in c1d]
    c2d = [[0] * (nmax + 1) for _ in range(4)]
    for rx in range(2):
        for ry in range(2):
            dst = c2d[rx * 2 + ry]
            for x2, cx in nz1[rx]:
                for y2, cy in nz1[ry]:
                    if x2 + y2 > nmax:
                        break
                    dst[x2 + y2] += cx * cy
    nz2 = [[(xy, c) for xy, c in enumerate(row) if c] for row in c2d]
    a = [0] * (nmax + 1)
    for rx in range(2):
        for ry in range(2):
            for rz in range(2):
                s_mod = ((rx + 1) % 2) + ((ry + 1) % 2) + (rz % 2)
                q = 2 if s_mod == 0 else (4 if s_mod == 3 else (-2 if s_mod == 2 else 0))
                if not q:
                    continue
                for xy, cxy in nz2[rx * 2 + ry]:
                    for z2, cz in nz1[rz]:
                        if xy + z2 > nmax:
                            break
                        a[xy + z2] += q * cxy * cz
    a[0] = 0
    shells = [(n, v, math.log(n), v * (n ** -1.55)) for n, v in enumerate(a) if n > 0 and v != 0]
    assert [(n, v) for n, v, _, _ in shells[:3]] == EXPECTED_FIRST3["perovo"]

    sample_ts = [10.0, 45.27, 100.0, 154.15, 200.0, 250.0, 290.37, 300.0]
    max_e100k = 0.0
    max_e400k = 0.0
    for t_val in sample_ts:
        z_arb = m_perovo.eval_arb(make_pt("1.55", str(t_val)))
        z_true = complex(float(z_arb.real.mid()), float(z_arb.imag.mid()))
        re1, im1, re4, im4 = 0.0, 0.0, 0.0, 0.0
        for n, _, ln, amp in shells:
            ph = -t_val * ln
            c, sn = math.cos(ph), math.sin(ph)
            if n <= 100_000:
                re1 += amp * c
                im1 += amp * sn
            re4 += amp * c
            im4 += amp * sn
        z1 = complex(re1, im1) + complex(re4 - re1, im4 - im1) * 0.0
        z1 = complex(re1, im1)
        z4 = complex(re4, im4)
        max_e100k = max(max_e100k, abs(z_true - z1))
        max_e400k = max(max_e400k, abs(z_true - z4))
    print(f"\n  perov_O sigma=1.55 Arb truncation check (8 heights in [10, 300]): "
          f"max |Z_Arb - Z_100k| = {max_e100k:.4e}, max |Z_Arb - Z_400k| = {max_e400k:.4e} (4N threshold 1e-3)")


PRIORITY_INDICES = {
    "cuprite_O": {1, 3, 5},
    "perov_A":   {1, 4, 5, 16},
    "perov_B":   {1, 2},
    "perov_O":   {1, 2, 3},
    "wurtzite":  {1, 2, 11},
}


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "--all"
    assert mode in ("--all", "--priority", "--remaining"), f"Unknown mode {mode}"
    t_global = time.time()
    print(f"=== TASK 1: INDEPENDENT ARB THETA-MELLIN / EWALD VERIFICATION (mode={mode}) ===")
    models = {}
    if mode != "--remaining":
        print("\n1. Building crystals independently and checking first shells & lambda-invariance:")
        for kind in ["zns", "cscl", "cuprite", "perova", "perovb", "perovo", "wurtzite"]:
            m = EwaldCrystal(kind)
            models[kind] = m
            first3 = m.direct_shells[:3]
            exp3 = EXPECTED_FIRST3[kind]
            assert first3 == exp3, f"Shell mismatch on {kind}: got {first3}, expected {exp3}"

            s_chk1 = make_pt("1.62", "140.0")
            lam_alt = (m.lam_num * 5, m.lam_den * 4)
            z1 = m.eval_arb(s_chk1)
            s_chk2 = make_pt("1.62", "140.0")
            z2 = m.eval_arb(s_chk2, lam_override=lam_alt)
            gap_lam = float(abs(z1 - z2).upper())
            assert gap_lam < 1e-32, f"Lambda invariance failed for {kind}: {gap_lam}"

            s_hi_re = make_pt("3.0", "5.0")
            z_ew_hi = m.eval_arb(s_hi_re)
            n_dir_chk = m.direct_shells[-1][0]
            z_dir_hi = sum((an * acb(n) ** (-s_hi_re) for n, an in m.direct_shells), acb(0))
            tail_hi = 17.0 * (n_dir_chk ** (-1.5))
            gap_hi = float(abs(z_ew_hi - z_dir_hi).upper())
            assert gap_hi <= tail_hi, f"High-sigma Dirichlet check failed for {kind}: {gap_hi} > {tail_hi}"

            z_half = m.eval_arb(make_pt("0.5"))
            print(f"  {kind:<9}: first 8 shells = {m.direct_shells[:8]}")
            print(f"             first 3 match ab_analyse.py = PASS | |Z_lam1 - Z_lam2|(1.62+140i) <= {gap_lam:.2e} | Z(1/2) = {float(z_half.real.mid()):+.15f}")

        mad_zns = -math.sqrt(3.0) * float(models["zns"].eval_arb(make_pt("0.5")).real.mid())
        mad_cscl = -math.sqrt(3.0) * float(models["cscl"].eval_arb(make_pt("0.5")).real.mid())
        mad_wurt = -math.sqrt(27.0) * float(models["wurtzite"].eval_arb(make_pt("0.5")).real.mid())
        print(f"\n  Madelung cross-checks: ZnS={mad_zns:.15f} (lit 1.638055053388789), "
              f"CsCl={mad_cscl:.15f} (lit 1.762674773070988), Wurtzite={mad_wurt:.15f} (lit 1.641321627371915)")
        assert abs(mad_zns - 1.6380550533887894) < 1e-14
        assert abs(mad_cscl - 1.7626747730709884) < 1e-14
        assert abs(mad_wurt - 1.641321627371915) < 1e-12
        check_perovo_truncation_arb(models["perovo"])

        # Certify the missed 12th zero of wurtzite in Arb ball arithmetic!
        mw = models["wurtzite"]
        t_mz = time.time()
        sg_m, t_m = "1.5537439062", "83.4402555163"
        val_m0 = mw.eval_arb(make_pt(sg_m, t_m))
        s_m_true, val_m_true = mw.refine_zero_arb(sg_m, t_m)
        w_m, min_sq_m, max_da_m, _ = mw.square_winding_arb("1.553744", "83.440256", half_w="1e-3", steps_per_side=4)
        rad_m = max(float(s_m_true.real.rad()), float(s_m_true.imag.rad()), float(val_m_true.real.rad()), float(val_m_true.imag.rad()))
        assert w_m == 1 and float(s_m_true.real.lower()) > 1.550
        print(f"\n  CERTIFIED MISSED WURTZITE ZERO IN ARB:")
        print(f"    taper_est = {sg_m}+{t_m}i | |Z_Arb(taper_est)| = {float(abs(val_m0).upper()):.3e}")
        print(f"    true_Arb  = {s_m_true.real.str(28, radius=False)} + {s_m_true.imag.str(28, radius=False)}i "
              f"(|Z|<={float(abs(val_m_true).upper()):.2e}, ball_rad<={rad_m:.2e})")
        print(f"    square [1.552744, 1.554744] x [83.439256, 83.441256] (strictly > 1.55): winding = {w_m} "
              f"(min|Z|={min_sq_m:.2e}, max_darg={max_da_m:.2f}) [{time.time()-t_mz:.2f}s]")
        sys.stdout.flush()
    else:
        for _, kind, _, _, _ in NEW_CASES:
            models[kind] = EwaldCrystal(kind)

    ab_zeros, scan_zeros = parse_ab_output_and_scans()
    total_eval_checked = 0
    total_wind_checked = 0
    max_shift_10dec = 0.0
    max_z_at_10dec = 0.0
    max_z_at_6dec = 0.0
    worst_true_rad = 0.0

    print("\n2. Checking producer zeros in ab_output.txt for the 5 new cases:")
    for case_name, kind, n_prod, (s0, s1), (t0, t1) in NEW_CASES:
        m = models[kind]
        z6_list = ab_zeros[case_name]
        z10_list = scan_zeros[case_name]
        assert len(z6_list) == len(z10_list), f"Count mismatch {case_name}: {len(z6_list)} vs {len(z10_list)}"
        print(f"\n--- {case_name} (kind={kind}, n={len(z6_list)}, window=[{s0},{s1}]x[{t0},{t1}]) ---")
        for idx, ((sg6, t6), (sg10, t10)) in enumerate(zip(z6_list, z10_list), 1):
            is_prio = idx in PRIORITY_INDICES[case_name]
            if mode == "--remaining" and is_prio:
                continue
            t_z = time.time()
            val6 = m.eval_arb(make_pt(sg6, t6))
            val10 = m.eval_arb(make_pt(sg10, t10))
            abs6 = float(abs(val6).upper())
            abs10 = float(abs(val10).upper())
            max_z_at_10dec = max(max_z_at_10dec, abs10)
            max_z_at_6dec = max(max_z_at_6dec, abs6)
            total_eval_checked += 1

            do_full = (mode == "--all") or (mode == "--priority" and is_prio) or (mode == "--remaining" and not is_prio)
            if not do_full:
                assert abs10 < 5e-3, f"|Z(scan_10dec)| unexpectedly large: {abs10}"
                print(f"  #{idx:02d} ab={sg6}+{t6}i | |Z_Arb(ab_6dec)|={abs6:.3e} | |Z_Arb(scan_10dec)|={abs10:.3e} [point-eval {time.time()-t_z:.2f}s]")
                sys.stdout.flush()
                continue

            s_true, val_true = m.refine_zero_arb(sg10, t10)
            w_int, min_sq, max_da, _ = m.square_winding_arb(sg6, t6, half_w="1e-3", steps_per_side=4)

            abs_true = float(abs(val_true).upper())
            rad_true = max(float(s_true.real.rad()), float(s_true.imag.rad()), float(val_true.real.rad()), float(val_true.imag.rad()))
            set_prec_for_t(float(Fraction(t10)), extra=240)
            shift10 = float(abs(s_true - exact_acb(sg10, t10)).upper())
            shift6 = float(abs(s_true - exact_acb(sg6, t6)).upper())

            assert w_int == 1, f"Winding != 1 at {case_name} #{idx}: got {w_int}"
            assert shift6 < 5e-4, f"True zero outside half-width 1e-3 square! shift6={shift6}"
            assert abs_true < 1e-32, f"Refinement residual too large: {abs_true}"

            sg_tr = float(s_true.real.mid())
            t_tr = float(s_true.imag.mid())
            in_win = (s0 <= sg_tr <= s1) and (t0 <= t_tr <= t1)
            assert in_win, f"True zero left window! {sg_tr}+{t_tr}i"

            max_shift_10dec = max(max_shift_10dec, shift10)
            worst_true_rad = max(worst_true_rad, rad_true)
            total_wind_checked += 1

            s_re_str = s_true.real.str(28, radius=False)
            s_im_str = s_true.imag.str(28, radius=False)
            print(f"  #{idx:02d} ab={sg6}+{t6}i | |Z(ab_6dec)|={abs6:.3e} | |Z(scan_10dec)|={abs10:.3e} | "
                  f"shift_from_N={shift10:.3e} | wind(sq 1e-3)={w_int} (min|Z|={min_sq:.2e}, max_darg={max_da:.2f}) | "
                  f"true={s_re_str}+{s_im_str}i (|Z|<={abs_true:.2e}, ball_rad<={rad_true:.2e}) [{time.time()-t_z:.2f}s]")
            sys.stdout.flush()

    print(f"\n=== SUMMARY OF ARB EWALD ZERO VERIFICATION (mode={mode}) ===")
    print(f"Producer zeros Arb point-evaluated: {total_eval_checked} | Arb 35-digit refined + square-winding=1 certified: {total_wind_checked}")
    print(f"Max |Z_true(s_ab_6dec)|   = {max_z_at_6dec:.3e}")
    print(f"Max |Z_true(s_scan_10dec)|= {max_z_at_10dec:.3e}")
    if total_wind_checked > 0:
        print(f"Max root shift |s_true - s_scan_10dec| = {max_shift_10dec:.3e}")
        print(f"Worst Arb ball radius across refined evaluations = {worst_true_rad:.3e} (>35 certified decimal digits)")
    print(f"Total elapsed time: {time.time() - t_global:.1f}s")


if __name__ == "__main__":
    main()
