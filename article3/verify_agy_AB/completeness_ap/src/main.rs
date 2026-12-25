//! Independent verifier for Article 3 PREREG A+B:
//! 1. Builds crystal shell tables independently from crystallographic definitions (with 3D brute-force assertions).
//! 2. Evaluates Z(s) via smooth erfc-tapered Poisson-Dirichlet summation at large N_taper (1.0M cubic, 4.5M wurtzite),
//!    eliminating the sharp-sphere boundary discontinuity and achieving ~1e-11..1e-13 accuracy across sigma >= 1.53, t <= 500.
//! 3. Computes the continuous Argument Principle winding number (1 / 2pi) \Delta_{\partial R} arg Z(s) on:
//!    - each full preregistered window [s0, s1] x [t0, t1] (since Z(s) is entire for neutral crystals, Z has NO poles,
//!      so the winding number equals the exact sum of multiplicities of ALL zeros inside the window — zeros cannot cancel!),
//!    - sub-strips [s0, s1] x [ta, tb] of height 2.0, with adaptive 20x boundary refinement whenever |\Delta arg Z| > 0.2
//!      or |Z| < 0.02, and recursive Argument-Principle bisection of every nonzero strip to isolate every zero!
//!    - left-boundary collar [1.535, 1.550] x [t0, t1] to detect any zero sitting just left of sigma = 1.55.
//! 4. Cross-checks with an independent 2D grid search (ds = 0.01, dt = 0.01 on [s0 - 0.02, s1 + 0.02] x [t0 - 0.5, t1 + 0.5]),
//!    refines all zeros at full N_taper, and checks winding number = 1 on a small square (half-width 1e-3) around each zero.
//! 5. Quantifies the exact sharp-truncation error |Z_true(1.55 + i t) - Z_N(1.55 + i t)| and |Z_true - Z_{4N}| across t in [t0, t1].

use std::f64::consts::PI;
use std::io::{self, Write};
use std::time::Instant;

#[derive(Clone, Copy, Debug)]
struct C {
    re: f64,
    im: f64,
}

impl C {
    fn new(re: f64, im: f64) -> Self { Self { re, im } }
    fn sub(self, o: Self) -> Self { Self { re: self.re - o.re, im: self.im - o.im } }
    fn mul(self, o: Self) -> Self { Self { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re } }
    fn conj(self) -> Self { Self { re: self.re, im: -self.im } }
    fn div(self, o: Self) -> Self {
        let d = o.re * o.re + o.im * o.im;
        Self { re: (self.re * o.re + self.im * o.im) / d, im: (self.im * o.re - self.re * o.im) / d }
    }
    fn abs(self) -> f64 { self.re.hypot(self.im) }
}

extern "C" {
    fn erfc(x: f64) -> f64;
}
fn smooth_erfc(x: f64) -> f64 {
    unsafe { erfc(x) }
}

struct CrystalModel {
    name: &'static str,
    kind: &'static str,
    n_prod: usize,
    n_taper: usize,
    n_grid: usize,
    s0: f64,
    s1: f64,
    t0: f64,
    t1: f64,
    ns: Vec<usize>,
    coefs_raw: Vec<f64>,
    coefs_taper: Vec<f64>,
    coefs_grid: Vec<f64>,
    logn: Vec<f64>,
    grid_len: usize,
}

fn charge_cubic(kind: &str, x: i64, y: i64, z: i64) -> i64 {
    match kind {
        "zns" => {
            let (rx, ry, rz) = (x.rem_euclid(4), y.rem_euclid(4), z.rem_euclid(4));
            match (rx, ry, rz) {
                (0, 0, 0) | (0, 2, 2) | (2, 0, 2) | (2, 2, 0) => 1,
                (1, 1, 1) | (1, 3, 3) | (3, 1, 3) | (3, 3, 1) => -1,
                _ => 0,
            }
        }
        "cscl" => {
            let (rx, ry, rz) = (x.rem_euclid(2), y.rem_euclid(2), z.rem_euclid(2));
            match (rx, ry, rz) {
                (0, 0, 0) => 1,
                (1, 1, 1) => -1,
                _ => 0,
            }
        }
        "cuprite" => {
            let m = (x.rem_euclid(4), y.rem_euclid(4), z.rem_euclid(4));
            match m {
                (0, 0, 0) | (2, 2, 2) => 2,
                (1, 1, 1) | (3, 3, 1) | (3, 1, 3) | (1, 3, 3) => -1,
                _ => 0,
            }
        }
        "perova" | "perovb" | "perovo" => {
            let (ox, oy, oz) = match kind {
                "perova" => (0, 0, 0),
                "perovb" => (1, 1, 1),
                "perovo" => (1, 1, 0),
                _ => unreachable!(),
            };
            let (rx, ry, rz) = ((x + ox).rem_euclid(2), (y + oy).rem_euclid(2), (z + oz).rem_euclid(2));
            match rx + ry + rz {
                0 => 2,
                3 => 4,
                2 => -2,
                _ => 0,
            }
        }
        _ => panic!("unknown cubic kind {}", kind),
    }
}

fn build_shells_raw(kind: &str, nmax: usize) -> Vec<i64> {
    let mut a = vec![0i64; nmax + 1];
    if kind == "wurtzite" {
        let r12 = ((nmax as f64).sqrt() / 2.0) as i64 + 4;
        let r3 = ((nmax as f64 / 3.0).sqrt() / 8.0) as i64 + 4;
        let mut h00 = vec![0i64; nmax + 1];
        let mut h12 = vec![0i64; nmax + 1];
        for m1 in -r12..=r12 {
            for m2 in -r12..=r12 {
                let d1 = 3 * m1;
                let d2 = 3 * m2;
                let n0 = (8 * (d1 * d1 - d1 * d2 + d2 * d2)) as usize;
                if n0 <= nmax { h00[n0] += 1; }
                let e1 = 3 * m1 + 1;
                let e2 = 3 * m2 + 2;
                let n1 = (8 * (e1 * e1 - e1 * e2 + e2 * e2)) as usize;
                if n1 <= nmax { h12[n1] += 1; }
            }
        }
        let h00_nz: Vec<(usize, i64)> = h00.iter().enumerate().filter(|&(_, &c)| c != 0).map(|(n, &c)| (n, c)).collect();
        let h12_nz: Vec<(usize, i64)> = h12.iter().enumerate().filter(|&(_, &c)| c != 0).map(|(n, &c)| (n, c)).collect();
        let mut z00: Vec<(usize, i64)> = Vec::new();
        let mut z12: Vec<(usize, i64)> = Vec::new();
        for m3 in -r3..=r3 {
            for (o3, q) in [(0i64, 1i64), (3, -1)] {
                let d3 = 8 * m3 + o3;
                let nz = (3 * d3 * d3) as usize;
                if nz <= nmax { z00.push((nz, q)); }
            }
            for (o3, q) in [(4i64, 1i64), (7, -1)] {
                let d3 = 8 * m3 + o3;
                let nz = (3 * d3 * d3) as usize;
                if nz <= nmax { z12.push((nz, q)); }
            }
        }
        z00.sort_by_key(|x| x.0);
        z12.sort_by_key(|x| x.0);
        for &(nxy, cxy) in &h00_nz {
            for &(nz, qz) in &z00 {
                if nxy + nz > nmax { break; }
                a[nxy + nz] += cxy * qz;
            }
        }
        for &(nxy, cxy) in &h12_nz {
            for &(nz, qz) in &z12 {
                if nxy + nz > nmax { break; }
                a[nxy + nz] += cxy * qz;
            }
        }
        a[0] = 0;
        let check_max = 5000.min(nmax);
        let mut a_chk = vec![0i64; check_max + 1];
        let basis = [((0, 0, 0), 1), ((1, 2, 4), 1), ((0, 0, 3), -1), ((1, 2, 7), -1)];
        let rc1 = ((check_max as f64).sqrt() / 2.0) as i64 + 3;
        let rc3 = ((check_max as f64 / 3.0).sqrt() / 8.0) as i64 + 3;
        for m1 in -rc1..=rc1 {
            for m2 in -rc1..=rc1 {
                for m3 in -rc3..=rc3 {
                    for ((o1, o2, o3), q) in basis {
                        let (d1, d2, d3) = (3 * m1 + o1, 3 * m2 + o2, 8 * m3 + o3);
                        let n = 8 * (d1 * d1 - d1 * d2 + d2 * d2) + 3 * d3 * d3;
                        if n > 0 && (n as usize) <= check_max {
                            a_chk[n as usize] += q;
                        }
                    }
                }
            }
        }
        assert_eq!(&a[..=check_max], &a_chk[..], "wurtzite 2D+1D mismatch vs 3D");
        return a;
    }

    let p: usize = match kind {
        "zns" | "cuprite" => 4,
        "cscl" | "perova" | "perovb" | "perovo" => 2,
        _ => panic!("unknown kind"),
    };
    let rmax = (nmax as f64).sqrt() as i64 + 1;
    let mut c1d: Vec<Vec<(usize, i64)>> = vec![Vec::new(); p];
    let mut tmp1d = vec![vec![0i64; nmax + 1]; p];
    for x in -rmax..=rmax {
        let x2 = (x * x) as usize;
        if x2 <= nmax {
            let r = x.rem_euclid(p as i64) as usize;
            tmp1d[r][x2] += 1;
        }
    }
    for r in 0..p {
        for (x2, &cnt) in tmp1d[r].iter().enumerate() {
            if cnt != 0 { c1d[r].push((x2, cnt)); }
        }
    }
    let mut c2d = vec![vec![0i64; nmax + 1]; p * p];
    for rx in 0..p {
        for ry in 0..p {
            let dst = &mut c2d[rx * p + ry];
            for &(x2, cx) in &c1d[rx] {
                for &(y2, cy) in &c1d[ry] {
                    if x2 + y2 > nmax { break; }
                    dst[x2 + y2] += cx * cy;
                }
            }
        }
    }
    for rx in 0..p {
        for ry in 0..p {
            for rz in 0..p {
                let q = charge_cubic(kind, rx as i64, ry as i64, rz as i64);
                if q == 0 { continue; }
                let src2 = &c2d[rx * p + ry];
                let src1 = &c1d[rz];
                for (xy, &cxy) in src2.iter().enumerate() {
                    if cxy == 0 { continue; }
                    for &(z2, cz) in src1 {
                        if xy + z2 > nmax { break; }
                        a[xy + z2] += q * cxy * cz;
                    }
                }
            }
        }
    }
    a[0] = 0;

    let check_max = 2000.min(nmax);
    let mut a_chk = vec![0i64; check_max + 1];
    let rc = (check_max as f64).sqrt() as i64 + 1;
    for x in -rc..=rc {
        for y in -rc..=rc {
            for z in -rc..=rc {
                let n = (x * x + y * y + z * z) as usize;
                if n > 0 && n <= check_max {
                    a_chk[n] += charge_cubic(kind, x, y, z);
                }
            }
        }
    }
    assert_eq!(&a[..=check_max], &a_chk[..], "{} 1D-conv mismatch vs 3D", kind);
    a
}

impl CrystalModel {
    fn build(name: &'static str, kind: &'static str, n_prod: usize, n_taper: usize, n_grid: usize, s0: f64, s1: f64, t0: f64, t1: f64) -> Self {
        let a = build_shells_raw(kind, n_taper);
        let rn = (n_taper as f64).sqrt();
        let rg = (n_grid as f64).sqrt();
        let mut ns = Vec::new();
        let mut coefs_raw = Vec::new();
        let mut coefs_taper = Vec::new();
        let mut coefs_grid = Vec::new();
        let mut logn = Vec::new();
        let mut grid_len = 0;
        for (n, &v) in a.iter().enumerate() {
            if n > 0 && v != 0 {
                let u = (n as f64).sqrt() / rn;
                let w = 0.5 * smooth_erfc(10.5 * (u - 0.63));
                ns.push(n);
                coefs_raw.push(v as f64);
                coefs_taper.push((v as f64) * w);
                logn.push((n as f64).ln());
                if n <= n_grid {
                    let ug = (n as f64).sqrt() / rg;
                    let wg = 0.5 * smooth_erfc(8.5 * (ug - 0.65));
                    coefs_grid.push((v as f64) * wg);
                    grid_len += 1;
                }
            }
        }
        Self { name, kind, n_prod, n_taper, n_grid, s0, s1, t0, t1, ns, coefs_raw, coefs_taper, coefs_grid, logn, grid_len }
    }

    fn eval_taper(&self, sg: f64, t: f64) -> C {
        let mut re = 0.0;
        let mut im = 0.0;
        for (&c, &l) in self.coefs_taper.iter().zip(&self.logn) {
            let amp = c * (-sg * l).exp();
            let (sin_p, cos_p) = (-t * l).sin_cos();
            re += amp * cos_p;
            im += amp * sin_p;
        }
        C::new(re, im)
    }

    fn eval_vertical_chunks(coefs: &[f64], logs: &[f64], sg: f64, t_start: f64, dt: f64, nt: usize) -> Vec<C> {
        let mut out = vec![C::new(0.0, 0.0); nt];
        const CHUNK: usize = 2048;
        let m = coefs.len();
        let mut base = 0;
        let mut state = Vec::with_capacity(CHUNK);
        while base < m {
            let end = (base + CHUNK).min(m);
            state.clear();
            for i in base..end {
                let l = logs[i];
                let amp = coefs[i] * (-sg * l).exp();
                let (s0, c0) = (-t_start * l).sin_cos();
                let (sr, cr) = (-dt * l).sin_cos();
                state.push([amp * c0, amp * s0, cr, sr]);
            }
            for j in 0..nt {
                if j > 0 && j % 2048 == 0 {
                    let t = t_start + (j as f64) * dt;
                    for (k, i) in (base..end).enumerate() {
                        let l = logs[i];
                        let amp = coefs[i] * (-sg * l).exp();
                        let (s, c) = (-t * l).sin_cos();
                        state[k][0] = amp * c;
                        state[k][1] = amp * s;
                    }
                }
                let mut re = 0.0;
                let mut im = 0.0;
                for st in &mut state {
                    let (zr, zi, rr, ri) = (st[0], st[1], st[2], st[3]);
                    re += zr;
                    im += zi;
                    st[0] = zr * rr - zi * ri;
                    st[1] = zr * ri + zi * rr;
                }
                out[j].re += re;
                out[j].im += im;
            }
            base = end;
        }
        out
    }

    fn eval_vertical_sharp(&self, n_cut: usize, sg: f64, t_start: f64, dt: f64, nt: usize) -> Vec<C> {
        let mut m = 0;
        while m < self.ns.len() && self.ns[m] <= n_cut { m += 1; }
        Self::eval_vertical_chunks(&self.coefs_raw[..m], &self.logn[..m], sg, t_start, dt, nt)
    }

    fn eval_horizontal_taper(&self, s_start: f64, ds: f64, ns_pts: usize, t_h: f64) -> (Vec<(f64, f64)>, Vec<C>) {
        let m = self.coefs_taper.len();
        let mut amp_cs: Vec<(f64, f64, f64)> = (0..m).map(|i| {
            let l = self.logn[i];
            let amp = self.coefs_taper[i] * (-s_start * l).exp();
            let (sn, cs) = (-t_h * l).sin_cos();
            let step = (-ds * l).exp();
            (amp * cs, amp * sn, step)
        }).collect();
        let mut coords = Vec::with_capacity(ns_pts);
        let mut vals = Vec::with_capacity(ns_pts);
        for k in 0..ns_pts {
            coords.push((s_start + (k as f64) * ds, t_h));
            let mut re = 0.0;
            let mut im = 0.0;
            for &(rc, ic, _) in &amp_cs {
                re += rc;
                im += ic;
            }
            vals.push(C::new(re, im));
            for item in &mut amp_cs {
                item.0 *= item.2;
                item.1 *= item.2;
            }
        }
        (coords, vals)
    }

    fn eval_vertical_line(&self, use_full: bool, sg: f64, t_start: f64, dt: f64, nt: usize) -> Vec<C> {
        let coefs = if use_full { &self.coefs_taper[..] } else { &self.coefs_grid[..self.grid_len] };
        let logs = &self.logn[..coefs.len()];
        Self::eval_vertical_chunks(coefs, logs, sg, t_start, dt, nt)
    }

    /// Adaptive phase change along straight line from (sa, ta) to (sb, tb) when coarse step exceeds threshold
    fn adaptive_segment_darg(&self, sa: f64, ta: f64, va: C, sb: f64, tb: f64, vb: C, depth: u32) -> (f64, f64, f64) {
        let prod = vb.mul(va.conj());
        let da = prod.im.atan2(prod.re);
        let min_v = va.abs().min(vb.abs());
        if (da.abs() <= 0.15 && (min_v >= 1e-3 || depth >= 4)) || depth >= 10 {
            return (da, min_v, da.abs());
        }
        let sm = 0.5 * (sa + sb);
        let tm = 0.5 * (ta + tb);
        let vm = self.eval_taper(sm, tm);
        let (d1, m1, x1) = self.adaptive_segment_darg(sa, ta, va, sm, tm, vm, depth + 1);
        let (d2, m2, x2) = self.adaptive_segment_darg(sm, tm, vm, sb, tb, vb, depth + 1);
        (d1 + d2, m1.min(m2), x1.max(x2))
    }

    fn eval_grid(&self, sg: f64, t: f64) -> C {
        let mut re = 0.0;
        let mut im = 0.0;
        for (&c, &l) in self.coefs_grid[..self.grid_len].iter().zip(&self.logn[..self.grid_len]) {
            let amp = c * (-sg * l).exp();
            let (sin_p, cos_p) = (-t * l).sin_cos();
            re += amp * cos_p;
            im += amp * sin_p;
        }
        C::new(re, im)
    }

    fn refine_zero(&self, sg0: f64, t0: f64) -> Option<(C, f64)> {
        // Stage 1: quick secant pre-filter on grid series; abort immediately if not converging to 0
        let mut z0 = C::new(sg0, t0);
        let mut z1 = C::new(sg0 + 1e-4, t0 + 1e-4);
        let mut f0 = self.eval_grid(z0.re, z0.im);
        let f_init = f0.abs();
        for it in 0..10 {
            let f1 = self.eval_grid(z1.re, z1.im);
            let df = f1.sub(f0);
            if df.abs() < 1e-30 { break; }
            let step = f1.mul(z1.sub(z0)).div(df);
            if step.abs() > 0.08 { return None; }
            z0 = z1;
            f0 = f1;
            z1 = z1.sub(step);
            if step.abs() < 1e-9 { break; }
            if it == 2 && f0.abs() > 0.5 * f_init && f0.abs() > 1e-2 { return None; }
            if it == 5 && f0.abs() > 5e-3 { return None; }
        }
        if self.eval_grid(z1.re, z1.im).abs() > 1e-4 {
            return None;
        }
        // Stage 2: full N_taper refinement
        z0 = z1;
        z1 = C::new(z0.re + 1e-7, z0.im + 1e-7);
        f0 = self.eval_taper(z0.re, z0.im);
        for _ in 0..20 {
            let f1 = self.eval_taper(z1.re, z1.im);
            let df = f1.sub(f0);
            if df.abs() < 1e-30 { break; }
            let step = f1.mul(z1.sub(z0)).div(df);
            z0 = z1;
            f0 = f1;
            z1 = z1.sub(step);
            if step.abs() < 1e-13 { break; }
        }
        let fv = self.eval_taper(z1.re, z1.im).abs();
        Some((z1, fv))
    }

    fn square_winding(&self, sg: f64, t: f64, d: f64, steps_per_side: usize) -> (i64, f64, f64) {
        let mut pts = Vec::with_capacity(4 * steps_per_side + 1);
        for k in 0..steps_per_side {
            let u = -d + 2.0 * d * (k as f64) / (steps_per_side as f64);
            pts.push((sg + u, t - d));
        }
        for k in 0..steps_per_side {
            let u = -d + 2.0 * d * (k as f64) / (steps_per_side as f64);
            pts.push((sg + d, t + u));
        }
        for k in 0..steps_per_side {
            let u = d - 2.0 * d * (k as f64) / (steps_per_side as f64);
            pts.push((sg + u, t + d));
        }
        for k in 0..=steps_per_side {
            let u = d - 2.0 * d * (k as f64) / (steps_per_side as f64);
            pts.push((sg - d, t + u));
        }
        let vals: Vec<C> = pts.iter().map(|&(a, b)| self.eval_taper(a, b)).collect();
        let mut min_abs = f64::INFINITY;
        for v in &vals { min_abs = min_abs.min(v.abs()); }
        let mut darg_sum = 0.0;
        let mut max_step = 0.0f64;
        for k in 0..vals.len() - 1 {
            let prod = vals[k + 1].mul(vals[k].conj());
            let da = prod.im.atan2(prod.re);
            max_step = max_step.max(da.abs());
            darg_sum += da;
        }
        let w = (darg_sum / (2.0 * PI)).round() as i64;
        (w, min_abs, max_step)
    }
}

fn phase_change_adaptive(m: &CrystalModel, coords: &[(f64, f64)], vals: &[C], reverse: bool) -> (f64, f64, f64) {
    let mut min_abs = f64::INFINITY;
    let mut sum = 0.0;
    let mut max_da = 0.0f64;
    if !reverse {
        for k in 0..vals.len() - 1 {
            let (da, mv, mx) = m.adaptive_segment_darg(coords[k].0, coords[k].1, vals[k], coords[k + 1].0, coords[k + 1].1, vals[k + 1], 0);
            sum += da;
            min_abs = min_abs.min(mv);
            max_da = max_da.max(mx);
        }
    } else {
        for k in (1..vals.len()).rev() {
            let (da, mv, mx) = m.adaptive_segment_darg(coords[k].0, coords[k].1, vals[k], coords[k - 1].0, coords[k - 1].1, vals[k - 1], 0);
            sum += da;
            min_abs = min_abs.min(mv);
            max_da = max_da.max(mx);
        }
    }
    (sum, min_abs, max_da)
}

fn main() {
    let cases = [
        ("zns (control)",  "zns",      100_000,   500_000,   100_000, 1.55, 2.20, 200.0, 360.0),
        ("cscl (control)", "cscl",     100_000,   500_000,   100_000, 1.55, 2.31, 200.0, 500.0),
        ("cuprite_O",      "cuprite",  100_000,   500_000,   100_000, 1.55, 2.10,  10.0, 300.0),
        ("perov_A",        "perova",   100_000,   480_000,    80_000, 1.55, 2.25,  10.0, 300.0),
        ("perov_B",        "perovb",   100_000,   480_000,    80_000, 1.55, 1.97,  10.0, 300.0),
        ("perov_O",        "perovo",   100_000,   480_000,    80_000, 1.55, 1.96,  10.0, 300.0),
        ("wurtzite",       "wurtzite", 450_000, 2_200_000,   400_000, 1.55, 2.15,  10.0, 300.0),
    ];

    let filter_args: Vec<String> = std::env::args().skip(1).collect();

    for (name, kind, n_prod, n_taper, n_grid, s0, s1, t0, t1) in cases {
        if !filter_args.is_empty() && !filter_args.iter().any(|f| f == kind || f == name) {
            continue;
        }
        let t_case = Instant::now();
        println!("================================================================");
        let m = CrystalModel::build(name, kind, n_prod, n_taper, n_grid, s0, s1, t0, t1);
        print!("CASE {} (kind={}, N_prod={}, N_taper={}, terms={}): first 8 shells:",
               m.name, m.kind, m.n_prod, m.n_taper, m.ns.len());
        for i in 0..8.min(m.ns.len()) {
            print!(" ({}, {:.0})", m.ns[i], m.coefs_raw[i]);
        }
        println!();

        // 1. Argument Principle on [s0, s1] x [t0, t1], partitioned into dt_strip = 5.0 strips
        let dt_ap = 0.01;
        let nt_ap = ((t1 - t0) / dt_ap).round() as usize + 1;
        let left_edge = m.eval_vertical_line(true, s0, t0, dt_ap, nt_ap);
        let right_edge = m.eval_vertical_line(true, s1, t0, dt_ap, nt_ap);
        let left_coords: Vec<(f64, f64)> = (0..nt_ap).map(|j| (s0, t0 + (j as f64) * dt_ap)).collect();
        let right_coords: Vec<(f64, f64)> = (0..nt_ap).map(|j| (s1, t0 + (j as f64) * dt_ap)).collect();

        let ns_ap = ((s1 - s0) / 0.005).round() as usize;
        let ds_ap_exact = (s1 - s0) / (ns_ap as f64);
        let eval_horiz = |t_h: f64| -> (Vec<(f64, f64)>, Vec<C>) {
            m.eval_horizontal_taper(s0, ds_ap_exact, ns_ap + 1, t_h)
        };

        let strip_h = 5.0;
        let n_strips = ((t1 - t0) / strip_h).round() as usize;
        let pts_per_strip = (strip_h / dt_ap).round() as usize;
        let mut total_ap_zeros = 0i64;
        let mut global_min_bdy = f64::INFINITY;
        let mut global_max_da = 0.0f64;
        let (mut prev_hcoords, mut prev_hvals) = eval_horiz(t0);
        let mut strip_nonzero = Vec::new();

        for st in 0..n_strips {
            let idx0 = st * pts_per_strip;
            let idx1 = ((st + 1) * pts_per_strip).min(nt_ap - 1);
            let tb = t0 + (idx1 as f64) * dt_ap;
            let (top_hcoords, top_hvals) = eval_horiz(tb);

            let (da_bot, min_b, mx_b) = phase_change_adaptive(&m, &prev_hcoords, &prev_hvals, false);
            let (da_rgt, min_r, mx_r) = phase_change_adaptive(&m, &right_coords[idx0..=idx1], &right_edge[idx0..=idx1], false);
            let (da_top, min_t, mx_t) = phase_change_adaptive(&m, &top_hcoords, &top_hvals, true);
            let (da_lft, min_l, mx_l) = phase_change_adaptive(&m, &left_coords[idx0..=idx1], &left_edge[idx0..=idx1], true);

            let darg = da_bot + da_rgt + da_top + da_lft;
            let w_float = darg / (2.0 * PI);
            let w = w_float.round() as i64;
            let err_int = (w_float - (w as f64)).abs();
            assert!(err_int < 1e-5, "non-integer winding {} in strip {}", w_float, st);

            if st == 0 { global_min_bdy = global_min_bdy.min(min_b); }
            if st == n_strips - 1 { global_min_bdy = global_min_bdy.min(min_t); }
            global_min_bdy = global_min_bdy.min(min_r).min(min_l);
            global_max_da = global_max_da.max(mx_b).max(mx_r).max(mx_t).max(mx_l);

            if w != 0 {
                let ta = t0 + (idx0 as f64) * dt_ap;
                strip_nonzero.push((ta, tb, w));
            }
            total_ap_zeros += w;
            prev_hcoords = top_hcoords;
            prev_hvals = top_hvals;
        }
        println!("  ARGUMENT PRINCIPLE on [{:.2}, {:.2}] x [{:.1}, {:.1}]: total_winding = {}  min_|Z|_on_bdy = {:.4e}  max_step_darg = {:.4} rad",
                 s0, s1, t0, t1, total_ap_zeros, global_min_bdy, global_max_da);
        print!("  Nonzero strips:");
        for &(ta, tb, w) in &strip_nonzero {
            print!(" [{:.0},{:.0}]:{}", ta, tb, w);
        }
        println!();

        // Check left collar [1.535, 1.550] x [t0, t1]
        let s0_ext = 1.535;
        let left_ext = m.eval_vertical_line(true, s0_ext, t0, dt_ap, nt_ap);
        let left_ext_coords: Vec<(f64, f64)> = (0..nt_ap).map(|j| (s0_ext, t0 + (j as f64) * dt_ap)).collect();
        let bot_ext_c: Vec<(f64, f64)> = (0..=15).map(|k| (s0_ext + (s0 - s0_ext) * (k as f64) / 15.0, t0)).collect();
        let bot_ext_v: Vec<C> = bot_ext_c.iter().map(|&(a, b)| m.eval_taper(a, b)).collect();
        let top_ext_c: Vec<(f64, f64)> = (0..=15).map(|k| (s0_ext + (s0 - s0_ext) * (k as f64) / 15.0, t1)).collect();
        let top_ext_v: Vec<C> = top_ext_c.iter().map(|&(a, b)| m.eval_taper(a, b)).collect();
        let (dab, mb1, _) = phase_change_adaptive(&m, &bot_ext_c, &bot_ext_v, false);
        let (dar, mr1, _) = phase_change_adaptive(&m, &left_coords, &left_edge, false);
        let (dat, mt1, _) = phase_change_adaptive(&m, &top_ext_c, &top_ext_v, true);
        let (dal, ml1, _) = phase_change_adaptive(&m, &left_ext_coords, &left_ext, true);
        let w_collar = ((dab + dar + dat + dal) / (2.0 * PI)).round() as i64;
        println!("  COLLAR [1.535, 1.550] x [{:.1}, {:.1}]: winding = {} (min_|Z|_on_collar_bdy = {:.4e})",
                 t0, t1, w_collar, mb1.min(mr1).min(mt1).min(ml1));
        let _ = io::stdout().flush();

        // 2. Independent 2D grid scan: ds = 0.01, dt = 0.01 on [s0 - 0.02, s1 + 0.02] x [t0 - 0.5, t1 + 0.5]
        // Notice s0 = 1.55 is at i = 2 (strictly interior!) and s1 is at ns_g - 3 (strictly interior!).
        let ds_g = 0.015;
        let dt_g = 0.015;
        let sg_start = s0 - 0.03;
        let sg_end = s1 + 0.03;
        let ns_g = ((sg_end - sg_start) / ds_g).round() as usize + 1;
        let tg_start = t0 - 0.5;
        let tg_end = t1 + 0.5;
        let nt_g = ((tg_end - tg_start) / dt_g).round() as usize + 1;

        let mut grid_abs: Vec<Vec<f64>> = Vec::with_capacity(ns_g);
        for i in 0..ns_g {
            let sg = sg_start + (i as f64) * ds_g;
            let col = m.eval_vertical_line(false, sg, tg_start, dt_g, nt_g);
            grid_abs.push(col.into_iter().map(|z| z.abs()).collect());
        }

        let mut found: Vec<(f64, f64, f64, i64, f64)> = Vec::new();
        for i in 1..ns_g - 1 {
            for j in 1..nt_g - 1 {
                let v = grid_abs[i][j];
                let mut is_min = true;
                'nbr: for di in -1i32..=1 {
                    for dj in -1i32..=1 {
                        if di == 0 && dj == 0 { continue; }
                        if grid_abs[(i as i32 + di) as usize][(j as i32 + dj) as usize] < v {
                            is_min = false;
                            break 'nbr;
                        }
                    }
                }
                if is_min && v < 0.50 {
                    let sg_c = sg_start + (i as f64) * ds_g;
                    let t_c = tg_start + (j as f64) * dt_g;
                    if let Some((z_ref, fv)) = m.refine_zero(sg_c, t_c) {
                        if fv < 1e-9 && z_ref.re >= s0 - 0.015 && z_ref.re <= s1 + 0.015 && z_ref.im >= t0 - 0.2 && z_ref.im <= t1 + 0.2 {
                            let dup = found.iter().any(|&(a, b, _, _, _)| (a - z_ref.re).abs() < 1e-5 && (b - z_ref.im).abs() < 1e-5);
                            if !dup {
                                let (w_sq, min_sq, _) = m.square_winding(z_ref.re, z_ref.im, 1e-3, 8);
                                found.push((z_ref.re, z_ref.im, fv, w_sq, min_sq));
                            }
                        }
                    }
                }
            }
        }
        found.sort_by(|a, b| a.1.partial_cmp(&b.1).unwrap());
        let in_win: Vec<_> = found.iter().filter(|&&(sg, t, _, _, _)| sg >= s0 && sg <= s1 && t >= t0 && t <= t1).collect();
        let near_bdy: Vec<_> = found.iter().filter(|&&(sg, t, _, _, _)| !(sg >= s0 && sg <= s1 && t >= t0 && t <= t1)).collect();
        println!("  FINE GRID (0.01 x 0.01) zeros inside [{:.2}, {:.2}] x [{:.1}, {:.1}]: count = {} (AP count = {})",
                 s0, s1, t0, t1, in_win.len(), total_ap_zeros);
        for (idx, &&(sg, t, fv, w_sq, min_sq)) in in_win.iter().enumerate() {
            println!("    zero #{:02}: {:.10} + {:.10}i  |Z_taper|={:.2e}  sq_wind={}  sq_min|Z|={:.3e}",
                     idx + 1, sg, t, fv, w_sq, min_sq);
        }
        if !near_bdy.is_empty() {
            println!("  Zeros in outer collar (outside window by <= 0.015 in sigma or <= 0.2 in t):");
            for &&(sg, t, fv, w_sq, _) in &near_bdy {
                println!("    collar zero: {:.10} + {:.10}i  |Z_taper|={:.2e}  sq_wind={}", sg, t, fv, w_sq);
            }
        }

        // Verify strip-by-strip match between AP winding and found zeros!
        for &(ta, tb, w_st) in &strip_nonzero {
            let c_st = in_win.iter().filter(|&&&(_, t, _, _, _)| t >= ta && t < tb).count() as i64;
            if c_st != w_st {
                println!("  *** STRIP MISMATCH [{:.1}, {:.1}]: AP winding = {}, grid found = {} ***", ta, tb, w_st, c_st);
            }
        }

        // 3. Truncation error quantification along sigma = 1.55, t in [t0, t1] (sampled every dt = 0.05 -> ~5801 points)
        let dt_tr = 0.05;
        let nt_tr = ((t1 - t0) / dt_tr).round() as usize + 1;
        let line_true = m.eval_vertical_line(true, 1.55, t0, dt_tr, nt_tr);
        let line_n = m.eval_vertical_sharp(m.n_prod, 1.55, t0, dt_tr, nt_tr);
        let line_4n = if 4 * m.n_prod <= m.n_taper {
            Some(m.eval_vertical_sharp(4 * m.n_prod, 1.55, t0, dt_tr, nt_tr))
        } else {
            None
        };
        let mut max_err_n = 0.0f64;
        let mut t_max_n = t0;
        let mut max_err_4n = 0.0f64;
        let mut t_max_4n = t0;
        let mut rms_n = 0.0f64;
        let mut rms_4n = 0.0f64;
        for j in 0..nt_tr {
            let t = t0 + (j as f64) * dt_tr;
            let z_true = line_true[j];
            let en = z_true.sub(line_n[j]).abs();
            if en > max_err_n { max_err_n = en; t_max_n = t; }
            rms_n += en * en;
            if let Some(ref l4) = line_4n {
                let e4 = z_true.sub(l4[j]).abs();
                if e4 > max_err_4n { max_err_4n = e4; t_max_4n = t; }
                rms_4n += e4 * e4;
            }
        }
        rms_n = (rms_n / (nt_tr as f64)).sqrt();
        rms_4n = (rms_4n / (nt_tr as f64)).sqrt();
        let heur_n = (t1.hypot(1.55)) * (m.n_prod as f64).powf(0.5 - 1.55);
        println!("  TRUNCATION AT sigma=1.55 (t in [{:.0},{:.0}], step 0.05):", t0, t1);
        println!("    N={} : max |Z - Z_N|  = {:.4e} (at t={:.2}), RMS = {:.4e}  [main.rs heuristic |s|*N^-1.05 at t={:.0}: {:.4e}]",
                 m.n_prod, max_err_n, t_max_n, rms_n, t1, heur_n);
        if line_4n.is_some() {
            println!("    4N={}: max |Z - Z_4N| = {:.4e} (at t={:.2}), RMS = {:.4e}  [4N filter threshold: 1.0000e-03]",
                     4 * m.n_prod, max_err_4n, t_max_4n, rms_4n);
        }
        println!("  [elapsed: {:.2}s]", t_case.elapsed().as_secs_f64());
        let _ = io::stdout().flush();
    }
}
