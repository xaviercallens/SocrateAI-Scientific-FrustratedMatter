//! zetascan — fast float scanner for zeros of charged-crystal zetas and of the Fibonacci pair zeta.
//! SocrateAI Lab, 18 Dec 2026. Producer: Claude. Tier X (float); candidates must be certified separately (Arb/Rouché).
//!
//! Crystal zetas are written as Dirichlet series Z(s) = sum_n a(n) n^{-s}, n = |v|^2 in integer coordinates:
//!   nacl : Z^3, charge (-1)^{x+y+z}
//!   cscl : coordinates x2: all-even points +1, all-odd points -1 (Cs at 2Z^3, Cl at 2Z^3 + (1,1,1))
//!   zns  : coordinates x4: Zn at (2a,2b,2c) with a+b+c even (+1), S at Zn + (1,1,1) (-1)
//! The three crystals are charge-neutral, so the series converges past the lattice abscissa 3/2;
//! the truncation error is ~ |s| N^{1/2 - sigma} (heuristic, not a bound).
//! fibo : Fibonacci chain pair zeta Z/2 = sum_k [(1-{k/tau}) d0^-s + {k/tau} d1^-s], tail rho X^{1-s}/(s-1), |E| <= 3.
//! zeta : 1D control (alpha = 0), Z/2 = zeta(s).
//! F44 additions (21 Dec 2026; existing kinds unchanged):
//!   naclscr:SEED   NaCl with the sign of every shell n flipped by eps(SEED, n) = top bit of splitmix64(SEED * 2^32 + n) (|a(n)| kept);
//!   naclscrk:SEED  same, shells n = 1 and n = 2 kept (a(1) = -6, a(2) = 12);
//!   cb2dshift      2D: a(n) = r2(n) (n odd), -3 r2(n) (n even), i.e. (1 - 2^{2-s}) 4 zeta(s) beta(s), zeros exactly at 2 + i k 2pi/ln 2.
use std::env;
use std::thread;

#[derive(Clone, Copy)]
struct C { re: f64, im: f64 }
impl C {
    fn mul(self, o: C) -> C { C { re: self.re * o.re - self.im * o.im, im: self.re * o.im + self.im * o.re } }
    fn add(self, o: C) -> C { C { re: self.re + o.re, im: self.im + o.im } }
    fn sub(self, o: C) -> C { C { re: self.re - o.re, im: self.im - o.im } }
    fn div(self, o: C) -> C { let d = o.re * o.re + o.im * o.im; C { re: (self.re * o.re + self.im * o.im) / d, im: (self.im * o.re - self.re * o.im) / d } }
    fn abs(self) -> f64 { self.re.hypot(self.im) }
    fn exp(self) -> C { let e = self.re.exp(); C { re: e * self.im.cos(), im: e * self.im.sin() } }
}

struct Series { coef: Vec<f64>, logn: Vec<f64>, tail: Option<(f64, f64)> } // tail: (rho, X) for the Fibonacci chain

fn splitmix64(mut z: u64) -> u64 { z = z.wrapping_add(0x9E3779B97F4A7C15); z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9); z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB); z ^ (z >> 31) }
pub fn eps(seed: u64, n: u64) -> i64 { if splitmix64((seed << 32) + n) >> 63 == 1 { -1 } else { 1 } }
fn crystal(kind: &str, nmax: i64) -> Series {
    if let Some(rest) = kind.strip_prefix("naclscr") {
        let (keep, seed) = if let Some(sd) = rest.strip_prefix("k:") { (true, sd) } else { (false, rest.trim_start_matches(':')) };
        let seed: u64 = seed.parse().expect("seed");
        let base = crystal("nacl", nmax); let mut coef = vec![]; let mut logn = vec![];
        for (c, l) in base.coef.iter().zip(&base.logn) { let n = l.exp().round() as u64;
            let e = if keep && n <= 2 { 1 } else { eps(seed, n) }; coef.push(c * e as f64); logn.push(*l); }
        return Series { coef, logn, tail: None };
    }
    if kind == "cb2dshift" {
        let r = (nmax as f64).sqrt() as i64 + 1; let mut a = vec![0i64; (nmax + 1) as usize];
        for x in -r..=r { for y in -r..=r { let n = x * x + y * y; if n == 0 || n > nmax { continue; } a[n as usize] += if n % 2 == 0 { -3 } else { 1 }; } }
        let mut coef = vec![]; let mut logn = vec![];
        for (n, &v) in a.iter().enumerate() { if v != 0 { coef.push(v as f64); logn.push((n as f64).ln()); } }
        return Series { coef, logn, tail: None };
    }
    if kind == "wurtzite" {
        // Article 3 (25 Dec 2026): ideal wurtzite seen from a Zn site, definition of F48: n = 8(D1^2 - D1 D2 + D2^2) + 3 D3^2,
        // D1 = 3 m1 + o1, D2 = 3 m2 + o2, D3 = 8 m3 + o3, basis offsets and charges below.
        let basis: [((i64, i64, i64), i64); 4] = [((0, 0, 0), 1), ((1, 2, 4), 1), ((0, 0, 3), -1), ((1, 2, 7), -1)];
        let r1 = ((nmax as f64).sqrt() / 2.0) as i64 + 3; let r3 = ((nmax as f64 / 3.0).sqrt() / 8.0) as i64 + 3;
        let mut a = vec![0i64; (nmax + 1) as usize];
        for m1 in -r1..=r1 { for m2 in -r1..=r1 { for m3 in -r3..=r3 { for ((o1, o2, o3), q) in basis {
            let (d1, d2, d3) = (3 * m1 + o1, 3 * m2 + o2, 8 * m3 + o3);
            let n = 8 * (d1 * d1 - d1 * d2 + d2 * d2) + 3 * d3 * d3;
            if n > 0 && n <= nmax { a[n as usize] += q; }
        } } } }
        let mut coef = vec![]; let mut logn = vec![];
        for (n, &v) in a.iter().enumerate() { if v != 0 { coef.push(v as f64); logn.push((n as f64).ln()); } }
        return Series { coef, logn, tail: None };
    }
    let r = (nmax as f64).sqrt() as i64 + 1;
    let mut a = vec![0i64; (nmax + 1) as usize];
    for x in -r..=r {
        let x2 = x * x; if x2 > nmax { continue; }
        for y in -r..=r {
            let xy = x2 + y * y; if xy > nmax { continue; }
            for z in -r..=r {
                let n = xy + z * z; if n > nmax || n == 0 { continue; }
                let q: i64 = match kind {
                    "nacl" => if ((x + y + z) & 1) == 0 { 1 } else { -1 },
                    "cscl" => {
                        let (ex, ey, ez) = (x & 1, y & 1, z & 1);
                        if ex == 0 && ey == 0 && ez == 0 { 1 } else if ex == 1 && ey == 1 && ez == 1 { -1 } else { 0 }
                    }
                    "zns" => {
                        let (ex, ey, ez) = (x & 1, y & 1, z & 1);
                        let m = (x + y + z).rem_euclid(4);
                        if ex == 0 && ey == 0 && ez == 0 && m == 0 { 1 } else if ex == 1 && ey == 1 && ez == 1 && m == 3 { -1 } else { 0 }
                    }
                    // Article 3 (25 Dec 2026), definitions of F47: cuprite seen from O (coords x4, weights O +2, Cu -1);
                    // perovskite ABO3 (coords x2, A +2, B +4, O -2) seen from an A, a B or an O site.
                    "cuprite" => {
                        let m = (x.rem_euclid(4), y.rem_euclid(4), z.rem_euclid(4));
                        if m == (0, 0, 0) || m == (2, 2, 2) { 2 } else if m == (1, 1, 1) || m == (3, 3, 1) || m == (3, 1, 3) || m == (1, 3, 3) { -1 } else { 0 }
                    }
                    "perova" | "perovb" | "perovo" => {
                        let o = match kind { "perova" => (0, 0, 0), "perovb" => (1, 1, 1), _ => (1, 1, 0) };
                        match (x + o.0).rem_euclid(2) + (y + o.1).rem_euclid(2) + (z + o.2).rem_euclid(2) { 0 => 2, 3 => 4, 2 => -2, _ => 0 }
                    }
                    _ => panic!("unknown lattice"),
                };
                a[n as usize] += q;
            }
        }
    }
    let mut coef = vec![]; let mut logn = vec![];
    for (n, &v) in a.iter().enumerate() { if v != 0 { coef.push(v as f64); logn.push((n as f64).ln()); } }
    Series { coef, logn, tail: None }
}

fn fibo(alpha_zero: bool, kmax: i64) -> Series {
    let tau = (1.0 + 5f64.sqrt()) / 2.0;
    let alpha = if alpha_zero { 0.0 } else { 1.0 / tau };
    let rho = 1.0 / (1.0 + alpha / tau);
    let x_cut = kmax as f64 / rho - 1.0;
    let mut coef = vec![]; let mut logn = vec![];
    for k in 1..=kmax {
        let v = k as f64 * alpha; let fl = v.floor(); let fr = v - fl;
        for (j, w) in [(0.0, 1.0 - fr), (1.0, fr)] {
            if w <= 0.0 { continue; }
            let d = k as f64 + (fl + j) / tau; if d > x_cut { continue; }
            coef.push(w); logn.push(d.ln());
        }
    }
    Series { coef, logn, tail: Some((rho, x_cut)) }
}

fn eval(s: &Series, sg: f64, t: f64) -> C {
    let mut re = 0.0; let mut im = 0.0;
    for (c, l) in s.coef.iter().zip(&s.logn) {
        let a = c * (-sg * l).exp(); let ph = -t * l; re += a * ph.cos(); im += a * ph.sin();
    }
    let mut z = C { re, im };
    if let Some((rho, x)) = s.tail {   // rho X^{1-s}/(s-1)
        let one_minus_s = C { re: 1.0 - sg, im: -t };
        let xp = C { re: one_minus_s.re * x.ln(), im: one_minus_s.im * x.ln() }.exp();
        z = z.add(C { re: rho * xp.re, im: rho * xp.im }.div(C { re: sg - 1.0, im: t }));
    }
    z
}

/// |Z| on a grid; per sigma row, phases advanced by a fixed rotation (one complex multiply per term per step).
fn scan_row(s: &Series, sg: f64, t0: f64, dt: f64, nt: usize) -> Vec<f64> {
    let m = s.coef.len();
    let mut cur: Vec<C> = (0..m).map(|i| { let a = s.coef[i] * (-sg * s.logn[i]).exp(); let ph = -t0 * s.logn[i]; C { re: a * ph.cos(), im: a * ph.sin() } }).collect();
    let rot: Vec<C> = (0..m).map(|i| { let ph = -dt * s.logn[i]; C { re: ph.cos(), im: ph.sin() } }).collect();
    let mut out = Vec::with_capacity(nt);
    for j in 0..nt {
        if j > 0 && j % 2000 == 0 {   // re-anchor to kill rounding drift
            let t = t0 + j as f64 * dt;
            for i in 0..m { let a = s.coef[i] * (-sg * s.logn[i]).exp(); let ph = -t * s.logn[i]; cur[i] = C { re: a * ph.cos(), im: a * ph.sin() }; }
        }
        let mut re = 0.0; let mut im = 0.0;
        for c in &cur { re += c.re; im += c.im; }
        let mut z = C { re, im };
        if let Some((rho, x)) = s.tail {
            let t = t0 + j as f64 * dt;
            let xp = C { re: (1.0 - sg) * x.ln(), im: -t * x.ln() }.exp();
            z = z.add(C { re: rho * xp.re, im: rho * xp.im }.div(C { re: sg - 1.0, im: t }));
        }
        out.push(z.abs());
        for i in 0..m { cur[i] = cur[i].mul(rot[i]); }
    }
    out
}

fn newton(s: &Series, mut z: C) -> (C, f64) {
    for _ in 0..50 {
        let h = 1e-6;
        let f = eval(s, z.re, z.im);
        let fp = eval(s, z.re + h, z.im).sub(eval(s, z.re - h, z.im));
        let fp = C { re: fp.re / (2.0 * h), im: fp.im / (2.0 * h) };
        let dz = f.div(fp); z = z.sub(dz);
        if dz.abs() < 1e-13 { break; }
    }
    let v = eval(s, z.re, z.im).abs();
    (z, v)
}

fn main() {
    let a: Vec<String> = env::args().collect();
    let kind = a[1].as_str(); let size: i64 = a[2].parse().unwrap(); let mode = a[3].as_str();
    let s = match kind { "fibo" => fibo(false, size), "zeta" => fibo(true, size), k => crystal(k, size) };
    eprintln!("{kind}: {} nonzero terms", s.coef.len());
    match mode {
        "coef" => { for i in 0..s.coef.len().min(8) { println!("n={:.0} a={}", s.logn[i].exp(), s.coef[i]); } }
        "eval" => { let z = eval(&s, a[4].parse().unwrap(), a[5].parse().unwrap()); println!("{:.12} {:+.12}i  |Z|={:.3e}", z.re, z.im, z.abs()); }
        "evalmany" => { // F44: points "sigma t" on stdin, one |Z| per line (series built once)
            use std::io::BufRead;
            for l in std::io::stdin().lock().lines() { let l = l.unwrap(); let v: Vec<f64> = l.split_whitespace().map(|x| x.parse().unwrap()).collect();
                if v.len() == 2 { println!("{:.3e}", eval(&s, v[0], v[1]).abs()); } } }
        "newton" => { let (z, v) = newton(&s, C { re: a[4].parse().unwrap(), im: a[5].parse().unwrap() }); println!("zero {:.12} {:.12} |Z|={:.2e}", z.re, z.im, v); }
        "scan" => {
            // scan smin smax ds tmax dt
            let (smin, smax, ds, tmax, dt): (f64, f64, f64, f64, f64) = (a[4].parse().unwrap(), a[5].parse().unwrap(), a[6].parse().unwrap(), a[7].parse().unwrap(), a[8].parse().unwrap());
            let ns = ((smax - smin) / ds).round() as usize + 1; let t0 = 0.5; let nt = ((tmax - t0) / dt) as usize + 1;
            let sref = &s;
            let rows: Vec<Vec<f64>> = thread::scope(|sc| {
                let hs: Vec<_> = (0..2).map(|w| sc.spawn(move || {
                    (0..ns).filter(|i| i % 2 == w).map(|i| (i, scan_row(sref, smin + i as f64 * ds, t0, dt, nt))).collect::<Vec<_>>()
                })).collect();
                let mut all: Vec<(usize, Vec<f64>)> = hs.into_iter().flat_map(|h| h.join().unwrap()).collect();
                all.sort_by_key(|x| x.0); all.into_iter().map(|x| x.1).collect()
            });
            // interior local minima of |Z| (analytic f: interior minima of |f| sit at zeros)
            let mut cands = vec![];
            for i in 0..ns { for j in 1..nt - 1 {
                let v = rows[i][j]; let mut ok = true;
                for di in -1i64..=1 { for dj in -1i64..=1 {
                    if di == 0 && dj == 0 { continue; }
                    let ii = i as i64 + di; let jj = j as i64 + dj;
                    if ii < 0 || ii >= ns as i64 { continue; }
                    if rows[ii as usize][jj as usize] < v { ok = false; }
                }}
                if ok && i > 0 && i < ns - 1 { cands.push((smin + i as f64 * ds, t0 + j as f64 * dt, v)); }
            }}
            for (sg, t, v) in cands {
                let (z, zv) = newton(&s, C { re: sg, im: t });
                println!("cand {:.3} {:.3} |Z|={:.2e} -> zero {:.10} {:.10} |Z|={:.1e}", sg, t, v, z.re, z.im, zv);
            }
        }
        _ => panic!("mode"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// NaCl: coefficients of n^-s in |v|^2 = n (signs = parity of x+y+z): -6, 12, -8, 6, -24, 24, 12, -30.
    #[test]
    fn nacl_coefficients() {
        let s = crystal("nacl", 12);
        let got: Vec<(i64, i64)> = s.logn.iter().zip(&s.coef).map(|(l, c)| (l.exp().round() as i64, c.round() as i64)).collect();
        let want = [(1, -6), (2, 12), (3, -8), (4, 6), (5, -24), (6, 24), (8, 12), (9, -30)];
        assert_eq!(&got[..8], &want);
    }

    /// Control: alpha = 0 gives zeta(s); zeta(2) = pi^2/6 and zeta(1.3 + 7i) = 1.02600727003 + 0.257655670472 i.
    #[test]
    fn zeta_control() {
        let s = fibo(true, 400_000);
        let z = eval(&s, 2.0, 0.0);
        assert!((z.re - std::f64::consts::PI.powi(2) / 6.0).abs() < 1e-10, "{}", z.re);
        let w = eval(&s, 1.3, 7.0);
        assert!((w.re - 1.02600727003).abs() < 1e-6 && (w.im - 0.257655670472).abs() < 1e-6, "{} {}", w.re, w.im);
    }

    /// F44: scrambled NaCl keeps |a(n)|; naclscrk keeps a(1), a(2); cb2dshift vanishes at 2 + i 2pi/ln2 (truncation 1e-3).
    #[test]
    fn f44_kinds() {
        let b = crystal("nacl", 2000); let s = crystal("naclscr:1", 2000); let k = crystal("naclscrk:1", 2000);
        assert!(b.coef.iter().zip(&s.coef).all(|(x, y)| x.abs() == y.abs()));
        assert_eq!((k.coef[0], k.coef[1]), (-6.0, 12.0));
        assert!(b.coef.iter().zip(&s.coef).filter(|(x, y)| x != y).count() > 10);
        let c = crystal("cb2dshift", 400_000); let t2 = 2.0 * std::f64::consts::PI / 2f64.ln();
        let z = eval(&c, 2.0, t2); assert!(z.abs() < 2e-3, "{}", z.abs());
        let w = eval(&c, 2.0, 0.5 * t2); assert!(w.abs() > 0.5, "{}", w.abs());
    }

    /// The Rouche-certified zero of charged NaCl (F22b), 1.75209738616538 + 9.41645709877172 i, found by Newton to 1e-6.
    #[test]
    fn nacl_certified_zero() {
        let s = crystal("nacl", 60_000);
        let (z, v) = newton(&s, C { re: 1.76, im: 9.42 });
        assert!((z.re - 1.75209738616538).abs() < 1e-6 && (z.im - 9.41645709877172).abs() < 1e-6, "{} {} {}", z.re, z.im, v);
    }
}
