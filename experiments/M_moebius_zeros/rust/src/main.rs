//! Track M (prereg/M_moebius_zeros.md): Dirichlet inverse b of c_n = (-1)^n r_3(n) (rock salt), n <= N.
//! b_1 = 1/c_1, sum_{d|n} c_d b_{n/d} = 0 for n > 1. Double precision, compensated (Neumaier) summation everywhere.
//! Usage: moebius_nacl <N> <out_prefix> [flip2]     flip2 = negative control: c_2 -> -c_2
//! Writes <prefix>_b2000.txt (b_n, n <= 2000, 17 significant digits) and prints A(N), slopes and partial products.
use std::{env, fs::File, io::Write};

#[derive(Clone, Copy, Default)]
struct Acc { s: f64, c: f64 }
impl Acc {
    #[inline] fn add(&mut self, x: f64) { let t = self.s + x; self.c += if self.s.abs() >= x.abs() { (self.s - t) + x } else { (x - t) + self.s }; self.s = t; }
    #[inline] fn get(&self) -> f64 { self.s + self.c }
}

fn main() {
    let a: Vec<String> = env::args().collect();
    let n_max: usize = a[1].parse().expect("N");
    let prefix = &a[2];
    let flip2 = a.get(3).map(|s| s == "flip2").unwrap_or(false);
    // r_2 then r_3 by convolution with the squares; exact integers
    let root = (n_max as f64).sqrt() as usize + 1;
    let mut r2 = vec![0u32; n_max + 1];
    for i in 0..=root { let ii = i * i; if ii > n_max { break; }
        for j in 0..=root { let m = ii + j * j; if m > n_max { break; }
            r2[m] += (if i == 0 { 1 } else { 2 }) * (if j == 0 { 1 } else { 2 }); } }
    let mut r3 = vec![0u32; n_max + 1];
    for k in 0..=root { let kk = k * k; if kk > n_max { break; }
        let w = if k == 0 { 1 } else { 2 };
        for m in 0..=(n_max - kk) { r3[m + kk] += w * r2[m]; } }
    assert_eq!((r3[0], r3[1], r3[2], r3[3], r3[4], r3[5], r3[7]), (1, 6, 12, 8, 6, 24, 0));
    let total: u64 = r3.iter().map(|&x| x as u64).sum();
    let mut c: Vec<f64> = (0..=n_max).map(|n| if n % 2 == 0 { r3[n] as f64 } else { -(r3[n] as f64) }).collect();
    if flip2 { c[2] = -c[2]; }
    drop(r2); drop(r3);
    // inverse
    let mut acc = vec![Acc::default(); n_max + 1];
    let mut b = vec![0f64; n_max + 1];
    b[1] = 1.0 / c[1];
    for m in 1..=n_max {
        if m > 1 { b[m] = -acc[m].get() / c[1]; }
        let bm = b[m];
        if bm != 0.0 { let mut d = 2; while d * m <= n_max { if c[d] != 0.0 { acc[d * m].add(c[d] * bm); } d += 1; } }
    }
    drop(acc);
    let mut f = File::create(format!("{prefix}_b2000.txt")).unwrap();
    for n in 1..=2000.min(n_max) { writeln!(f, "{} {:.17e}", n, b[n]).unwrap(); }
    println!("N={} flip2={} lattice points with |x|^2<=N: {}", n_max, flip2, total);
    // A(N) on a grid of 8 points per decade, slopes over one decade
    let mut grid: Vec<usize> = Vec::new();
    let mut k = 0; loop { let x = (10f64.powf(k as f64 / 8.0)).round() as usize; if x > n_max { break; } if grid.last() != Some(&x) { grid.push(x); } k += 1; }
    let mut aa = Acc::default(); let mut a_at = Vec::new(); let mut gi = 0;
    for n in 1..=n_max { aa.add(b[n].abs()); while gi < grid.len() && grid[gi] == n { a_at.push((n, aa.get())); gi += 1; } }
    println!("# n  A(n)=sum|b|  p(n)=log10(A(n)/A(n/10))");
    for (i, &(n, v)) in a_at.iter().enumerate() {
        let p = if i >= 8 { format!("{:.6}", (v / a_at[i - 8].1).log10()) } else { "-".into() };
        println!("A {} {:.12e} {}", n, v, p);
    }
    // partial sums of c and b at chosen s
    for &s in &[2.5f64, 2.24, 2.0, 1.752, 1.6] {
        let (mut zc, mut zb) = (Acc::default(), Acc::default()); let mut next = 10usize;
        for n in 1..=n_max { let w = (n as f64).powf(-s); zc.add(c[n] * w); zb.add(b[n] * w);
            if n == next { println!("S s={} n={} Zc_partial={:.12e} B_partial={:.12e}", s, n, zc.get(), zb.get()); next *= 10; } }
    }
    let mx = (1..=n_max).fold((0usize, 0f64), |m, n| if b[n].abs() > m.1 { (n, b[n].abs()) } else { m });
    println!("max |b_n| = {:.6e} at n = {}", mx.1, mx.0);
}
