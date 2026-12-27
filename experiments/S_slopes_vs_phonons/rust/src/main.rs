//! Track S (prereg/S_slopes_vs_phonons.md): positivity of the dynamical matrix along the body-centred tetragonal family.
//! Lattice BCT(r): conventional cell a, a, c with r = c/a and covolume 1 (two points per cell: a^2 c = 2). r = 1 is b.c.c.,
//! r = sqrt 2 is f.c.c. D(q) = sum_{l != 0} Phi(l) (1 - cos 2 pi q.l), Phi = Hessian of x -> phi(|x|).
//! Potentials: 0 = |x|^-6, 1 = |x|^-12, 2 = exp(-pi |x|^2). Double precision (tier X). Real-space sum cut at |l| <= RCUT.
//! Only the positivity of D(q) is tested; homogeneous strain (Born) conditions are NOT tested.
//! Usage: bct_phonons <potential 0|1|2> <ngrid> <rcut> [r_single]
use std::env;

fn hess(pot: u8, x: [f64; 3]) -> [[f64; 3]; 3] {
    let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2]; let r = r2.sqrt();
    // phi'(r)/r and phi''(r)
    let (d1r, d2) = match pot {
        0 => (-6.0 * r.powi(-8), 42.0 * r.powi(-8)),
        1 => (-12.0 * r.powi(-14), 156.0 * r.powi(-14)),
        _ => { let e = (-std::f64::consts::PI * r2).exp(); let p = std::f64::consts::PI; (-2.0 * p * e, (4.0 * p * p * r2 - 2.0 * p) * e) }
    };
    let mut h = [[0.0; 3]; 3];
    for i in 0..3 { for j in 0..3 { h[i][j] = (d2 - d1r) * x[i] * x[j] / r2 + if i == j { d1r } else { 0.0 }; } }
    h
}

/// smallest eigenvalue of a symmetric 3x3 matrix (trigonometric formula)
fn min_eig(m: [[f64; 3]; 3]) -> f64 {
    let p1 = m[0][1] * m[0][1] + m[0][2] * m[0][2] + m[1][2] * m[1][2];
    let q = (m[0][0] + m[1][1] + m[2][2]) / 3.0;
    let p2 = (m[0][0] - q).powi(2) + (m[1][1] - q).powi(2) + (m[2][2] - q).powi(2) + 2.0 * p1;
    if p2 == 0.0 { return q; }
    let p = (p2 / 6.0).sqrt();
    let b = |i: usize, j: usize| (m[i][j] - if i == j { q } else { 0.0 }) / p;
    let det = b(0, 0) * (b(1, 1) * b(2, 2) - b(1, 2) * b(2, 1)) - b(0, 1) * (b(1, 0) * b(2, 2) - b(1, 2) * b(2, 0)) + b(0, 2) * (b(1, 0) * b(2, 1) - b(1, 1) * b(2, 0));
    let r = (det / 2.0).clamp(-1.0, 1.0);
    let phi = r.acos() / 3.0;
    q + 2.0 * p * (phi + 2.0 * std::f64::consts::PI / 3.0).cos()
}

fn scan(pot: u8, r: f64, n: usize, rcut: f64) -> (f64, [usize; 3], usize, f64) {
    let a = (2.0 / r).powf(1.0 / 3.0); let c = r * a;
    // primitive rows: (a,0,0), (0,a,0), (a/2,a/2,c/2); reciprocal rows (B^-T): (1/a,0,-1/c), (0,1/a,-1/c), (0,0,2/c)
    let bs = [[1.0 / a, 0.0, -1.0 / c], [0.0, 1.0 / a, -1.0 / c], [0.0, 0.0, 2.0 / c]];
    // lattice points: (i a + k a/2, j a + k a/2, k c/2), half of them (l and -l give the same term)
    let mut pts: Vec<([f64; 3], [[f64; 3]; 3])> = Vec::new();
    let kmax = (2.0 * rcut / c).ceil() as i64 + 1; let imax = (rcut / a).ceil() as i64 + 2;
    for k in -kmax..=kmax { for i in -imax..=imax { for j in -imax..=imax {
        let x = [i as f64 * a + k as f64 * a / 2.0, j as f64 * a + k as f64 * a / 2.0, k as f64 * c / 2.0];
        let r2 = x[0] * x[0] + x[1] * x[1] + x[2] * x[2];
        if r2 > 0.0 && r2 <= rcut * rcut && (k > 0 || (k == 0 && (i > 0 || (i == 0 && j > 0)))) { pts.push((x, hess(pot, x))); }
    } } }
    let mut worst = (f64::INFINITY, [0usize; 3]); let mut scale = 0.0f64;
    for t0 in 0..n { for t1 in 0..n { for t2 in 0..n {
        if t0 + t1 + t2 == 0 { continue; }
        let t = [t0 as f64 / n as f64, t1 as f64 / n as f64, t2 as f64 / n as f64];
        let q = [t[0] * bs[0][0] + t[1] * bs[1][0] + t[2] * bs[2][0], t[0] * bs[0][1] + t[1] * bs[1][1] + t[2] * bs[2][1], t[0] * bs[0][2] + t[1] * bs[1][2] + t[2] * bs[2][2]];
        let mut d = [[0.0f64; 3]; 3];
        for (x, h) in &pts {
            let w = 2.0 * (1.0 - (2.0 * std::f64::consts::PI * (q[0] * x[0] + q[1] * x[1] + q[2] * x[2])).cos());
            for i in 0..3 { for j in 0..3 { d[i][j] += w * h[i][j]; } }
        }
        let e = min_eig(d); let tr = (d[0][0] + d[1][1] + d[2][2]).abs();
        if tr > scale { scale = tr; }
        if e < worst.0 { worst = (e, [t0, t1, t2]); }
    } } }
    (worst.0, worst.1, 2 * pts.len(), scale)
}

fn main() {
    let a: Vec<String> = env::args().collect();
    let pot: u8 = a[1].parse().unwrap(); let n: usize = a[2].parse().unwrap(); let rcut: f64 = a[3].parse().unwrap();
    println!("# potential {} grid {}^3-1 rcut {}  columns: r  min_eigenvalue  min/|trace|max  at(t)  lattice_points", pot, n, rcut);
    let rs: Vec<f64> = if let Some(s) = a.get(4) { vec![s.parse().unwrap()] } else { (60..=220).map(|k| k as f64 / 100.0).collect() };
    for r in rs {
        let (e, at, np, sc) = scan(pot, r, n, rcut);
        println!("{:.2} {:.6e} {:.3e} {:?} {}", r, e, e / sc, at, np);
    }
}
