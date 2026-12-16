//! P1 (Tier X): zero-temperature LATTICE phase diagram of v(r) = A1 e^{-r^2/s1^2} + A2 e^{-r^2/s2^2}.
//!
//! Coordinates (prereg/P1_phase_diagram.md): a = s2/s1, x = log10(rho/rho*), y = log10(u), u = (A2/A1) a^{3/2}.
//! Dictionary (P0-D): at covolume one E/A1 = (theta_L(alpha) - 1) + (A2/A1)(theta_L(beta) - 1) with
//! lam = (rho/rho*)^{4/3}, alpha = a lam^{-1/2}, beta = 1/(a lam^{1/2}). In frustopt terms: Potential with terms
//! (1, alpha), (A2/A1, beta); the beta < 1 term is evaluated on L* by Poisson (lattice-independent constant aside).
//!
//! Uses the FO frustopt library read-only (path dependency): minimize (saddle-free Newton), norm_list, classify,
//! aut_order, random_reduced_gram, random_gauss_basis. Everything is floating point.
//!
//! Usage:
//!   p1scan point a x y NRAND SEED [reduced|gauss]          one grid point, JSON to stdout
//!   p1scan rows OUT a NX NY NRAND SEED                     grid + per-row bisection (resumable, appends JSONL)
//!   p1scan probe OUT a NRAND SEED SAMPLER x1:y1,x2:y2,...  robustness reruns (control c4)
//!   p1scan classtest                                       planted classifier controls (control c3)
use frustopt::phase::*;
use std::f64::consts::PI;
use std::io::Write;

const NNORM: usize = 40;
const BISECT_STEPS: usize = 8;

fn potential(a: f64, x: f64, y: f64) -> (Potential, f64, f64, f64, f64) {
    let lam = 10f64.powf(4.0 * x / 3.0);
    let alpha = a / lam.sqrt();
    let beta = 1.0 / (a * lam.sqrt());
    let r = 10f64.powf(y) * a.powf(-1.5); // A2/A1
    (Potential { terms: vec![(1.0, alpha), (r, beta)] }, lam, alpha, beta, r)
}

/// BCT with c/a = t (conventional a = 1): rows (1,0,0), (0,1,0), (1/2,1/2,t/2), scaled to covolume one.
/// t = 1: BCC; t = sqrt2: FCC; t = 2^{1/4}: m.c.c.
fn bct(t: f64) -> M3 {
    let mut x = unit_basis(&[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.5, 0.5, t / 2.0]]);
    lll(&mut x);
    x
}

fn mismatch(nl: &[f64], t: f64) -> f64 {
    let r = norm_list(&bct(t), NNORM);
    nl.iter().zip(r.iter()).map(|(a, b)| ((a - b) / b).abs()).fold(0.0, f64::max)
}

/// Class of a lattice: FCC, BCC, BCT (1 < c/a < sqrt2), BCTx (BCT with c/a outside [1, sqrt2]), other.
/// Returns (class, c/a if BCT-like, mismatch of the BCT fit, aut order).
fn class_of(x: &M3) -> (&'static str, f64, f64, usize) {
    let name = classify(x, 1e-6);
    if name == "FCC" {
        return ("FCC", 2f64.sqrt(), 0.0, 48);
    }
    if name == "BCC" {
        return ("BCC", 1.0, 0.0, 48);
    }
    let aut = aut_order(x, 1e-7);
    if aut != 16 {
        return ("other", f64::NAN, f64::NAN, aut);
    }
    let nl = norm_list(x, NNORM);
    // geometric scan of t in [0.3, 3.3], then golden refinement around the best scan point
    let n = 600;
    let (lo, hi) = (0.3f64.ln(), 3.3f64.ln());
    let ts: Vec<f64> = (0..=n).map(|i| (lo + (hi - lo) * i as f64 / n as f64).exp()).collect();
    let mut best = (f64::INFINITY, 0usize);
    for (i, &t) in ts.iter().enumerate() {
        let m = mismatch(&nl, t);
        if m < best.0 {
            best = (m, i);
        }
    }
    let (mut a, mut b) = (ts[best.1.saturating_sub(1)], ts[(best.1 + 1).min(n)]);
    let g = (5f64.sqrt() - 1.0) / 2.0;
    for _ in 0..80 {
        let c = b - g * (b - a);
        let d = a + g * (b - a);
        if mismatch(&nl, c) < mismatch(&nl, d) {
            b = d;
        } else {
            a = c;
        }
    }
    let t = 0.5 * (a + b);
    let m = mismatch(&nl, t);
    if m > 1e-6 {
        return ("other", f64::NAN, m, aut);
    }
    let cls = if t > 1.0 && t < 2f64.sqrt() { "BCT" } else { "BCTx" };
    (cls, t, m, aut)
}

/// Minimum of V on the Bain arc, tau = (c/a)^2 in [1, 2]: grid of 201 then golden refinement. Returns (tau, V).
fn arc_min(pot: &Potential) -> (f64, f64) {
    let f = |tau: f64| value(&bct(tau.sqrt()), pot);
    let n = 200;
    let mut best = (f64::INFINITY, 0usize);
    for i in 0..=n {
        let v = f(1.0 + i as f64 / n as f64);
        if v < best.0 {
            best = (v, i);
        }
    }
    let (mut a, mut b) = (1.0 + (best.1.saturating_sub(1)) as f64 / n as f64, 1.0 + ((best.1 + 1).min(n)) as f64 / n as f64);
    let g = (5f64.sqrt() - 1.0) / 2.0;
    for _ in 0..60 {
        let c = b - g * (b - a);
        let d = a + g * (b - a);
        if f(c) < f(d) {
            b = d;
        } else {
            a = c;
        }
    }
    let tau = 0.5 * (a + b);
    let v = f(tau);
    if v < best.0 { (tau, v) } else { (1.0 + best.1 as f64 / n as f64, best.0) }
}

struct Found {
    x: M3,
    v: f64,
    grad_rel: f64,
    hess_min: f64,
    hits: usize,
}

struct PointOut {
    json: String,
    class: &'static str,
}

fn arr(v: &[f64]) -> String {
    format!("[{}]", v.iter().map(|x| format!("{:.17e}", x)).collect::<Vec<_>>().join(","))
}

fn solve_point(a: f64, x: f64, y: f64, nrand: usize, seed: u64, gauss: bool) -> PointOut {
    let t0 = std::time::Instant::now();
    let (pot, lam, alpha, beta, r) = potential(a, x, y);
    let (tau_arc, v_arc) = arc_min(&pot);
    let mut starts: Vec<M3> = vec![basis_of(&gram_fcc1()), basis_of(&gram_bcc1()), basis_of(&gram_mcc()), bct(tau_arc.sqrt())];
    let mut rng = Rng::new(seed);
    for _ in 0..nrand {
        starts.push(if gauss { random_gauss_basis(&mut rng, 0.45) } else { basis_of(&random_reduced_gram(&mut rng)) });
    }
    let mut found: Vec<(Vec<f64>, Found)> = Vec::new();
    let mut nfail = 0;
    for (k, x0) in starts.iter().enumerate() {
        let m = minimize(x0, &pot, 1e-11, 300);
        if !m.converged || !m.v.is_finite() {
            nfail += 1;
            continue;
        }
        let nl = norm_list(&m.x, NNORM);
        let hit = if k >= 4 { 1 } else { 0 };
        match found.iter_mut().find(|(n, _)| n.iter().zip(nl.iter()).all(|(p, q)| ((p - q) / q).abs() < 1e-6)) {
            Some((_, f)) => {
                f.hits += hit;
                if m.grad_rel < f.grad_rel {
                    f.x = m.x;
                    f.v = m.v;
                    f.grad_rel = m.grad_rel;
                    f.hess_min = m.hess_eig[0];
                }
            }
            None => found.push((nl, Found { x: m.x, v: m.v, grad_rel: m.grad_rel, hess_min: m.hess_eig[0], hits: hit })),
        }
    }
    found.sort_by(|p, q| p.1.v.partial_cmp(&q.1.v).unwrap());
    let refs: Vec<f64> = [gram_fcc1(), gram_bcc1(), gram_mcc()].iter().map(|g| value(&basis_of(g), &pot)).collect();
    let best = &found[0].1;
    let (cls, t, mis, aut) = class_of(&best.x);
    let (ncls, nmargin) = if found.len() > 1 {
        let (c2, _, _, _) = class_of(&found[1].1.x);
        (c2, (found[1].1.v - best.v) / best.v)
    } else {
        ("none", f64::NAN)
    };
    let g = gram(&best.x);
    let json = format!(
        "{{\"a\":{a},\"x\":{x:.10},\"y\":{y:.10},\"lam\":{lam:.17e},\"alpha\":{alpha:.17e},\"beta\":{beta:.17e},\"A2A1\":{r:.17e},\
\"nrand\":{nrand},\"seed\":{seed},\"sampler\":\"{}\",\"class\":\"{cls}\",\"ca\":{t:.12},\"fit\":{mis:.2e},\"aut\":{aut},\"V\":{:.17e},\
\"grad_rel\":{:.2e},\"hess_min\":{:.6e},\"hits\":{},\"nmin\":{},\"next\":\"{ncls}\",\"margin\":{nmargin:.6e},\"nfail\":{nfail},\
\"VFCC\":{:.17e},\"VBCC\":{:.17e},\"Vmcc\":{:.17e},\"tau_arc\":{tau_arc:.12},\"Varc\":{v_arc:.17e},\"gram\":{},\"secs\":{:.3}}}",
        if gauss { "gauss" } else { "reduced" },
        best.v, best.grad_rel, best.hess_min, best.hits, found.len(), refs[0], refs[1], refs[2],
        arr(&g.iter().flatten().cloned().collect::<Vec<_>>()), t0.elapsed().as_secs_f64()
    )
    .replace("NaN", "null");
    PointOut { json, class: cls }
}

fn out(path: &str) -> std::fs::File {
    std::fs::OpenOptions::new().create(true).append(true).open(path).unwrap()
}

fn rows(path: &str, a: f64, nx: usize, ny: usize, nrand: usize, seed: u64) {
    let prev = std::fs::read_to_string(path).unwrap_or_default();
    for iy in 0..ny {
        let tag = format!("\"kind\":\"rowdone\",\"a\":{a},\"iy\":{iy},");
        if prev.contains(&tag) {
            continue;
        }
        let t0 = std::time::Instant::now();
        let y = -2.0 + 4.0 * iy as f64 / (ny - 1) as f64;
        let mut lines = Vec::new();
        let mut cls = Vec::new();
        for ix in 0..nx {
            let x = -0.2 + 0.4 * ix as f64 / (nx - 1) as f64;
            let p = solve_point(a, x, y, nrand, seed + (iy * 1000 + ix) as u64, false);
            lines.push(format!("{{\"kind\":\"pt\",\"iy\":{iy},\"ix\":{ix},{}", &p.json[1..]));
            cls.push((x, p.class));
        }
        // every class change between grid neighbours (cl at xl, cr at xr) is bisected twice:
        //   edge A = end of the cl region (predicate class == cl), edge B = start of the cr region (predicate class == cr);
        // if the two edges are separated, the midpoint of the gap is solved and its class recorded (a phase narrower than
        // the grid step, hidden between two grid points, is found this way).
        let mut nb = 0;
        for i in 0..nx - 1 {
            let (xl, cl) = cls[i];
            let (xr, cr) = cls[i + 1];
            if cl == cr {
                continue;
            }
            let mut edge = |want: &'static str, from_left: bool, off: u64, lines: &mut Vec<String>| -> (f64, f64) {
                // returns (last x with class == want side, first x on the other side) ordered left-to-right as (lo, hi)
                let (mut lo, mut hi) = (xl, xr);
                for s in 0..BISECT_STEPS {
                    let m = 0.5 * (lo + hi);
                    let p = solve_point(a, m, y, nrand, seed + off + (iy * 100_000 + i * 100 + s) as u64, false);
                    lines.push(format!("{{\"kind\":\"bis\",\"iy\":{iy},\"i\":{i},{}", &p.json[1..]));
                    let is = p.class == want;
                    if from_left == is {
                        lo = m;
                    } else {
                        hi = m;
                    }
                }
                (lo, hi)
            };
            let (alo, ahi) = edge(cl, true, 7_000_000, &mut lines);
            let (blo, bhi) = edge(cr, false, 9_000_000, &mut lines);
            let (ea, eb) = (0.5 * (alo + ahi), 0.5 * (blo + bhi));
            let mid_class = if eb - ea > 2.0 * (xr - xl) / (1u64 << BISECT_STEPS) as f64 {
                let p = solve_point(a, 0.5 * (ea + eb), y, nrand, seed + 11_000_000 + (iy * 1000 + i) as u64, false);
                lines.push(format!("{{\"kind\":\"gap\",\"iy\":{iy},\"i\":{i},{}", &p.json[1..]));
                p.class
            } else {
                "none"
            };
            nb += 1;
            lines.push(format!("{{\"kind\":\"bnd\",\"a\":{a},\"iy\":{iy},\"y\":{y:.10},\"i\":{i},\"left\":\"{cl}\",\"right\":\"{cr}\",\"ea\":{ea:.10},\"eb\":{eb:.10},\"a_lo\":{alo:.10},\"a_hi\":{ahi:.10},\"b_lo\":{blo:.10},\"b_hi\":{bhi:.10},\"gap_class\":\"{mid_class}\"}}"));
        }
        lines.push(format!("{{\"kind\":\"rowdone\",\"a\":{a},\"iy\":{iy},\"y\":{y:.10},\"nbnd\":{nb},\"secs\":{:.2}}}", t0.elapsed().as_secs_f64()));
        let mut f = out(path);
        for l in lines {
            writeln!(f, "{l}").unwrap();
        }
    }
}

fn probe(path: &str, a: f64, nrand: usize, seed: u64, sampler: &str, pts: &str) {
    let mut f = out(path);
    for (k, s) in pts.split(',').enumerate() {
        let v: Vec<f64> = s.split(':').map(|t| t.parse().unwrap()).collect();
        let p = solve_point(a, v[0], v[1], nrand, seed + k as u64, sampler == "gauss");
        writeln!(f, "{{\"kind\":\"probe\",{}", &p.json[1..]).unwrap();
    }
}

fn strained(x: &M3, eps: f64, k: usize) -> M3 {
    let mut t = [0.0; 5];
    t[k] = eps;
    step(x, &t)
}

fn classtest() {
    let mut bad = 0;
    let mut check = |name: &str, x: &M3, want: &str| {
        let (c, t, m, aut) = class_of(x);
        let ok = c == want;
        if !ok {
            bad += 1;
        }
        println!("{}", format!("{{\"control\":\"{name}\",\"want\":\"{want}\",\"got\":\"{c}\",\"ca\":{t:.10},\"fit\":{m:.2e},\"aut\":{aut},\"ok\":{ok}}}").replace("NaN", "null"));
    };
    let fcc = basis_of(&gram_fcc1());
    let bcc = basis_of(&gram_bcc1());
    check("FCC exact", &fcc, "FCC");
    check("BCC exact", &bcc, "BCC");
    check("mcc exact", &basis_of(&gram_mcc()), "BCT");
    check("BCT c/a=1.2", &bct(1.2), "BCT");
    check("BCT c/a=1.0001 (near BCC, not BCC)", &bct(1.0001), "BCT");
    check("BCT c/a=1.6 (outside arc)", &bct(1.6), "BCTx");
    check("BCT c/a=0.8 (outside arc)", &bct(0.8), "BCTx");
    // Bain strain E1 of FCC/BCC gives a BCT lattice close to the endpoint: classified BCT or BCTx by c/a, never FCC/BCC
    // Bain strain along a CUBIC axis of FCC (conventional basis, z compressed by 1e-3): BCT with c/a = sqrt2 (1 - 1e-3)
    let mut fb = unit_basis(&[[0.0, 0.5, 0.5 * (1.0 - 1e-3)], [0.5, 0.0, 0.5 * (1.0 - 1e-3)], [0.5, 0.5, 0.0]]);
    lll(&mut fb);
    check("FCC + cubic-axis Bain strain 1e-3 (c/a < sqrt2)", &fb, "BCT");
    // the same strain in the opposite direction gives c/a > sqrt2 (off the arc)
    let mut fb2 = unit_basis(&[[0.0, 0.5, 0.5 * (1.0 + 1e-3)], [0.5, 0.0, 0.5 * (1.0 + 1e-3)], [0.5, 0.5, 0.0]]);
    lll(&mut fb2);
    check("FCC + cubic-axis Bain strain -1e-3 (c/a > sqrt2)", &fb2, "BCTx");
    // E1 in the Cholesky frame of FCC is NOT a cubic-axis strain (dev error 1 in LOG): generic, must be "other"
    check("FCC + E1 strain 1e-3 in the Cholesky frame", &strained(&fcc, -1e-3, 0), "other");
    // generic strains break tetragonal symmetry: must be "other"
    check("FCC + shear 1e-3", &strained(&fcc, 1e-3, 2), "other");
    check("BCC + shear 1e-3", &strained(&bcc, 1e-3, 3), "other");
    check("orthorhombic", &unit_basis(&[[1.0, 0.0, 0.0], [0.0, 1.3, 0.0], [0.0, 0.0, 0.8]]), "other");
    check("simple tetragonal c/a=1.3", &unit_basis(&[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.3]]), "other");
    check("simple cubic", &unit_basis(&[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]), "other");
    // the BCT built by bct() at t = 1 and sqrt2 must be recognised as BCC and FCC
    check("bct(1) = BCC", &bct(1.0), "BCC");
    check("bct(sqrt2) = FCC", &bct(2f64.sqrt()), "FCC");
    check("bct(2^(1/4)) = mcc", &bct(2f64.powf(0.25)), "BCT");
    println!("{{\"classtest_failures\":{bad}}}");
    let _ = PI;
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let p = |i: usize| a[i].parse::<f64>().unwrap();
    match a.get(1).map(|s| s.as_str()) {
        Some("point") => {
            let g = a.get(7).map(|s| s == "gauss").unwrap_or(false);
            println!("{}", solve_point(p(2), p(3), p(4), p(5) as usize, p(6) as u64, g).json)
        }
        Some("rows") => rows(&a[2], p(3), p(4) as usize, p(5) as usize, p(6) as usize, p(7) as u64),
        Some("probe") => probe(&a[2], p(3), p(4) as usize, p(5) as u64, &a[6], &a[7]),
        Some("classtest") => classtest(),
        _ => eprintln!("usage: see source header"),
    }
}
