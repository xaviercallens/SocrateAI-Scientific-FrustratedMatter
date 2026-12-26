//! Track B: the Bohr torus function of the rock-salt sum. Float search (tier X). Written with AI assistance.
//! F(sigma, chi) = sum_{n<=N} c_n n^(-sigma) chi(n), c_n = (-1)^n r_3(n), chi completely multiplicative, |chi(p)| = 1.
use std::f64::consts::PI;
use std::io::Write;

pub fn r3_table(n: usize) -> Vec<u32> {
    let m = (n as f64).sqrt() as usize + 1;
    let mut r2 = vec![0u32; n + 1];
    for a in 0..=m { let a2 = a * a; if a2 > n { break; } let wa = if a == 0 { 1 } else { 2 };
        for b in 0..=m { let s = a2 + b * b; if s > n { break; } r2[s] += wa * if b == 0 { 1 } else { 2 }; } }
    let mut r3 = vec![0u32; n + 1];
    for k in 0..=m { let k2 = k * k; if k2 > n { break; } let wk = if k == 0 { 1 } else { 2 };
        for i in k2..=n { r3[i] += wk * r2[i - k2]; } }
    r3
}
pub fn spf_table(n: usize) -> Vec<u32> {
    let mut spf = vec![0u32; n + 1];
    for i in 2..=n { if spf[i] == 0 { let mut j = i; while j <= n { if spf[j] == 0 { spf[j] = i as u32; } j += i; } } }
    spf
}
/// rigorous-form tail bound sum_{n>N} r_3(n) n^(-sigma) (cube argument, delta = sqrt(3)/2); float evaluation here
pub fn tail(n: usize, sigma: f64) -> f64 {
    let d = 3f64.sqrt() / 2.0; let u0 = (n as f64).sqrt() - 2.0 * d;
    4.0 * PI * (1.0 + d / u0).powi(2) * u0.powf(3.0 - 2.0 * sigma) / (2.0 * sigma - 3.0)
}
#[derive(Clone)]
struct St { n: usize, c: Vec<f64>, spf: Vec<u32>, primes: Vec<u32>, w: Vec<f64>, er: Vec<f64>, ei: Vec<f64>, zr: Vec<f64>, zi: Vec<f64>, pidx: Vec<u32> }
impl St {
    fn new(c: Vec<f64>, spf: Vec<u32>) -> St {
        let n = c.len() - 1; let mut primes = vec![]; let mut pidx = vec![0u32; n + 1];
        for i in 2..=n { if spf[i] as usize == i { pidx[i] = primes.len() as u32; primes.push(i as u32); } }
        let np = primes.len();
        St { n, c, spf, primes, w: vec![0.0; n + 1], er: vec![1.0; n + 1], ei: vec![0.0; n + 1], zr: vec![1.0; np], zi: vec![0.0; np], pidx }
    }
    fn set_sigma(&mut self, s: f64) { for i in 1..=self.n { self.w[i] = if self.c[i] != 0.0 { self.c[i] * (i as f64).powf(-s) } else { 0.0 }; } }
    fn rebuild(&mut self) { // chi(n) from chi(p)
        for i in 2..=self.n { let p = self.spf[i] as usize; let q = i / p; let j = self.pidx[p] as usize;
            let (a, b) = (self.er[q], self.ei[q]); let (x, y) = (self.zr[j], self.zi[j]);
            let (r, im) = (a * x - b * y, a * y + b * x); let nn = (r * r + im * im).sqrt(); self.er[i] = r / nn; self.ei[i] = im / nn; }
    }
    fn f(&self) -> (f64, f64) { let (mut a, mut b) = (0.0, 0.0); for i in 1..=self.n { a += self.w[i] * self.er[i]; b += self.w[i] * self.ei[i]; } (a, b) }
    /// one coordinate step on prime index j; returns new F
    fn step(&mut self, j: usize, f: (f64, f64)) -> (f64, f64) {
        let p = self.primes[j] as usize; let n = self.n;
        let mut sr = [0.0f64; 40]; let mut si = [0.0f64; 40]; let mut kmax = 0usize;
        let mut m = p; while m <= n { if self.w[m] != 0.0 { let mut k = 0; let mut q = m; while q % p == 0 { q /= p; k += 1; } sr[k] += self.w[m] * self.er[m]; si[k] += self.w[m] * self.ei[m]; if k > kmax { kmax = k; } } m += p; }
        if kmax == 0 { return f; }
        let (mut s0r, mut s0i) = f; for k in 1..=kmax { s0r -= sr[k]; s0i -= si[k]; }
        let val = |d: f64| -> (f64, f64) { let (mut a, mut b) = (s0r, s0i); for k in 1..=kmax { let (cs, sn) = ((k as f64 * d).cos(), (k as f64 * d).sin()); a += sr[k] * cs + si[k] * sn; b += si[k] * cs - sr[k] * sn; } (a, b) };
        let ab = |d: f64| -> f64 { let (a, b) = val(d); a * a + b * b };
        let best;
        if kmax == 1 { let n0 = (s0r * s0r + s0i * s0i).sqrt(); let n1 = (sr[1] * sr[1] + si[1] * si[1]).sqrt(); if n1 == 0.0 { return f; }
            // want S1 * u = -(n1/n0) S0, u = e^{-i d}
            if n0 == 0.0 { return f; }
            let (tr, ti) = (-s0r / n0, -s0i / n0); let (ur, ui) = ((tr * sr[1] + ti * si[1]) / n1, (ti * sr[1] - tr * si[1]) / n1); best = -(ui.atan2(ur));
        } else { let g = 360usize; let mut bd = 0.0; let mut bv = ab(0.0);
            for t in 1..g { let d = 2.0 * PI * t as f64 / g as f64; let v = ab(d); if v < bv { bv = v; bd = d; } }
            let (mut lo, mut hi) = (bd - 2.0 * PI / g as f64, bd + 2.0 * PI / g as f64);
            for _ in 0..60 { let m1 = lo + (hi - lo) / 3.0; let m2 = hi - (hi - lo) / 3.0; if ab(m1) < ab(m2) { hi = m2; } else { lo = m1; } }
            let d = 0.5 * (lo + hi); best = if ab(d) <= ab(0.0) { d } else { 0.0 }; }
        if best == 0.0 { return f; }
        let (cs, sn) = (best.cos(), best.sin()); // u = e^{-i best} = cs - i sn
        let (x, y) = (self.zr[j], self.zi[j]); self.zr[j] = x * cs + y * sn; self.zi[j] = y * cs - x * sn;
        let mut m = p; while m <= n { let mut k = 0; let mut q = m; while q % p == 0 { q /= p; k += 1; }
            let (ck, sk) = ((k as f64 * best).cos(), (k as f64 * best).sin()); let (a, b) = (self.er[m], self.ei[m]); self.er[m] = a * ck + b * sk; self.ei[m] = b * ck - a * sk; m += p; }
        val(best)
    }
    /// minimise |F| at the current sigma; returns final |F| and number of sweeps
    fn minimise(&mut self, maxsweep: usize, tol: f64) -> (f64, usize) {
        let maxsweep = maxsweep * envf("BOHR_SWEEPMUL", 1.0) as usize; let stall = envf("BOHR_STALL", 1e-11);
        let mut prev = f64::INFINITY; let mut f = self.f();
        for s in 0..maxsweep { for j in 0..self.primes.len() { f = self.step(j, f); }
            f = self.f(); let mut a = (f.0 * f.0 + f.1 * f.1).sqrt(); if a < tol { return (a, s + 1); }
            if self.pair_solve(f) { f = self.f(); a = (f.0 * f.0 + f.1 * f.1).sqrt(); if a < tol { return (a, s + 1); } }
            if stall > 0.0 && prev - a < stall { return (a, s + 1); } prev = a; }
        (prev, maxsweep)
    }
    /// exact two-prime solve: primes p, q > sqrt(N) (no common multiple <= N, first powers only); true if F was set to 0
    fn pair_solve(&mut self, f: (f64, f64)) -> bool {
        let n = self.n; let mut s: Vec<(usize, f64, f64)> = vec![];
        for j in 0..self.primes.len() { if s.len() >= 3000 { break; } let p = self.primes[j] as usize; let (mut a, mut b) = (0.0, 0.0); let mut single = true; let mut m = p;
            while m <= n { if self.w[m] != 0.0 { if (m / p) % p == 0 { single = false; break; } a += self.w[m] * self.er[m]; b += self.w[m] * self.ei[m]; } m += p; }
            if single && (a != 0.0 || b != 0.0) { s.push((j, a, b)); } }
        for i in 0..s.len() { for k in (i + 1)..s.len().min(i + 40) { let (ja, ar, ai) = s[i]; let (jb, br, bi) = s[k]; if (self.primes[ja] as usize) * (self.primes[jb] as usize) <= n { continue; }
            let (rr, ri) = (f.0 - ar - br, f.1 - ai - bi); let (na, nb, nr) = ((ar * ar + ai * ai).sqrt(), (br * br + bi * bi).sqrt(), (rr * rr + ri * ri).sqrt());
            if nr > na + nb || nr < (na - nb).abs() || nr == 0.0 { continue; }
            let phi = (-ri).atan2(-rr); let ca = ((na * na + nr * nr - nb * nb) / (2.0 * na * nr)).clamp(-1.0, 1.0); let al = ca.acos();
            let (tar, tai) = (na * (phi + al).cos(), na * (phi + al).sin()); let (tbr, tbi) = (-rr - tar, -ri - tai);
            for (j, cr, ci, tr, ti) in [(ja, ar, ai, tar, tai), (jb, br, bi, tbr, tbi)] { let d = cr * cr + ci * ci; let (ur, ui) = ((tr * cr + ti * ci) / d, (ti * cr - tr * ci) / d); let nu = (ur * ur + ui * ui).sqrt(); let (ur, ui) = (ur / nu, ui / nu);
                let (x, y) = (self.zr[j], self.zi[j]); self.zr[j] = x * ur - y * ui; self.zi[j] = x * ui + y * ur; let p = self.primes[j] as usize; let mut m = p; while m <= n { let (a, b) = (self.er[m], self.ei[m]); self.er[m] = a * ur - b * ui; self.ei[m] = a * ui + b * ur; m += p; } }
            return true; } }
        false
    }
    /// track H: value of F if the phase of prime j is rotated by d (chi(p) -> chi(p) e^{-i d}); no change of state
    fn trial(&self, j: usize, d: f64, f: (f64, f64)) -> (f64, f64) {
        let p = self.primes[j] as usize; let n = self.n; let (mut a, mut b) = f; let (c1, s1) = (d.cos(), d.sin()); let (mut x1, mut y1) = (0.0, 0.0); let mut m = p; let mut q = 1usize;
        while m <= n { let wm = self.w[m]; if wm != 0.0 { if q % p != 0 { x1 += wm * self.er[m]; y1 += wm * self.ei[m]; } else { let mut k = 1; let mut t = q; while t % p == 0 { t /= p; k += 1; } let (x, y) = (wm * self.er[m], wm * self.ei[m]);
                let (cs, sn) = ((k as f64 * d).cos(), (k as f64 * d).sin()); a += x * cs + y * sn - x; b += y * cs - x * sn - y; } } m += p; q += 1; }
        a += x1 * c1 + y1 * s1 - x1; b += y1 * c1 - x1 * s1 - y1; (a, b) }
    fn rotate(&mut self, j: usize, d: f64) { let p = self.primes[j] as usize; let n = self.n; let (cs, sn) = (d.cos(), d.sin()); let (x, y) = (self.zr[j], self.zi[j]); self.zr[j] = x * cs + y * sn; self.zi[j] = y * cs - x * sn;
        let mut m = p; let mut q = 1usize; while m <= n { let (ck, sk) = if q % p != 0 { (cs, sn) } else { let mut k = 1; let mut t = q; while t % p == 0 { t /= p; k += 1; } ((k as f64 * d).cos(), (k as f64 * d).sin()) }; let (a, b) = (self.er[m], self.ei[m]); self.er[m] = a * ck + b * sk; self.ei[m] = b * ck - a * sk; m += p; q += 1; } }
    fn fprime2(&self) -> f64 { let (mut a, mut b) = (0.0, 0.0); for i in 2..=self.n { let l = (i as f64).ln(); a += self.w[i] * l * self.er[i]; b += self.w[i] * l * self.ei[i]; } a * a + b * b }
    fn theta(&self, j: usize) -> f64 { let t = -(self.zi[j].atan2(self.zr[j])); if t < 0.0 { t + 2.0 * PI } else { t } }
}
/// coefficient table; lattice chosen by the environment variable BOHR_LATTICE: unset or "nacl" (rock salt, (-1)^n r_3(n)), "sc" (r_3(n)), "fcc" (r_3(2n)). Added for track C.
fn rock_salt(n: usize) -> (Vec<f64>, Vec<u32>) { let lat = std::env::var("BOHR_LATTICE").unwrap_or("nacl".into());
    let c: Vec<f64> = match lat.as_str() { "nacl" => { let r3 = r3_table(n); (0..=n).map(|i| if i % 2 == 0 { r3[i] as f64 } else { -(r3[i] as f64) }).collect() }
        "sc" => { let r3 = r3_table(n); (0..=n).map(|i| r3[i] as f64).collect() }
        "fcc" => { let r3 = r3_table(2 * n); (0..=n).map(|i| r3[2 * i] as f64).collect() }
        "dh" => { let tau = -(2.0 + (10.0 - 2.0 * 5f64.sqrt()).sqrt()) / (5f64.sqrt() - 1.0); (0..=n).map(|i| match i % 5 { 1 => 1.0, 2 => tau, 3 => -tau, 4 => -1.0, _ => 0.0 }).collect() }
        "toy" => { let mut c = vec![0.0; n + 1]; c[1] = 1.0; c[2] = 0.9; c[3] = 0.8; if n >= 5 { c[5] = 0.5; } c }
        _ => panic!("unknown BOHR_LATTICE") }; (c, spf_table(n)) }
fn envf(k: &str, d: f64) -> f64 { std::env::var(k).ok().and_then(|v| v.parse().ok()).unwrap_or(d) }
/// largest sigma (bisection, warm start) at which the minimiser reaches |F| < tol from the given start
fn sup_sigma(st: &mut St, lo0: f64, hi0: f64, steps: usize, maxsweep: usize, tol: f64) -> (f64, St) {
    st.set_sigma(lo0); st.rebuild(); let (a, _) = st.minimise(maxsweep, tol); if a >= tol { return (f64::NAN, st.clone()); }
    let (mut lo, mut hi) = (lo0, hi0); let mut good = st.clone();
    for _ in 0..steps { let mid = 0.5 * (lo + hi); let mut t = good.clone(); t.set_sigma(mid); let (a, _) = t.minimise(maxsweep, tol); if a < tol { lo = mid; good = t; } else { hi = mid; } }
    (lo, good)
}
/// parse a Python float.hex() string exactly
fn hexf(s: &str) -> f64 { let neg = s.starts_with('-'); let s = s.trim_start_matches('-').trim_start_matches("0x"); let (mant, ex) = s.split_once('p').unwrap(); let e: i32 = ex.parse().unwrap();
    let (ip, fp) = mant.split_once('.').unwrap_or((mant, "")); let mut v = u64::from_str_radix(ip, 16).unwrap() as f64; let mut sc = 1.0 / 16.0; for ch in fp.chars() { v += ch.to_digit(16).unwrap() as f64 * sc; sc /= 16.0; }
    let r = v * 2f64.powi(e); if neg { -r } else { r } }
fn main() {
    let a: Vec<String> = std::env::args().collect(); let mode = a.get(1).map(|s| s.as_str()).unwrap_or("");
    match mode {
        "k1" => { let n = 2000; let r3 = r3_table(n); let m = 45i64; let mut bf = vec![0u32; n + 1];
            for x in -m..=m { for y in -m..=m { for z in -m..=m { let s = (x * x + y * y + z * z) as usize; if s <= n { bf[s] += 1; } } } }
            let bad = (1..=n).filter(|&i| bf[i] != r3[i]).count(); println!("K1 r_3(1..6) = {:?}; mismatches against brute force for n <= {}: {} -> {}", &r3[1..7], n, bad, if bad == 0 && r3[1..7] == [6, 12, 8, 6, 24, 24] { "PASS" } else { "FAIL" }); if bad != 0 { std::process::exit(1); } }
        "dumpc" => { let n: usize = a[2].parse().unwrap(); let (c, _) = rock_salt(n); for i in 1..=n { println!("{} {:.17e}", i, c[i]); } }
        "k1c" => { let n = 2000usize; let (c, _) = rock_salt(n); let lat = std::env::var("BOHR_LATTICE").unwrap_or("nacl".into()); let m = 64i64; let mut bf = vec![0f64; n + 1];
            for x in -m..=m { for y in -m..=m { for z in -m..=m { let s = (x * x + y * y + z * z) as usize; match lat.as_str() { "fcc" => { if s % 2 == 0 && s / 2 <= n { bf[s / 2] += 1.0; } } "sc" => { if s <= n { bf[s] += 1.0; } } _ => { if s <= n { bf[s] += if s % 2 == 0 { 1.0 } else { -1.0 }; } } } } } }
            let bad = (1..=n).filter(|&i| bf[i] != c[i]).count(); println!("K1 lattice {}: first coefficients {:?}; mismatches against brute force for n <= {}: {} -> {}", lat, &c[1..4], n, bad, if bad == 0 { "PASS" } else { "FAIL" }); if bad != 0 { std::process::exit(1); } }
        "k4s" => { let n: usize = a[2].parse().unwrap(); let sg: f64 = a[3].parse().unwrap(); let (c, spf) = rock_salt(n); let mut worst = f64::INFINITY;
            for s in 0..8 { let mut st = St::new(c.clone(), spf.clone()); for j in 0..3 { let th = 2.0 * PI * ((s * (j + 3) * 7 + j) % 8) as f64 / 8.0; st.zr[j] = th.cos(); st.zi[j] = -th.sin(); } st.set_sigma(sg); st.rebuild(); let (v, _) = st.minimise(300, 1e-9); if v < worst { worst = v; } }
            println!("K3 N = {}: least |F| reached at sigma = {} over 8 starts = {:.6e} -> {}", n, sg, worst, if worst > 1e-9 { "PASS" } else { "FAIL" }); if worst <= 1e-9 { std::process::exit(1); } }
        "dens" => { // track H, subset simulation of P(|F_sigma| < r) over uniform phases: bohr dens N sigma M thin rfinal seed
            let n: usize = a[2].parse().unwrap(); let sg: f64 = a[3].parse().unwrap(); let mm: usize = a[4].parse().unwrap(); let thin: usize = a[5].parse().unwrap(); let rfin0: f64 = a[6].parse().unwrap(); let mut seed: u64 = a[7].parse::<u64>().unwrap().wrapping_mul(0x9E3779B97F4A7C15) | 1;
            let mut rnd = move || -> f64 { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; (seed >> 11) as f64 / (1u64 << 53) as f64 };
            let (c, spf) = rock_salt(n); let mut st = St::new(c, spf); st.set_sigma(sg); let np = st.primes.len(); let p0 = 0.1f64;
            let sens: Vec<f64> = (0..np).map(|j| { let p = st.primes[j] as usize; let mut t = 0.0; let mut m = p; while m <= n { t += st.w[m].abs() * { let mut k = 0; let mut q = m; while q % p == 0 { q /= p; k += 1; } k as f64 }; m += p; } t }).collect();
            let set = |st: &mut St, ph: &Vec<f64>| { for j in 0..np { st.zr[j] = ph[j].cos(); st.zi[j] = -ph[j].sin(); } st.rebuild(); };
            // level 0: plain Monte Carlo
            let mut pop: Vec<(f64, Vec<f64>)> = Vec::with_capacity(mm); for _ in 0..mm { let ph: Vec<f64> = (0..np).map(|_| 2.0 * PI * rnd()).collect(); set(&mut st, &ph); let f = st.f(); pop.push(((f.0 * f.0 + f.1 * f.1).sqrt(), ph)); }
            let mean0 = pop.iter().map(|x| x.0).sum::<f64>() / mm as f64; let rfin = if rfin0 < 0.0 { (-rfin0 * mean0).max(0.01) } else { rfin0 }; let (mut prevthr, mut stall) = (f64::INFINITY, 0usize); println!("# dens N = {} sigma = {} lattice = {} M = {} thin = {} r_final = {} ; mean |F| at level 0 = {:.5}", n, sg, std::env::var("BOHR_LATTICE").unwrap_or("nacl".into()), mm, thin, rfin, mean0);
            let mut logp = 0.0f64; let mut kap: Vec<f64> = vec![1.0; np]; let maxlev: usize = std::env::var("BOHR_MAXLEVEL").ok().and_then(|v| v.parse().ok()).unwrap_or(2000); let mut level = 0usize;
            loop { pop.sort_by(|x, y| x.0.partial_cmp(&y.0).unwrap()); let nseed = ((mm as f64) * p0).round() as usize; let thr = pop[nseed].0;
                if thr > prevthr * 0.999 { stall += 1; } else { stall = 0; } prevthr = thr; if stall >= 5 { println!("STALL sigma = {} N = {} level = {} : the threshold no longer decreases ({:.6e}); |F| < {} not reached; log10 P at the stall <= {:.4}", sg, n, level, thr, rfin, logp); break; }
                if level >= maxlev && thr > rfin { println!("CAP sigma = {} N = {} level = {} : level cap reached with threshold {:.6e} > r = {}; log10 P(|F| < threshold) = {:.4}", sg, n, level, thr, rfin, logp); break; }
                if thr <= rfin { let cnt = pop.iter().filter(|x| x.0 < rfin).count(); let lp = logp + ((cnt.max(1)) as f64 / mm as f64).log10();
                    let mut f2 = 0.0; let mut k2 = 0usize; for x in pop.iter().filter(|x| x.0 < rfin) { set(&mut st, &x.1); f2 += st.fprime2(); k2 += 1; } let ef2 = if k2 > 0 { f2 / k2 as f64 } else { f64::NAN };
                    let dens = 10f64.powf(lp) / (PI * rfin * rfin) * ef2; println!("FINAL sigma = {} N = {} level = {} : log10 P(|F| < {}) = {:.4} (samples below: {}), E[|F'|^2 | |F| < r] = {:.5}, log10 rho = {:.4}", sg, n, level, rfin, lp, cnt, ef2, dens.log10()); break; }
                logp += (nseed as f64 / mm as f64).log10(); level += 1; let per = mm / nseed; let mut newpop: Vec<(f64, Vec<f64>)> = Vec::with_capacity(mm); let (mut acc, mut tot) = (0u64, 0u64); let mut accj = vec![0u32; np]; let mut totj = vec![0u32; np];
                for sidx in 0..nseed { let mut ph = pop[sidx].1.clone(); set(&mut st, &ph); let mut f = st.f();
                    for rep in 0..per { if rep > 0 { for _ in 0..thin { for j in 0..np { let step = (kap[j] * thr / sens[j].max(1e-300)).min(PI); let d = step * (2.0 * rnd() - 1.0); let g = st.trial(j, d, f); tot += 1; totj[j] += 1;
                                if g.0 * g.0 + g.1 * g.1 < thr * thr { st.rotate(j, d); ph[j] += d; f = g; acc += 1; accj[j] += 1; } } f = st.f(); } }
                        newpop.push(((f.0 * f.0 + f.1 * f.1).sqrt(), ph.clone())); } }
                let ar = acc as f64 / tot.max(1) as f64; for j in 0..np { let aj = accj[j] as f64 / totj[j].max(1) as f64; if aj < 0.2 { kap[j] *= 0.6; } else if aj > 0.5 && kap[j] * thr / sens[j].max(1e-300) < PI { kap[j] *= 1.6; } }
                let a4: Vec<String> = (0..4.min(np)).map(|j| format!("{:.2}", accj[j] as f64 / totj[j].max(1) as f64)).collect(); let kappa = a4.join("/");
                println!("level {:4} threshold {:.6e} log10 P = {:.4} acceptance {:.3} (primes 2/3/5/7: {})", level, thr, logp, ar, kappa); pop = newpop; } }
        "mc" => { // plain Monte Carlo count of |F_sigma| < r: bohr mc N sigma K r seed
            let n: usize = a[2].parse().unwrap(); let sg: f64 = a[3].parse().unwrap(); let kk: usize = a[4].parse().unwrap(); let r: f64 = a[5].parse().unwrap(); let mut seed: u64 = a[6].parse::<u64>().unwrap().wrapping_mul(0x9E3779B97F4A7C15) | 1;
            let mut rnd = move || -> f64 { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; (seed >> 11) as f64 / (1u64 << 53) as f64 };
            let (c, spf) = rock_salt(n); let mut st = St::new(c, spf); st.set_sigma(sg); let np = st.primes.len(); let mut cnt = 0u64;
            for _ in 0..kk { for j in 0..np { let t = 2.0 * PI * rnd(); st.zr[j] = t.cos(); st.zi[j] = -t.sin(); } st.rebuild(); let f = st.f(); if f.0 * f.0 + f.1 * f.1 < r * r { cnt += 1; } }
            let p = cnt as f64 / kk as f64; println!("MC sigma = {} N = {} K = {} r = {}: count {} P = {:.6e} log10 P = {:.4} standard error {:.2e}", sg, n, kk, r, cnt, p, p.log10(), (p * (1.0 - p) / kk as f64).sqrt()); }
        "k2" => { let (sg, t) = (1.75209738616538f64, 9.41645709877172f64);
            for &n in &[100000usize, 1000000] { let (c, spf) = rock_salt(n); let mut st = St::new(c, spf); for j in 0..st.primes.len() { let th = t * (st.primes[j] as f64).ln(); st.zr[j] = th.cos(); st.zi[j] = -th.sin(); }
                st.set_sigma(sg); st.rebuild(); let f = st.f(); let af = (f.0 * f.0 + f.1 * f.1).sqrt(); let tl = tail(n, sg); println!("K2 N = {}: |F_N| at the certified zero = {:.6e}, tail bound = {:.6e} -> {}", n, af, tl, if af <= tl { "PASS" } else { "FAIL" }); if af > tl { std::process::exit(1); } } }
        "k3" => { let mut c = vec![0.0; 6]; c[1] = 1.0; c[2] = 0.9; c[3] = 0.8; c[5] = 0.5; let mut st = St::new(c, spf_table(5));
            let (s, _) = sup_sigma(&mut st, 0.2, 3.0, 40, 500, 1e-12); let g = |x: f64| 0.9 * 2f64.powf(-x) + 0.8 * 3f64.powf(-x) + 0.5 * 5f64.powf(-x) - 1.0; let (mut lo, mut hi) = (0.0, 3.0); for _ in 0..80 { let m = 0.5 * (lo + hi); if g(m) > 0.0 { lo = m; } else { hi = m; } }
            println!("K3 toy: optimiser {:.8}, exact root {:.8} -> {}", s, lo, if (s - lo).abs() < 1e-6 { "PASS" } else { "FAIL" }); if (s - lo).abs() >= 1e-6 { std::process::exit(1); } }
        "k4" => { let n: usize = a[2].parse().unwrap(); let (c, spf) = rock_salt(n); let mut worst = f64::INFINITY;
            for s in 0..8 { let mut st = St::new(c.clone(), spf.clone()); for j in 0..3 { let th = 2.0 * PI * ((s * (j + 3) * 7 + j) % 8) as f64 / 8.0; st.zr[j] = th.cos(); st.zi[j] = -th.sin(); } st.set_sigma(2.30); st.rebuild(); let (v, _) = st.minimise(300, 1e-9); if v < worst { worst = v; } }
            println!("K4 N = {}: least |F| reached at sigma = 2.30 over 8 starts = {:.6e} -> {}", n, worst, if worst > 1e-9 { "PASS" } else { "FAIL" }); if worst <= 1e-9 { std::process::exit(1); } }
        "opt" => { let n: usize = a[2].parse().unwrap(); let g: usize = a[3].parse().unwrap(); let nth: usize = a[4].parse().unwrap(); let out = a[5].clone(); let steps: usize = a.get(6).map(|s| s.parse().unwrap()).unwrap_or(14);
            let (c, spf) = rock_salt(n); let base = St::new(c, spf); let starts: Vec<(usize, usize, usize)> = (0..g * g * g).map(|i| (i % g, (i / g) % g, i / (g * g))).collect();
            let res = std::sync::Mutex::new(Vec::<(f64, usize, Vec<f64>, Vec<f64>, Vec<f64>)>::new()); let next = std::sync::atomic::AtomicUsize::new(0);
            std::thread::scope(|sc| { for _ in 0..nth { sc.spawn(|| loop { let i = next.fetch_add(1, std::sync::atomic::Ordering::SeqCst); if i >= starts.len() { break; }
                let mut st = base.clone(); let s = starts[i]; for (j, v) in [s.0, s.1, s.2].iter().enumerate() { let th = 2.0 * PI * (*v as f64) / g as f64; st.zr[j] = th.cos(); st.zi[j] = -th.sin(); }
                let (sig, good) = sup_sigma(&mut st, envf("BOHR_LO", 1.80), envf("BOHR_HI", 2.30), steps, 400, 1e-9); let th: Vec<f64> = (0..10.min(good.primes.len())).map(|j| good.theta(j) / (2.0 * PI)).collect();
                eprintln!("start {} ({},{},{}): sigma_opt = {:.6}", i, s.0, s.1, s.2, sig); res.lock().unwrap().push((sig, i, th, good.zr.clone(), good.zi.clone())); }); } });
            let mut r = res.into_inner().unwrap(); r.sort_by(|x, y| { let k = |v: f64| if v.is_nan() { f64::NEG_INFINITY } else { v }; k(y.0).total_cmp(&k(x.0)).then(x.1.cmp(&y.1)) });
            let ok = r.iter().filter(|x| !x.0.is_nan()).count(); println!("N = {}, starts = {}, reached a zero at the lower end of the bracket ({}): {}", n, r.len(), envf("BOHR_LO", 1.80), ok);
            let mut sorted: Vec<f64> = r.iter().filter(|x| !x.0.is_nan()).map(|x| x.0).collect(); sorted.sort_by(|a, b| b.partial_cmp(a).unwrap());
            println!("sigma_opt: best {:.6}, 10th {:.6}, median {:.6}, worst {:.6}", sorted[0], sorted[9.min(sorted.len() - 1)], sorted[sorted.len() / 2], sorted[sorted.len() - 1]);
            for x in r.iter().take(12) { println!("start {:4}  sigma_opt {:.6}  theta_p/2pi (p = 2,3,5,7,11,13,17,19,23,29): {}", x.1, x.0, x.2.iter().map(|t| format!("{:.4}", t)).collect::<Vec<_>>().join(" ")); }
            let b = r.iter().find(|x| !x.0.is_nan()).unwrap(); let mut fo = std::io::BufWriter::new(std::fs::File::create(format!("{}_best_phases.txt", out)).unwrap());
            writeln!(fo, "# N = {} sigma_opt = {:.8} ; lines: prime theta/(2 pi), chi(p) = exp(-i theta)", n, b.0).unwrap();
            for j in 0..base.primes.len() { let t = -(b.4[j].atan2(b.3[j])); let t = if t < 0.0 { t + 2.0 * PI } else { t }; writeln!(fo, "{} {:.17}", base.primes[j], t / (2.0 * PI)).unwrap(); } }
        "refine" => { // refine from a phase file at another N: bohr refine N phasefile out [steps]
            let n: usize = a[2].parse().unwrap(); let (c, spf) = rock_salt(n); let mut st = St::new(c, spf); let txt = std::fs::read_to_string(&a[3]).unwrap();
            for l in txt.lines() { if l.starts_with('#') { continue; } let mut it = l.split_whitespace(); let p: usize = it.next().unwrap().parse().unwrap(); let t: f64 = it.next().unwrap().parse().unwrap(); if p <= n { let j = st.pidx[p] as usize; let th = 2.0 * PI * t; st.zr[j] = th.cos(); st.zi[j] = -th.sin(); } }
            let steps: usize = a.get(5).map(|s| s.parse().unwrap()).unwrap_or(16); let lo: f64 = a.get(6).map(|s| s.parse().unwrap()).unwrap_or(1.80); let hi: f64 = a.get(7).map(|s| s.parse().unwrap()).unwrap_or(2.30); let (sig, good) = sup_sigma(&mut st, lo, hi, steps, 600, 1e-9);
            println!("refine N = {}: sigma_opt = {:.7}; tail bound at sigma_opt = {:.4e}", n, sig, tail(n, sig)); let mut fo = std::io::BufWriter::new(std::fs::File::create(format!("{}_best_phases.txt", a[4])).unwrap());
            writeln!(fo, "# N = {} sigma_opt = {:.8} ; lines: prime theta/(2 pi), chi(p) = exp(-i theta)", n, sig).unwrap(); for j in 0..good.primes.len() { writeln!(fo, "{} {:.17}", good.primes[j], good.theta(j) / (2.0 * PI)).unwrap(); } }
        "coeffs" => { let n: usize = a[2].parse().unwrap(); let r3 = r3_table(n); let mut fo = std::io::BufWriter::new(std::fs::File::create(&a[3]).unwrap()); for i in 1..=n { writeln!(fo, "{}", r3[i]).unwrap(); } }
        "eval" => { let n: usize = a[2].parse().unwrap(); let (c, spf) = rock_salt(n); let mut st = St::new(c, spf); let txt = std::fs::read_to_string(&a[3]).unwrap(); let (sg, t): (f64, f64) = (a[4].parse().unwrap(), a[5].parse().unwrap());
            for l in txt.lines() { if l.starts_with('#') { continue; } let mut it = l.split_whitespace(); let p: usize = it.next().unwrap().parse().unwrap(); let x: f64 = it.next().unwrap().parse().unwrap(); if p <= n { let j = st.pidx[p] as usize; let th = 2.0 * PI * x + t * (p as f64).ln(); st.zr[j] = th.cos(); st.zi[j] = -th.sin(); } }
            for j in 0..st.primes.len() { if st.zr[j] == 1.0 && st.zi[j] == 0.0 { let th = t * (st.primes[j] as f64).ln(); st.zr[j] = th.cos(); st.zi[j] = -th.sin(); } }
            st.set_sigma(sg); st.rebuild(); let f = st.f(); println!("{:.15e} {:.15e}", f.0, f.1); }
        "g3" => { // float feasibility of the grouped bound: bohr g3 N K0 sigma grid
            let n: usize = a[2].parse().unwrap(); let k0: usize = a[3].parse().unwrap(); let sg: f64 = a[4].parse().unwrap(); let g: usize = a[5].parse().unwrap();
            let r3 = r3_table(n); // decompose n = k * m, m 5-smooth, k coprime to 30
            let mut groups: std::collections::BTreeMap<usize, Vec<(f64, [u8; 3])>> = Default::default(); let mut constpart = 0.0; let mut plain = 0.0;
            for i in 1..=n { if r3[i] == 0 { continue; } let mut m = i; let mut e = [0u8; 3]; for (j, p) in [2usize, 3, 5].iter().enumerate() { while m % p == 0 { m /= p; e[j] += 1; } }
                let w = (if i % 2 == 0 { 1.0 } else { -1.0 }) * r3[i] as f64 * (i as f64).powf(-sg); if m > 1 { plain += w.abs(); }
                if m <= k0 { groups.entry(m).or_default().push((w, e)); } else { constpart += w.abs(); } }
            let nterms: usize = groups.values().map(|v| v.len()).sum(); let tl = tail(n, sg);
            let eval = |th: [f64; 3]| -> (f64, f64) { let mut tot = 0.0; let mut a1 = 0.0; for (k, v) in groups.iter() { let (mut x, mut y) = (0.0, 0.0); for (w, e) in v { let ph = e[0] as f64 * th[0] + e[1] as f64 * th[1] + e[2] as f64 * th[2]; x += w * ph.cos(); y -= w * ph.sin(); } let ab = (x * x + y * y).sqrt(); if *k == 1 { a1 = ab; } else { tot += ab; } } (a1 - tot - constpart, a1) };
            let mut best = (f64::INFINITY, [0.0; 3], 0.0);
            for i in 0..g { for j in 0..g { for l in 0..g { let th = [2.0 * PI * i as f64 / g as f64, 2.0 * PI * j as f64 / g as f64, 2.0 * PI * l as f64 / g as f64]; let (v, a1) = eval(th); if v < best.0 { best = (v, th, a1); } } } }
            let mut h = 2.0 * PI / g as f64; let mut th = best.1; let mut bv = best.0; // local pattern search
            while h > 1e-7 { let mut imp = false; for j in 0..3 { for sgn in [-1.0, 1.0] { let mut t2 = th; t2[j] += sgn * h; let (v, _) = eval(t2); if v < bv { bv = v; th = t2; imp = true; } } } if !imp { h *= 0.5; } }
            let (_, a1) = eval(th);
            println!("sigma = {:.4} N = {} K0 = {} grouped terms = {} : min over theta of |A| - sum|B_k| - const = {:+.6} (|A| = {:.4}, const part = {:.4}, plain non-smooth sum = {:.4}), tail = {:.4}, margin = {:+.6}, argmin/2pi = {:.4} {:.4} {:.4}", sg, n, k0, nterms, bv, a1, constpart, plain, tl, bv - tl, th[0] / (2.0 * PI), th[1] / (2.0 * PI), th[2] / (2.0 * PI)); }
        "g3cert" => { // bohr g3cert STRIPFILE maxdepth [samplefile]: branch and bound on dyadic boxes of T^3, f64 with the rounding allowance of the file
            let txt = std::fs::read_to_string(&a[2]).unwrap(); let maxd: u32 = a[3].parse().unwrap(); let mut ls = txt.lines();
            let hd: Vec<&str> = ls.next().unwrap().split_whitespace().collect(); let q: u32 = hd[4].parse().unwrap(); let nt: usize = hd[5].parse().unwrap();
            let hx = |s: &str| -> f64 { hexf(s) }; let cs: Vec<f64> = ls.next().unwrap().split_whitespace().map(hx).collect();
            let (c, e, t, delta, lip) = (cs[0], cs[1], cs[2], cs[3], [cs[4], cs[5], cs[6]]); let slack = c + e + t + delta;
            let mut groups: std::collections::BTreeMap<usize, Vec<(f64, [u64; 3])>> = Default::default();
            for _ in 0..nt { let v: Vec<&str> = ls.next().unwrap().split_whitespace().collect(); groups.entry(v[0].parse().unwrap()).or_default().push((hx(v[4]), [v[1].parse().unwrap(), v[2].parse().unwrap(), v[3].parse().unwrap()])); }
            let m = 1usize << q; let mut tc = vec![0.0; m]; let mut ts = vec![0.0; m]; for i in 0..m { let v: Vec<&str> = ls.next().unwrap().split_whitespace().collect(); tc[i] = hx(v[0]); ts[i] = hx(v[1]); }
            let gv: Vec<(usize, Vec<(f64, [u64; 3])>)> = groups.into_iter().collect(); let mask = (m - 1) as u64;
            // a box: per coordinate depth d_j and index i_j: centre (2 i_j + 1)/2^(d_j+1) of the circle, half-width pi/2^d_j
            let g_at = |ix: [u64; 3], dp: [u32; 3]| -> f64 { let a: Vec<u64> = (0..3).map(|j| (2 * ix[j] + 1) << (q - dp[j] - 1)).collect(); let mut tot = 0.0; let mut a1 = 0.0;
                for (k, v) in gv.iter() { let (mut x, mut y) = (0.0, 0.0); for (w, ex) in v { let id = ((ex[0] * a[0] + ex[1] * a[1] + ex[2] * a[2]) & mask) as usize; x += w * tc[id]; y += w * ts[id]; } let ab = (x * x + y * y).sqrt(); if *k == 1 { a1 = ab; } else { tot += ab; } } a1 - tot };
            let mut stack: Vec<([u64; 3], [u32; 3])> = vec![([0; 3], [0; 3])]; let (mut leaves, mut worst, mut fail) = (0u64, f64::INFINITY, 0u64); let mut vol = 0.0f64; let mut units: u64 = 0; let full: u64 = 1u64 << (3 * q); let mut sample: Vec<String> = vec![];
            while let Some((ix, dp)) = stack.pop() { let h: Vec<f64> = (0..3).map(|j| PI / (1u64 << dp[j]) as f64 * 1.0000001).collect(); let var = lip[0] * h[0] + lip[1] * h[1] + lip[2] * h[2]; let lb = g_at(ix, dp) - var - slack;
                if lb > 0.0 { leaves += 1; units += 1u64 << (3 * q - dp[0] - dp[1] - dp[2]); vol += 1.0 / ((1u64 << dp[0]) as f64 * (1u64 << dp[1]) as f64 * (1u64 << dp[2]) as f64); if lb < worst { worst = lb; } if leaves % 997 == 1 && sample.len() < 400 { sample.push(format!("{} {} {} {} {} {} {:e}", ix[0], ix[1], ix[2], dp[0], dp[1], dp[2], lb)); } continue; }
                let j = (0..3).max_by(|&x, &y| (lip[x] * h[x]).partial_cmp(&(lip[y] * h[y])).unwrap()).unwrap();
                if dp[j] + 1 >= maxd.min(q) || leaves > 200_000_000 { fail += 1; eprintln!("undecided box {:?} {:?} lb {:e}", ix, dp, lb); break; }
                let mut i1 = ix; let mut d1 = dp; d1[j] += 1; i1[j] = 2 * ix[j]; stack.push((i1, d1)); i1[j] = 2 * ix[j] + 1; stack.push((i1, d1)); }
            println!("strip [{}, {}] N = {} K0 = {}: leaves {}, covered fraction of the torus {:.12}, undecided {}, least lower bound {:.6e}, slack C+E+T+delta = {:.6}, exact volume units {}/{} -> {}", hd[0], hd[1], hd[2], hd[3], leaves, vol, fail, worst, slack, units, full, if fail == 0 && units == full { "CERTIFIED" } else { "NOT CERTIFIED" });
            if let Some(f) = a.get(4) { std::fs::write(f, sample.join("\n") + "\n").unwrap(); } if fail != 0 || units != full { std::process::exit(1); } }
        "gs" => { // float estimate of the grouped bound with any set of branched primes: bohr gs N K0 sigma PHASEFILE nrand p1 p2 ...
            let n: usize = a[2].parse().unwrap(); let k0: usize = a[3].parse().unwrap(); let sg: f64 = a[4].parse().unwrap(); let nrand: usize = a[6].parse().unwrap(); let ps: Vec<usize> = a[7..].iter().map(|x| x.parse().unwrap()).collect(); let d = ps.len();
            let r3 = r3_table(n); let mut groups: std::collections::BTreeMap<usize, Vec<(f64, Vec<u8>)>> = Default::default(); let mut constpart = 0.0;
            for i in 1..=n { if r3[i] == 0 { continue; } let mut m = i; let mut e = vec![0u8; d]; for (j, p) in ps.iter().enumerate() { while m % p == 0 { m /= p; e[j] += 1; } }
                let w = (if i % 2 == 0 { 1.0 } else { -1.0 }) * r3[i] as f64 * (i as f64).powf(-sg); if m <= k0 { groups.entry(m).or_default().push((w, e)); } else { constpart += w.abs(); } }
            let gv: Vec<(usize, Vec<(f64, Vec<u8>)>)> = groups.into_iter().collect(); let tl = tail(n, sg);
            let eval = |th: &Vec<f64>| -> f64 { let mut tot = 0.0; let mut a1 = 0.0; for (k, v) in gv.iter() { let (mut x, mut y) = (0.0, 0.0); for (w, e) in v { let mut ph = 0.0; for j in 0..d { ph += e[j] as f64 * th[j]; } x += w * ph.cos(); y -= w * ph.sin(); } let ab = (x * x + y * y).sqrt(); if *k == 1 { a1 = ab; } else { tot += ab; } } a1 - tot - constpart };
            let mut starts: Vec<Vec<f64>> = vec![]; let txt = std::fs::read_to_string(&a[5]).unwrap(); let mut st0 = vec![0.0; d];
            for l in txt.lines() { if l.starts_with('#') { continue; } let mut it = l.split_whitespace(); let p: usize = it.next().unwrap().parse().unwrap(); let t: f64 = it.next().unwrap().parse().unwrap(); if let Some(j) = ps.iter().position(|&q| q == p) { st0[j] = 2.0 * PI * t; } }
            starts.push(st0.clone()); starts.push(st0.iter().map(|x| -x).collect()); let mut seed = 88172645463325252u64;
            for _ in 0..nrand { let v: Vec<f64> = (0..d).map(|_| { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; 2.0 * PI * (seed >> 11) as f64 / (1u64 << 53) as f64 }).collect(); starts.push(v); }
            let mut best = f64::INFINITY; let mut bth = st0.clone(); let mut vals = vec![];
            for st in starts.iter() { let mut th = st.clone(); let mut bv = eval(&th); let mut h = 0.3; while h > 1e-6 { let mut imp = false; for j in 0..d { for sgn in [-1.0, 1.0] { let mut t2 = th.clone(); t2[j] += sgn * h; let v = eval(&t2); if v < bv { bv = v; th = t2; imp = true; } } } if !imp { h *= 0.5; } } vals.push(bv); if bv < best { best = bv; bth = th; } }
            println!("sigma = {:.4} N = {} K0 = {} primes {:?}: least of |A| - sum|B_k| - const over {} local searches = {:+.6}, tail = {:.4}, margin = {:+.6}; from the optimiser's phases: {:+.6}; argmin/2pi = {}", sg, n, k0, ps, starts.len(), best, tl, best - tl, vals[0].min(vals[1]), bth.iter().map(|t| format!("{:.4}", (t / (2.0 * PI)).rem_euclid(1.0))).collect::<Vec<_>>().join(" ")); }
        _ => { eprintln!("usage: bohr k1 | k2 | k3 | k4 N | opt N grid threads out [steps] | refine N phasefile out [steps lo hi]"); std::process::exit(2); }
    }
}
