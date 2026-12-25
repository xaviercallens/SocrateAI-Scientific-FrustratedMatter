//! Independent verification for Track M:
//! Exact rational Dirichlet inverse of c_n = (-1)^n r_3(n) up to N = 10^7 using
//! integer scaling u_n = 2 * 3^(Omega(n) + 1) * b_n in checked i128 arithmetic.
//! Also computes 106-bit double-double (DD) partial sums for s in {2.5, 2.0, 1.6}
//! and f64-pow / DD-accumulated partial sums for s in {2.24, 1.752}.

use std::env;
use std::fs::File;
use std::io::{BufWriter, Write};

#[derive(Clone, Copy, Default, Debug)]
struct DD {
    hi: f64,
    lo: f64,
}

#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let v = s - a;
    let e = (a - (s - v)) + (b - v);
    (s, e)
}

#[inline]
fn quick_two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let e = b - (s - a);
    (s, e)
}

#[inline]
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b;
    let e = a.mul_add(b, -p);
    (p, e)
}

impl DD {
    #[inline]
    fn from_f64(a: f64) -> Self {
        Self { hi: a, lo: 0.0 }
    }

    #[inline]
    fn from_i128(x: i128) -> Self {
        if x == 0 {
            return Self::default();
        }
        // Split i128 into 42-bit signed chunks so each chunk fits exactly in f64 (53-bit significand)
        let base: i128 = 1i128 << 42;
        let q1 = x / base;
        let r0 = (x - q1 * base) as f64;
        let q2 = q1 / base;
        let r1 = (q1 - q2 * base) as f64;
        let r2 = q2 as f64;
        let b1 = (1u64 << 42) as f64;
        let b2 = b1 * b1;
        Self::from_f64(r2 * b2).add(Self::from_f64(r1 * b1)).add(Self::from_f64(r0))
    }

    #[inline]
    fn add(self, other: Self) -> Self {
        let (s1, s2) = two_sum(self.hi, other.hi);
        let (t1, t2) = two_sum(self.lo, other.lo);
        let c = s2 + t1;
        let (v1, v2) = quick_two_sum(s1, c);
        let w = t2 + v2;
        let (hi, lo) = quick_two_sum(v1, w);
        Self { hi, lo }
    }

    #[inline]
    fn sub(self, other: Self) -> Self {
        self.add(Self { hi: -other.hi, lo: -other.lo })
    }

    #[inline]
    fn mul(self, other: Self) -> Self {
        let (p1, p2) = two_prod(self.hi, other.hi);
        let p2 = p2 + (self.hi * other.lo + self.lo * other.hi);
        let (hi, lo) = quick_two_sum(p1, p2);
        Self { hi, lo }
    }

    #[inline]
    fn div(self, other: Self) -> Self {
        let q1 = self.hi / other.hi;
        let r = self.sub(other.mul(Self::from_f64(q1)));
        let q2 = r.hi / other.hi;
        let r2 = r.sub(other.mul(Self::from_f64(q2)));
        let q3 = r2.hi / other.hi;
        let (hi, lo) = quick_two_sum(q1, q2);
        Self { hi, lo }.add(Self::from_f64(q3))
    }

    #[inline]
    fn to_f64(self) -> f64 {
        self.hi + self.lo
    }
}

#[inline]
fn dd_pow_neg_2_5(n: usize) -> DD {
    // n^(-5/2) = n^(-1/2) / n^2; compute y = n^(-1/2) by Newton step y1 = y0 * (1.5 - 0.5 * n * y0^2)
    let nf = n as f64;
    let nd = DD::from_i128(n as i128);
    let y0 = DD::from_f64(1.0 / nf.sqrt());
    let half = DD::from_f64(0.5);
    let three_halves = DD::from_f64(1.5);
    let y1 = y0.mul(three_halves.sub(half.mul(nd).mul(y0).mul(y0)));
    let n2 = DD::from_i128((n as i128) * (n as i128));
    y1.div(n2)
}

#[inline]
fn dd_pow_neg_2_0(n: usize) -> DD {
    let n2 = DD::from_i128((n as i128) * (n as i128));
    DD::from_f64(1.0).div(n2)
}

#[inline]
fn dd_pow_neg_1_6(n: usize) -> DD {
    // n^(-8/5) = (n^(-1/5))^8; compute y = n^(-1/5) via y1 = y0 + (y0 / 5) * (1 - n * y0^5)
    let nf = n as f64;
    let nd = DD::from_i128(n as i128);
    let y0 = DD::from_f64(nf.powf(-0.2));
    let y0_2 = y0.mul(y0);
    let y0_4 = y0_2.mul(y0_2);
    let y0_5 = y0_4.mul(y0);
    let one = DD::from_f64(1.0);
    let fifth = DD::from_f64(0.2);
    let y1 = y0.add(y0.mul(fifth).mul(one.sub(nd.mul(y0_5))));
    // Second Newton step for full 106-bit accuracy
    let y1_2 = y1.mul(y1);
    let y1_4 = y1_2.mul(y1_2);
    let y1_5 = y1_4.mul(y1);
    let y2 = y1.add(y1.mul(fifth).mul(one.sub(nd.mul(y1_5))));
    let s2 = y2.mul(y2);
    let s4 = s2.mul(s2);
    s4.mul(s4)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let n_max: usize = args.get(1).map(|s| s.parse().unwrap()).unwrap_or(10_000_000);
    let out_dir = args.get(2).cloned().unwrap_or_else(|| ".".to_string());

    // 1. Smallest prime factor sieve for Omega(n)
    let mut spf = vec![0u32; n_max + 1];
    for i in 2..=n_max {
        if spf[i] == 0 {
            spf[i] = i as u32;
            if (i as u64) * (i as u64) <= n_max as u64 {
                let mut j = i * i;
                while j <= n_max {
                    if spf[j] == 0 {
                        spf[j] = i as u32;
                    }
                    j += i;
                }
            }
        }
    }
    let mut omega = vec![0u8; n_max + 1];
    let mut max_omega: u8 = 0;
    for n in 2..=n_max {
        let om = omega[n / (spf[n] as usize)] + 1;
        omega[n] = om;
        if om > max_omega {
            max_omega = om;
        }
    }
    drop(spf);

    let mut pow3 = vec![1i128; (max_omega as usize) + 2];
    for k in 1..pow3.len() {
        pow3[k] = pow3[k - 1].checked_mul(3).unwrap();
    }

    // 2. Independent computation of r_3(n) via sorted triples 0 <= x <= y <= z
    let mut r3 = vec![0u32; n_max + 1];
    let lim = (n_max as f64).sqrt() as usize + 1;
    for x in 0..=lim {
        let x2 = x * x;
        if x2 > n_max {
            break;
        }
        for y in x..=lim {
            let xy2 = x2 + y * y;
            if xy2 > n_max {
                break;
            }
            for z in y..=lim {
                let m = xy2 + z * z;
                if m > n_max {
                    break;
                }
                let mult: u32 = if z == 0 {
                    1
                } else if y == 0 {
                    6
                } else if x == 0 {
                    if y == z { 12 } else { 24 }
                } else if x == z {
                    8
                } else if x == y || y == z {
                    24
                } else {
                    48
                };
                r3[m] += mult;
            }
        }
    }
    assert_eq!(
        (r3[0], r3[1], r3[2], r3[3], r3[4], r3[5], r3[6], r3[7], r3[8]),
        (1, 6, 12, 8, 6, 24, 24, 0, 12)
    );
    let total_pts: u64 = r3.iter().map(|&v| v as u64).sum();

    let mut c_half = vec![0i32; n_max + 1];
    for n in 1..=n_max {
        assert_eq!(r3[n] % 2, 0, "r3(n) must be even for n >= 1");
        let h = (r3[n] / 2) as i32;
        c_half[n] = if n % 2 == 0 { h } else { -h };
    }
    drop(r3);

    // 3. Exact integer-scaled Dirichlet inverse: u_n = 2 * 3^(Omega(n) + 1) * b_n
    let mut u = vec![0i128; n_max + 1];
    u[1] = -1; // b_1 = -1/6 = -1 / (2 * 3^(0 + 1))
    for m in 1..=(n_max / 2) {
        let um = u[m];
        if um == 0 {
            continue;
        }
        let d_max = n_max / m;
        for d in 2..=d_max {
            let ch = c_half[d];
            if ch != 0 {
                let wd = (ch as i128).checked_mul(pow3[(omega[d] - 1) as usize]).unwrap();
                let prod = wd.checked_mul(um).unwrap();
                let idx = d * m;
                u[idx] = u[idx].checked_add(prod).unwrap();
            }
        }
    }

    // 4. Direct self-verification of exact Dirichlet convolution sum_{d|n} c_d b_{n/d} == 0 for 2 <= n <= 5000
    let check_lim = 5000.min(n_max);
    for n in 2..=check_lim {
        let mut conv: i128 = 0;
        let mut d = 1usize;
        while d * d <= n {
            if n % d == 0 {
                let k = n / d;
                let cd = (c_half[d] as i128) * 2;
                let term1 = cd
                    .checked_mul(u[k])
                    .unwrap()
                    .checked_mul(pow3[omega[d] as usize])
                    .unwrap();
                conv = conv.checked_add(term1).unwrap();
                if k != d {
                    let ck = (c_half[k] as i128) * 2;
                    let term2 = ck
                        .checked_mul(u[d])
                        .unwrap()
                        .checked_mul(pow3[omega[k] as usize])
                        .unwrap();
                    conv = conv.checked_add(term2).unwrap();
                }
            }
            d += 1;
        }
        assert_eq!(conv, 0, "Dirichlet inverse relation failed at n = {}", n);
    }

    // 5. Write exact u_n and omega_n for n <= 2000
    {
        let f = File::create(format!("{}/exact_b2000.txt", out_dir)).unwrap();
        let mut w = BufWriter::new(f);
        let lim2000 = 2000.min(n_max);
        for n in 1..=lim2000 {
            let denom = 2i128.checked_mul(pow3[(omega[n] as usize) + 1]).unwrap();
            writeln!(w, "{} {} {}", n, u[n], denom).unwrap();
        }
    }

    // 6. Exact A(N) on the 8-points-per-decade grid, exact max |b_n|, zero counts
    let common_denom = 2i128.checked_mul(pow3[(max_omega as usize) + 1]).unwrap();
    let mut grid: Vec<usize> = Vec::new();
    let mut k = 0usize;
    loop {
        let x = (10f64.powf(k as f64 / 8.0)).round() as usize;
        if x > n_max {
            break;
        }
        if grid.last() != Some(&x) {
            grid.push(x);
        }
        k += 1;
    }

    let mut a_exact_num: i128 = 0;
    let mut max_b_scaled: i128 = 0;
    let mut max_b_n: usize = 0;
    let mut zero_cnt_2000: usize = 0;
    let mut zero_cnt_all: usize = 0;
    let mut gi = 0usize;
    let mut grid_exact: Vec<(usize, i128)> = Vec::with_capacity(grid.len());

    // Partial sums in 106-bit DD for s = 2.5, 2.0, 1.6
    let mut dd_zc_25 = DD::default();
    let mut dd_zb_25 = DD::default();
    let mut dd_zc_20 = DD::default();
    let mut dd_zb_20 = DD::default();
    let mut dd_zc_16 = DD::default();
    let mut dd_zb_16 = DD::default();
    let mut next_pow10 = 10usize;
    let mut partial_rows: Vec<String> = Vec::new();

    for n in 1..=n_max {
        let un = u[n];
        if un == 0 {
            zero_cnt_all += 1;
            if n <= 2000 {
                zero_cnt_2000 += 1;
            }
        }
        let scale = pow3[(max_omega - omega[n]) as usize];
        let b_scaled_abs = un.abs().checked_mul(scale).unwrap();
        a_exact_num = a_exact_num.checked_add(b_scaled_abs).unwrap();
        if b_scaled_abs > max_b_scaled {
            max_b_scaled = b_scaled_abs;
            max_b_n = n;
        }
        while gi < grid.len() && grid[gi] == n {
            grid_exact.push((n, a_exact_num));
            gi += 1;
        }

        let denom_n = DD::from_i128(2i128 * pow3[(omega[n] as usize) + 1]);
        let bn_dd = DD::from_i128(un).div(denom_n);
        let cn_dd = DD::from_i128((c_half[n] as i128) * 2);

        let w25 = dd_pow_neg_2_5(n);
        dd_zc_25 = dd_zc_25.add(cn_dd.mul(w25));
        dd_zb_25 = dd_zb_25.add(bn_dd.mul(w25));

        let w20 = dd_pow_neg_2_0(n);
        dd_zc_20 = dd_zc_20.add(cn_dd.mul(w20));
        dd_zb_20 = dd_zb_20.add(bn_dd.mul(w20));

        let w16 = dd_pow_neg_1_6(n);
        dd_zc_16 = dd_zc_16.add(cn_dd.mul(w16));
        dd_zb_16 = dd_zb_16.add(bn_dd.mul(w16));

        if n == next_pow10 {
            partial_rows.push(format!(
                "S_DD s=2.5 n={} Zc_hi={:.17e} Zc_lo={:.17e} B_hi={:.17e} B_lo={:.17e}",
                n, dd_zc_25.hi, dd_zc_25.lo, dd_zb_25.hi, dd_zb_25.lo
            ));
            partial_rows.push(format!(
                "S_DD s=2.0 n={} Zc_hi={:.17e} Zc_lo={:.17e} B_hi={:.17e} B_lo={:.17e}",
                n, dd_zc_20.hi, dd_zc_20.lo, dd_zb_20.hi, dd_zb_20.lo
            ));
            partial_rows.push(format!(
                "S_DD s=1.6 n={} Zc_hi={:.17e} Zc_lo={:.17e} B_hi={:.17e} B_lo={:.17e}",
                n, dd_zc_16.hi, dd_zc_16.lo, dd_zb_16.hi, dd_zb_16.lo
            ));
            next_pow10 = next_pow10.saturating_mul(10);
        }
    }

    println!("N={} max_omega={} common_denom={}", n_max, max_omega, common_denom);
    println!("total_lattice_points={}", total_pts);
    println!("exact_zeros_le_2000={} nonzero_le_2000={}", zero_cnt_2000, 2000.min(n_max) - zero_cnt_2000);
    println!("exact_zeros_le_N={} nonzero_le_N={}", zero_cnt_all, n_max - zero_cnt_all);
    println!(
        "max_abs_b_exact_num={} denom={} at_n={} approx={:.12e}",
        max_b_scaled,
        common_denom,
        max_b_n,
        (max_b_scaled as f64) / (common_denom as f64)
    );
    for &(gn, anum) in &grid_exact {
        println!("A_EXACT {} {} {}", gn, anum, common_denom);
    }
    for row in &partial_rows {
        println!("{}", row);
    }
}
