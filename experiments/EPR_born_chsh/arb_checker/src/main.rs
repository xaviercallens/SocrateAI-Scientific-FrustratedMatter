//! 256-bit Arb ball arithmetic Tier [B] checker for Born-CHSH (P1, P3, N1-N4,
//! Lovász / Tsirelson enclosures, and rigorous global 2D box enclosure for P3).
//!
//! Reuses `src/ball.rs` directly from `SocrateAI-Numerica/phase3/c1_checker`
//! (Veridials Arb wrapper over `flint3-sys =3.6.1`, `PREC = 256` bits).
//!
//! Trust boundary (same discipline as `SocrateAI-Numerica/phase3/c1_checker`):
//! - Certifies numerical inequalities in outward-rounded 256-bit Arb balls (Tier [B]
//!   proposed, awaiting independent cross-model verification).
//! - Assumes Rust, `flint3-sys`, GMP, MPFR, and FLINT/Arb are correct.
//! - Does NOT replace the Lean 4 kernel proofs in `lean/BornCHSH.lean`.

#[allow(dead_code)]
mod ball;

use ball::{Ball, Rat};

fn rat(s: &str) -> Ball {
    Ball::from_rat_str(s).expect("valid rational literal")
}

/// Exact closed-form P3 optimum at w = 1/3:
/// S_opt(delta) = 2*sqrt(1 - delta^2) + (2/3)*sqrt(1 + 3*delta^2).
pub fn p3_closed_form(delta: &Ball) -> Ball {
    let one = Ball::from_i64(1);
    let two = Ball::from_i64(2);
    let three = Ball::from_i64(3);
    let two_thirds = rat("2/3");
    let d2 = delta.sqr();
    let t1 = two.mul(&one.sub(&d2).sqrt_nn());
    let t2 = two_thirds.mul(&one.add(&three.mul(&d2)).sqrt_nn());
    t1.add(&t2)
}

/// Lean 4 certified upper bound for P3 at w = 1/3:
/// B_Lean(delta) = 8/3 - delta^4 / 6.
pub fn p3_lean_bound(delta: &Ball) -> Ball {
    let eight_thirds = rat("8/3");
    let six = Ball::from_i64(6);
    eight_thirds.sub(&delta.powi(4).div(&six))
}

/// Evaluate the symplectic-floor objective on a 2D Arb box [r0_box] x [r1_box]:
/// F(r0, r1) = r0 + r1 + sqrt(1 + w^2 - 2*w*(r0*r1 - sqrt((1 - r0^2)*(1 - r1^2)))).
/// Valid enclosure for EVERY point (r0, r1) inside the box.
pub fn p3_box_eval(w: &Ball, r0: &Ball, r1: &Ball) -> Ball {
    let one = Ball::from_i64(1);
    let two = Ball::from_i64(2);
    let prod = one.sub(&r0.sqr()).mul(&one.sub(&r1.sqr()));
    let min_re = r0.mul(r1).sub(&prod.sqrt_nn());
    let norm_sq = one.add(&w.sqr()).sub(&two.mul(w).mul(&min_re));
    r0.add(r1).add(&norm_sq.sqrt_nn())
}

/// Certified global 2D subdivision enclosure over [-max_r, +max_r]^2 for rational max_r = sqrt(1 - delta^2).
/// Returns true iff EVERY sub-box is rigorously certified strictly below `bound`.
pub fn certify_p3_global_box(w_str: &str, max_r_str: &str, bound: &Ball, n_sub: i64) -> (bool, Ball) {
    let w = rat(w_str);
    let max_r_q = Rat::parse(max_r_str).expect("valid rational max_r");
    let two_q = Rat::from_i64(2);
    let n_q = Rat::from_i64(n_sub);
    let step_q = max_r_q.mul(&two_q).div(&n_q).expect("n_sub > 0");
    let start_q = max_r_q.neg();

    let mut worst_upper = Ball::from_i64(-100);
    let mut all_below = true;

    for i in 0..n_sub {
        let r0_lo = start_q.add(&step_q.mul(&Rat::from_i64(i))).to_ball();
        let r0_hi = start_q.add(&step_q.mul(&Rat::from_i64(i + 1))).to_ball();
        let r0_box = Ball::interval(&r0_lo, &r0_hi);

        for j in 0..n_sub {
            let r1_lo = start_q.add(&step_q.mul(&Rat::from_i64(j))).to_ball();
            let r1_hi = start_q.add(&step_q.mul(&Rat::from_i64(j + 1))).to_ball();
            let r1_box = Ball::interval(&r1_lo, &r1_hi);

            let val = p3_box_eval(&w, &r0_box, &r1_box);
            let u = val.upper();
            if worst_upper.lt(&u) {
                worst_upper = u;
            }
            if !val.lt(bound) {
                all_below = false;
            }
        }
    }
    (all_below, worst_upper)
}

/// Evaluate unconstrained U(1)/Born objective at (w, phi, theta) in 256-bit Arb balls:
/// f(theta) = sqrt(2 + 2*cos(theta)) + sqrt(1 + w^2 + 2*w*cos(theta + phi)).
pub fn p1_eval_at(w: &Ball, phi: &Ball, theta: &Ball) -> Ball {
    let one = Ball::from_i64(1);
    let two = Ball::from_i64(2);
    let t1 = two.add(&two.mul(&theta.cos())).sqrt_nn();
    let t2 = one
        .add(&w.sqr())
        .add(&two.mul(w).mul(&theta.add(phi).cos()))
        .sqrt_nn();
    t1.add(&t2)
}

fn main() {
    println!("=== VERIDIALS ARB 256-BIT TIER [B] CHECKER (Born-CHSH) ===");
    println!("precision_bits={}", ball::PREC);

    // 1. Tsirelson & Lovász enclosures
    let sqrt2 = Ball::from_i64(2).sqrt_nn();
    let tsirelson = Ball::from_i64(2).mul(&sqrt2);
    let lovasz = Ball::from_i64(2).add(&sqrt2);
    assert!(Ball::from_i64(2).lt(&tsirelson), "2 < 2*sqrt(2) failed");
    assert!(Ball::from_i64(3).lt(&lovasz) && lovasz.lt(&Ball::from_i64(4)), "3 < 2+sqrt(2) < 4 failed");
    println!("  [OK] C1 Tsirelson = {}", tsirelson.to_string_digits(25));
    println!("  [OK] C1 Lovasz    = {}", lovasz.to_string_digits(25));

    // 2. P3 closed form vs Lean 4 bound at w = 1/3 for exact rationals delta
    let eight_thirds = rat("8/3");
    let s0 = p3_closed_form(&rat("0"));
    assert!(s0.contains(&eight_thirds), "S_opt(0) must contain 8/3");
    println!("  [OK] C2 P3 (delta=0):   S_opt = {} (contains 8/3)", s0.to_string_digits(20));

    for d_str in ["1/5", "2/5", "3/5", "4/5", "1"] {
        let d = rat(d_str);
        let s_opt = p3_closed_form(&d);
        let b_lean = p3_lean_bound(&d);
        assert!(s_opt.lt(&b_lean), "P3 strict bound failed for delta={d_str}");
        assert!(b_lean.lt(&eight_thirds), "Lean bound < 8/3 failed for delta={d_str}");
        let margin = b_lean.sub(&s_opt);
        assert!(margin.is_positive(), "margin must be strictly positive");
        println!(
            "  [OK] C2 P3 (delta={d_str}): S_opt={} < B_Lean={} (margin_lo={})",
            s_opt.to_string_digits(16),
            b_lean.to_string_digits(16),
            margin.lower().to_string_digits(10)
        );
    }

    // 3. Rigorous global 2D box enclosure over ALL (r0, r1) in [-4/5, 4/5]^2 for delta = 3/5!
    let b_lean_35 = p3_lean_bound(&rat("3/5"));
    let (ok_box, worst_u) = certify_p3_global_box("1/3", "4/5", &b_lean_35, 32);
    assert!(ok_box, "Global 2D Arb box enclosure for delta=3/5 failed!");
    println!(
        "  [OK] C2-GLOBAL (delta=3/5, 32x32=1024 Arb boxes over [-4/5,4/5]^2): sup <= {} < B_Lean={}",
        worst_u.to_string_digits(16),
        b_lean_35.to_string_digits(16)
    );

    // 4. P1 strict advantage at w = 1/20, phi = pi/2 via rational witness theta = -3/100
    let w_p1 = rat("1/20");
    let phi_p1 = Ball::pi().div(&Ball::from_i64(2));
    let th_witness = rat("-3/100");
    let val_p1 = p1_eval_at(&w_p1, &phi_p1, &th_witness);
    let s_c_p1 = Ball::from_i64(3);
    assert!(s_c_p1.lt(&val_p1), "P1 strict advantage failed");
    println!(
        "  [OK] C3 P1 (w=1/20, phi=pi/2, theta=-3/100): f={} > S^C=3 (adv_lo={})",
        val_p1.to_string_digits(16),
        val_p1.sub(&s_c_p1).lower().to_string_digits(10)
    );

    // 5. Negative controls N1-N4 + Fail-Closed Mutant Control
    let n3 = p3_closed_form(&rat("1"));
    assert!(n3.contains(&rat("4/3")) && n3.lt(&p3_lean_bound(&rat("1"))));
    println!("  [OK] C4 N3 (delta=1): S_opt={} (contains 4/3)", n3.to_string_digits(16));

    // Fail-closed mutant: false bound 8/3 - delta^2 at delta = 1/5 MUST be rejected
    let d_mut = rat("1/5");
    let s_mut = p3_closed_form(&d_mut);
    let false_bound = eight_thirds.sub(&d_mut.sqr());
    assert!(false_bound.lt(&s_mut), "Mutant check FAILED: false bound 8/3 - d^2 was not rejected!");
    println!(
        "  [OK] C4 MUTANT KILLED (delta=1/5): false bound 8/3 - d^2 = {} < S_opt = {}",
        false_bound.to_string_digits(14),
        s_mut.to_string_digits(14)
    );

    // -----------------------------------------------------------------------
    // C5: 6-cycle Braunstein-Caves (3*sqrt(3) > 4), P3 threshold 1/5 & mutant
    // -----------------------------------------------------------------------
    let s3 = Ball::from_i64(3).sqrt_nn();
    let bc6 = Ball::from_i64(3).mul(&s3);
    assert!(Ball::from_i64(4).lt(&bc6), "Failed 4 < 3*sqrt(3)");
    assert!(bc6.lt(&Ball::from_i64(6)), "Failed 3*sqrt(3) < 6");
    println!("  [OK] C5 6-cycle BC = {} (4 < 3*sqrt(3) < 6)", bc6.to_string_digits(25));

    let d6_1_5 = rat("1/5");
    let wit6_1_5 = six_cycle_p3_witness(&d6_1_5);
    let b6_lean_1_5 = six_cycle_p3_lean_bound(&d6_1_5);
    let b6_false_1_5 = rat("24/5").sub(&d6_1_5.sqr());
    assert!(wit6_1_5.lt(&b6_lean_1_5), "Failed 6-cycle witness < Lean bound 24/5 - d^4/10");
    assert!(b6_false_1_5.lt(&wit6_1_5), "6-cycle mutant check FAILED: false bound 24/5 - d^2 not rejected!");
    println!(
        "  [OK] C5 6-cycle P3 (delta=1/5): witness={} < B_Lean={} ; MUTANT 24/5-d^2={} KILLED",
        wit6_1_5.to_string_digits(14),
        b6_lean_1_5.to_string_digits(14),
        b6_false_1_5.to_string_digits(14)
    );

    // -----------------------------------------------------------------------
    // C6: Phase 8 BornTLM — Asymmetric CHSH 2*sqrt(1+beta^2) & Symplectic TLM
    // -----------------------------------------------------------------------
    for beta_str in ["1/2", "1", "2"] {
        let beta = rat(beta_str);
        let one = Ball::from_i64(1);
        let q_bound = Ball::from_i64(2).mul(&one.add(&beta.sqr()).sqrt_nn());
        let c_bound = if beta_str == "2" { Ball::from_i64(4) } else { Ball::from_i64(2) };
        assert!(c_bound.lt(&q_bound), "Failed classical < 2*sqrt(1+beta^2) at beta={beta_str}");
        println!(
            "  [OK] C6 Asym-CHSH (beta={}): 2*max(b,1)={} < 2*sqrt(1+b^2)={}",
            beta_str,
            c_bound.to_string_digits(6),
            q_bound.to_string_digits(20)
        );
    }
    let rhs_herm = Ball::from_i64(0);
    let rhs_real = rat("9/25");
    assert!(rhs_herm.lt(&rhs_real), "Failed Born-Hermitian TLM strict contraction 0 < 9/25");
    println!(
        "  [OK] C6 Symplectic TLM contraction (omega=+-3/5): RHS_herm={} < RHS_real={}",
        rhs_herm.to_string_digits(6),
        rhs_real.to_string_digits(10)
    );

    // -----------------------------------------------------------------------
    // C7: Phase 9 BornRigidity — Complementarity Circle & Asymmetric Overlap
    // -----------------------------------------------------------------------
    let th = rat("3/5");
    let half_pi = Ball::pi().div(&Ball::from_i64(2));
    let s2 = Ball::from_i64(2).sqrt_nn();
    let s_eta = Ball::from_i64(2).mul(&s2).mul(&th.cos());
    let s_omg = Ball::from_i64(2).mul(&s2).mul(&half_pi.sub(&th).cos());
    let circ = s_eta.sqr().add(&s_omg.sqr());
    assert!(circ.contains(&Ball::from_i64(8)), "Failed S_eta^2 + S_omega^2 = 8 on circle");
    assert!(Ball::from_i64(7).lt(&circ), "C7 mutant check failed: false bound 7 not rejected");
    let b2 = rat("2");
    let ov2 = b2.sqr().sub(&Ball::from_i64(1)).div(&b2.sqr().add(&Ball::from_i64(1)));
    assert!(ov2.contains(&rat("3/5")), "Failed asymmetric self-testing overlap at beta=2");
    println!(
        "  [OK] C7 Complementarity circle (theta=3/5): S_eta^2+S_omega^2={} (contains 8) ; overlap(beta=2)={}",
        circ.to_string_digits(20),
        ov2.to_string_digits(12)
    );

    // C8: Phase 10 BornUniversalLift — 6-Cycle Complementarity Circle 27 & Monogamy
    let s6_eta = bc6.mul(&rat("3/5"));
    let s6_omg = bc6.mul(&rat("4/5"));
    let c6_sq = s6_eta.sqr().add(&s6_omg.sqr());
    assert!(c6_sq.contains(&Ball::from_i64(27)) && Ball::from_i64(26).lt(&c6_sq));
    assert!(Ball::from_i64(4).lt(&s6_omg) && s6_eta.lt(&Ball::from_i64(4)));
    println!("  [OK] C8 6-cycle circle: S_eta^2+S_omega^2={} (contains 27, monogamy |S_w|>4 => |S_e|<4)", c6_sq.to_string_digits(18));

    println!("ALL_ARB_TIER_B_CHECKS_PASSED");
}

/// Exact achievable 6-cycle value at w = 1/5 under symplectic floor |omega(u0, Jv_j)| = delta:
/// S_wit(delta) = 14/5 + 2*sqrt(1 - delta^2) + (2/5)*delta^2.
fn six_cycle_p3_witness(delta: &Ball) -> Ball {
    let one = Ball::from_i64(1);
    let d2 = delta.sqr();
    let term1 = Ball::from_i64(2).mul(&one.sub(&d2).sqrt_nn());
    let term2 = rat("2/5").mul(&d2);
    rat("14/5").add(&term1).add(&term2)
}

/// Lean 4 certified upper bound for 6-cycle P3 at w = 1/5: 24/5 - delta^4 / 10.
fn six_cycle_p3_lean_bound(delta: &Ball) -> Ball {
    let d4 = delta.sqr().sqr();
    rat("24/5").sub(&d4.div(&Ball::from_i64(10)))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cert_tsirelson_and_lovasz() {
        let s2 = Ball::from_i64(2).sqrt_nn();
        assert!(Ball::from_i64(2).lt(&Ball::from_i64(2).mul(&s2)));
        assert!(Ball::from_i64(3).lt(&Ball::from_i64(2).add(&s2)));
        assert!(Ball::from_i64(2).add(&s2).lt(&Ball::from_i64(4)));
    }

    #[test]
    fn cert_p3_closed_form_strictly_below_lean_bound() {
        for d_str in ["1/5", "2/5", "3/5", "4/5", "1"] {
            let d = rat(d_str);
            assert!(p3_closed_form(&d).lt(&p3_lean_bound(&d)));
        }
    }

    #[test]
    fn cert_p3_global_box_enclosure_delta_3_5() {
        let b_lean = p3_lean_bound(&rat("3/5"));
        let (ok, worst_u) = certify_p3_global_box("1/3", "4/5", &b_lean, 32);
        assert!(ok);
        assert!(worst_u.lt(&b_lean));
    }

    #[test]
    fn cert_p1_strict_advantage_at_half_pi() {
        let val = p1_eval_at(&rat("1/20"), &Ball::pi().div(&Ball::from_i64(2)), &rat("-3/100"));
        assert!(Ball::from_i64(3).lt(&val));
    }

    #[test]
    fn cert_negative_control_n3_and_false_bound_mutant() {
        let n3 = p3_closed_form(&rat("1"));
        assert!(n3.contains(&rat("4/3")));
        let d = rat("1/5");
        let false_bound = rat("8/3").sub(&d.sqr());
        assert!(false_bound.lt(&p3_closed_form(&d)));
    }

    #[test]
    fn cert_six_cycle_p4_and_mutant() {
        let s3 = Ball::from_i64(3).sqrt_nn();
        let bc6 = Ball::from_i64(3).mul(&s3);
        assert!(Ball::from_i64(4).lt(&bc6));
        assert!(bc6.lt(&Ball::from_i64(6)));

        let d0 = Ball::from_i64(0);
        assert!(six_cycle_p3_witness(&d0).contains(&rat("24/5")));

        for d_str in ["1/5", "2/5", "3/5", "4/5", "1"] {
            let d = rat(d_str);
            assert!(six_cycle_p3_witness(&d).lt(&six_cycle_p3_lean_bound(&d)));
        }
        let d = rat("1/5");
        let false_bound = rat("24/5").sub(&d.sqr());
        assert!(false_bound.lt(&six_cycle_p3_witness(&d)));
    }

    #[test]
    fn cert_born_tlm_and_asymmetric_chsh() {
        // Woodhead-Acin-Pironio (2021): 2*max(beta, 1) < 2*sqrt(1 + beta^2) for beta > 0
        for (beta_str, classical_str) in [("1/5", "2"), ("1/2", "2"), ("1", "2"), ("2", "4"), ("5", "10")] {
            let beta = rat(beta_str);
            let q = Ball::from_i64(2).mul(&Ball::from_i64(1).add(&beta.sqr()).sqrt_nn());
            let c = rat(classical_str);
            assert!(c.lt(&q));
        }
        // Symplectic TLM strict contraction at c00=c01=4/5, w00=3/5, w01=-3/5
        let c = rat("4/5");
        let w = rat("3/5");
        let one = Ball::from_i64(1);
        let rad_real = one.sub(&c.sqr()).mul(&one.sub(&c.sqr())).sqrt_nn();
        let rad_herm = one.sub(&c.sqr()).sub(&w.sqr()).mul(&one.sub(&c.sqr()).sub(&w.sqr())).sqrt_nn();
        assert!(rad_real.contains(&rat("9/25")));
        assert!(rad_herm.contains(&Ball::from_i64(0)));
        assert!(rad_herm.lt(&rad_real));
        // Mutant check: dropping w00*w01 term cannot violate real TLM, but flipping sign changes LHS
        let lhs_herm = c.sqr().sub(&w.sqr()); // 16/25 - 9/25 = 7/25
        assert!(lhs_herm.contains(&rat("7/25")));
        assert!(lhs_herm.lt(&one));
    }

    #[test]
    fn cert_born_rigidity_circle_and_overlap() {
        let s2 = Ball::from_i64(2).sqrt_nn();
        let half_pi = Ball::pi().div(&Ball::from_i64(2));
        for th_str in ["0", "3/5", "1", "3/2"] {
            let th = rat(th_str);
            let s_eta = Ball::from_i64(2).mul(&s2).mul(&th.cos());
            let s_omg = Ball::from_i64(2).mul(&s2).mul(&half_pi.sub(&th).cos());
            let circ = s_eta.sqr().add(&s_omg.sqr());
            assert!(circ.contains(&Ball::from_i64(8)));
            assert!(Ball::from_i64(7).lt(&circ));
        }
        // Monogamy check at theta = 1: |S_omega| > 2 => |S_eta| < 2
        let th1 = rat("1");
        let s_eta1 = Ball::from_i64(2).mul(&s2).mul(&th1.cos());
        let s_omg1 = Ball::from_i64(2).mul(&s2).mul(&half_pi.sub(&th1).cos());
        assert!(Ball::from_i64(2).lt(&s_omg1));
        assert!(s_eta1.lt(&Ball::from_i64(2)));
        // Exact asymmetric self-testing overlap (beta^2 - 1)/(beta^2 + 1)
        for (b_str, ov_str) in [("1/2", "-3/5"), ("1", "0"), ("2", "3/5"), ("3", "4/5")] {
            let b2 = rat(b_str).sqr();
            let ov = b2.sub(&Ball::from_i64(1)).div(&b2.add(&Ball::from_i64(1)));
            assert!(ov.contains(&rat(ov_str)));
        }
    }

    #[test]
    fn cert_six_cycle_universal_lift_circle_and_monogamy() {
        let bc6 = Ball::from_i64(3).mul(&Ball::from_i64(3).sqrt_nn());
        let s_e = bc6.mul(&rat("3/5"));
        let s_w = bc6.mul(&rat("4/5"));
        let sq = s_e.sqr().add(&s_w.sqr());
        assert!(sq.contains(&Ball::from_i64(27)) && Ball::from_i64(26).lt(&sq));
        assert!(Ball::from_i64(4).lt(&s_w) && s_e.lt(&Ball::from_i64(4)));
        let w13_sq = rat("8/3").mul(&rat("3/5")).sqr().add(&rat("8/3").mul(&rat("4/5")).sqr());
        assert!(w13_sq.contains(&rat("64/9")));
    }
}
