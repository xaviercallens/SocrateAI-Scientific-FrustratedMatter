//! Thin safe wrapper over Arb balls (flint3-sys) and FLINT exact rationals. All arithmetic at PREC bits, outward rounded.

use flint3_sys::*;
use std::ffi::{CStr, CString};
use std::mem::MaybeUninit;

/// Working precision in bits (preregistered).
pub const PREC: slong = 256;

/// Owned Arb ball.
pub struct Ball(arb_struct);

impl Drop for Ball {
    fn drop(&mut self) {
        // SAFETY: initialised by arb_init in Ball::new, cleared exactly once.
        unsafe { arb_clear(&mut self.0) }
    }
}

impl Clone for Ball {
    fn clone(&self) -> Ball {
        let mut r = Ball::new();
        // SAFETY: both initialised.
        unsafe { arb_set(r.pm(), self.p()) };
        r
    }
}

impl Default for Ball {
    fn default() -> Ball {
        Ball::new()
    }
}

/// Exact rational (FLINT fmpq), used for exact time bookkeeping.
pub struct Rat(fmpq);

impl Drop for Rat {
    fn drop(&mut self) {
        // SAFETY: initialised in Rat::parse, cleared once.
        unsafe { fmpq_clear(&mut self.0) }
    }
}

impl Clone for Rat {
    fn clone(&self) -> Rat {
        let mut q = MaybeUninit::<fmpq>::uninit();
        // SAFETY: init then set from an initialised source.
        unsafe {
            fmpq_init(q.as_mut_ptr());
            fmpq_set(q.as_mut_ptr(), &self.0);
            Rat(q.assume_init())
        }
    }
}

impl Rat {
    /// Parse "n" or "n/d" (decimal) exactly; None on a malformed string or zero denominator.
    pub fn parse(s: &str) -> Option<Rat> {
        if let Some((_, den)) = s.split_once('/') {
            // FLINT's set_str does not reject a zero denominator (C1c: found by a test); reject it here.
            if den.trim_start_matches(['+', '-']).trim_start_matches('0').is_empty() {
                return None;
            }
        }
        let cs = CString::new(s).ok()?;
        let mut q = MaybeUninit::<fmpq>::uninit();
        // SAFETY: fmpq_init initialises; set_str returns 0 on success; clear on failure.
        unsafe {
            fmpq_init(q.as_mut_ptr());
            if fmpq_set_str(q.as_mut_ptr(), cs.as_ptr(), 10) != 0 {
                fmpq_clear(q.as_mut_ptr());
                return None;
            }
            fmpq_canonicalise(q.as_mut_ptr());
            Some(Rat(q.assume_init()))
        }
    }
    pub fn add(&self, o: &Rat) -> Rat {
        let mut q = MaybeUninit::<fmpq>::uninit();
        // SAFETY: result initialised before use.
        unsafe {
            fmpq_init(q.as_mut_ptr());
            fmpq_add(q.as_mut_ptr(), &self.0, &o.0);
            Rat(q.assume_init())
        }
    }
    fn bin(&self, o: &Rat, f: unsafe extern "C" fn(*mut fmpq, *const fmpq, *const fmpq)) -> Rat {
        let mut q = MaybeUninit::<fmpq>::uninit();
        // SAFETY: result initialised before use; operands initialised; f is a FLINT fmpq binary operation (result canonical).
        unsafe {
            fmpq_init(q.as_mut_ptr());
            f(q.as_mut_ptr(), &self.0, &o.0);
            Rat(q.assume_init())
        }
    }
    pub fn sub(&self, o: &Rat) -> Rat {
        self.bin(o, fmpq_sub)
    }
    pub fn mul(&self, o: &Rat) -> Rat {
        self.bin(o, fmpq_mul)
    }
    pub fn is_zero(&self) -> bool {
        // SAFETY: initialised.
        unsafe { fmpq_is_zero(&self.0) != 0 }
    }
    /// Sign: -1, 0, 1.
    pub fn sgn(&self) -> i32 {
        // SAFETY: initialised.
        unsafe { fmpq_sgn(&self.0) as i32 }
    }
    /// self / o, None if o == 0 (FLINT would abort).
    pub fn div(&self, o: &Rat) -> Option<Rat> {
        if o.is_zero() {
            return None;
        }
        Some(self.bin(o, fmpq_div))
    }
    pub fn neg(&self) -> Rat {
        let mut q = MaybeUninit::<fmpq>::uninit();
        // SAFETY: as in bin.
        unsafe {
            fmpq_init(q.as_mut_ptr());
            fmpq_neg(q.as_mut_ptr(), &self.0);
            Rat(q.assume_init())
        }
    }
    pub fn from_i64(v: i64) -> Rat {
        Rat::parse(&v.to_string()).expect("integer parses")
    }
    pub fn equal(&self, o: &Rat) -> bool {
        // SAFETY: both initialised.
        unsafe { fmpq_equal(&self.0, &o.0) != 0 }
    }
    /// Ball enclosing the rational (exact when representable in PREC bits).
    pub fn to_ball(&self) -> Ball {
        let mut r = Ball::new();
        // SAFETY: both initialised.
        unsafe { arb_set_fmpq(r.pm(), &self.0, PREC) };
        r
    }
}

impl Ball {
    pub fn new() -> Ball {
        let mut s = MaybeUninit::<arb_struct>::uninit();
        // SAFETY: arb_init initialises before assume_init.
        unsafe {
            arb_init(s.as_mut_ptr());
            Ball(s.assume_init())
        }
    }
    fn p(&self) -> *const arb_struct {
        &self.0 as *const arb_struct
    }
    fn pm(&mut self) -> *mut arb_struct {
        &mut self.0 as *mut arb_struct
    }
    pub fn from_i64(v: i64) -> Ball {
        let mut r = Ball::new();
        // SAFETY: initialised.
        unsafe { arb_set_si(r.pm(), v) };
        r
    }
    /// Ball enclosing the exact rational given as "n" or "n/d". Panics-free: None if malformed.
    pub fn from_rat_str(s: &str) -> Option<Ball> {
        Rat::parse(s).map(|q| q.to_ball())
    }
    /// Ball [mid -/+ rad] with exact rational mid and rad >= 0.
    pub fn from_mid_rad(mid: &str, rad: &str) -> Option<Ball> {
        let mut m = Ball::from_rat_str(mid)?;
        let r = Ball::from_rat_str(rad)?;
        m.add_error(&r.upper());
        Some(m)
    }
    pub fn add(&self, o: &Ball) -> Ball {
        let mut r = Ball::new();
        // SAFETY: operands initialised, result distinct.
        unsafe { arb_add(r.pm(), self.p(), o.p(), PREC) };
        r
    }
    pub fn sub(&self, o: &Ball) -> Ball {
        let mut r = Ball::new();
        // SAFETY: as above.
        unsafe { arb_sub(r.pm(), self.p(), o.p(), PREC) };
        r
    }
    pub fn mul(&self, o: &Ball) -> Ball {
        let mut r = Ball::new();
        // SAFETY: as above.
        unsafe { arb_mul(r.pm(), self.p(), o.p(), PREC) };
        r
    }
    /// Division; a divisor ball containing 0 gives a non-finite ball (every later check fails), never a wrong finite number.
    pub fn div(&self, o: &Ball) -> Ball {
        let mut r = Ball::new();
        // SAFETY: as above (Arb returns an indeterminate ball if the divisor contains 0).
        unsafe { arb_div(r.pm(), self.p(), o.p(), PREC) };
        r
    }
    pub fn scale_i64(&self, k: i64) -> Ball {
        self.mul(&Ball::from_i64(k))
    }
    pub fn neg(&self) -> Ball {
        let mut r = Ball::new();
        // SAFETY: as above.
        unsafe { arb_neg(r.pm(), self.p()) };
        r
    }
    pub fn exp(&self) -> Ball {
        let mut r = Ball::new();
        // SAFETY: as above.
        unsafe { arb_exp(r.pm(), self.p(), PREC) };
        r
    }
    /// exp(x) - 1, accurate relative to x near 0 (no cancellation).
    pub fn expm1(&self) -> Ball {
        let mut r = Ball::new();
        // SAFETY: as above.
        unsafe { arb_expm1(r.pm(), self.p(), PREC) };
        r
    }
    /// x^2, intersected with [0, inf) (a square is >= 0).
    pub fn sqr(&self) -> Ball {
        let mut r = Ball::new();
        // SAFETY: as above.
        unsafe { arb_sqr(r.pm(), self.p(), PREC) };
        r.nonneg()
    }
    /// Intersection with [0, inf): valid only when the true value is mathematically >= 0.
    pub fn nonneg(&self) -> Ball {
        let mut r = Ball::new();
        // SAFETY: initialised.
        unsafe { arb_nonnegative_part(r.pm(), self.p()) };
        r
    }
    /// sqrt of a quantity known mathematically to be >= 0 (a negative lower end is clipped to 0).
    pub fn sqrt_nn(&self) -> Ball {
        let n = self.nonneg();
        let mut r = Ball::new();
        // SAFETY: n is nonnegative.
        unsafe { arb_sqrt(r.pm(), n.p(), PREC) };
        r
    }
    /// Pow with unsigned integer exponent.
    pub fn powi(&self, e: u64) -> Ball {
        let mut r = Ball::new();
        // SAFETY: as above.
        unsafe { arb_pow_ui(r.pm(), self.p(), e, PREC) };
        r
    }
    /// Exact ball equal to a rigorous upper bound of this ball (radius 0).
    pub fn upper(&self) -> Ball {
        let mut r = Ball::new();
        // SAFETY: arf initialised/cleared locally.
        unsafe {
            let mut a = MaybeUninit::<arf_struct>::uninit();
            arf_init(a.as_mut_ptr());
            arb_get_ubound_arf(a.as_mut_ptr(), self.p(), PREC);
            arb_set_arf(r.pm(), a.as_ptr());
            arf_clear(a.as_mut_ptr());
        }
        r
    }
    /// Exact ball equal to a rigorous lower bound (radius 0).
    pub fn lower(&self) -> Ball {
        let mut r = Ball::new();
        // SAFETY: as above.
        unsafe {
            let mut a = MaybeUninit::<arf_struct>::uninit();
            arf_init(a.as_mut_ptr());
            arb_get_lbound_arf(a.as_mut_ptr(), self.p(), PREC);
            arb_set_arf(r.pm(), a.as_ptr());
            arf_clear(a.as_mut_ptr());
        }
        r
    }
    /// Radius as an exact upper-bounded ball.
    pub fn rad(&self) -> Ball {
        let mut r = Ball::new();
        // SAFETY: initialised.
        unsafe { arb_get_rad_arb(r.pm(), self.p()) };
        r
    }
    /// Midpoint as an exact ball.
    pub fn mid(&self) -> Ball {
        let mut r = Ball::new();
        // SAFETY: initialised.
        unsafe { arb_get_mid_arb(r.pm(), self.p()) };
        r
    }
    /// |x| as an upper bound ball: max(|lower|, |upper|) (exact ball).
    pub fn abs_upper(&self) -> Ball {
        let u = self.upper();
        let l = self.lower().neg();
        if l.sub(&u).is_positive() { l } else { u }
    }
    /// Add sup|err| to the radius.
    pub fn add_error(&mut self, err: &Ball) {
        // SAFETY: initialised.
        unsafe { arb_add_error(self.pm(), err.p()) };
    }
    /// Symmetric ball [-r, r] with r = |x| upper bound.
    pub fn sym(&self) -> Ball {
        let mut z = Ball::from_i64(0);
        z.add_error(&self.abs_upper());
        z
    }
    /// Union of two balls.
    pub fn union(&self, o: &Ball) -> Ball {
        let mut r = Ball::new();
        // SAFETY: initialised.
        unsafe { arb_union(r.pm(), self.p(), o.p(), PREC) };
        r
    }
    pub fn contains_zero(&self) -> bool {
        // SAFETY: initialised.
        unsafe { arb_contains_zero(self.p()) != 0 }
    }
    pub fn is_positive(&self) -> bool {
        // SAFETY: initialised.
        unsafe { arb_is_positive(self.p()) != 0 }
    }
    pub fn is_finite(&self) -> bool {
        // SAFETY: initialised.
        unsafe { arb_is_finite(self.p()) != 0 }
    }
    /// Certified a < b.
    pub fn lt(&self, o: &Ball) -> bool {
        o.sub(self).is_positive()
    }
    /// Certified a <= b (b - a has no negative element).
    pub fn le(&self, o: &Ball) -> bool {
        let d = o.sub(self);
        // SAFETY: initialised.
        d.is_finite() && unsafe { arb_contains_negative(d.p()) == 0 }
    }
    /// True iff `o` is entirely inside `self`.
    pub fn contains(&self, o: &Ball) -> bool {
        // SAFETY: initialised.
        unsafe { arb_contains(self.p(), o.p()) != 0 }
    }
    /// Midpoint converted to f64 (display only, never used in a decision).
    pub fn to_f64(&self) -> f64 {
        // SAFETY: initialised.
        unsafe { arf_get_d(&self.0.mid, 4 as _) }
    }
    /// Decimal "[mid +/- rad]" with `digits` digits.
    pub fn to_string_digits(&self, digits: i64) -> String {
        // SAFETY: arb_get_str returns a malloc'd string freed with flint_free.
        unsafe {
            let c = arb_get_str(self.p(), digits, 0);
            if c.is_null() {
                return String::from("<null>");
            }
            let s = CStr::from_ptr(c).to_string_lossy().into_owned();
            flint_free(c as *mut _);
            s
        }
    }
    /// Rigorous 256-bit enclosure of pi.
    pub fn pi() -> Ball {
        let mut r = Ball::new();
        // SAFETY: initialised.
        unsafe { arb_const_pi(r.pm(), PREC) };
        r
    }
    /// Rigorous 256-bit enclosure of cos(self).
    pub fn cos(&self) -> Ball {
        let mut r = Ball::new();
        // SAFETY: initialised.
        unsafe { arb_cos(r.pm(), self.p(), PREC) };
        r
    }
    /// Rigorous enclosure of the closed interval [lo, hi] (lo <= hi).
    pub fn interval(lo: &Ball, hi: &Ball) -> Ball {
        lo.union(hi)
    }
}
