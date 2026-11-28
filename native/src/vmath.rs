//! Multi-register f64 lanes on AVX2 + FMA, with exp, ln and erfc.
//!
//! The crate is built with `target-cpu=x86-64-v3` (AVX2, FMA); the Python
//! side only loads it after checking those features. Every function is
//! branch-free over lanes. No f64 <-> i64 conversions are used (AVX2 has
//! none): exponents move through the bits of 2^52 + j.

use std::arch::x86_64::*;
use std::ops::{Add, Div, Mul, Neg, Sub};

/// AVX2 registers per value: independent FMA chains in flight, which hide
/// FMA latency in the long polynomial and Clenshaw recurrences.
pub const NV: usize = 4;
/// Lanes per value.
pub const L: usize = 4 * NV;

#[derive(Clone, Copy)]
pub struct V(pub [__m256d; NV]);

#[derive(Clone, Copy)]
pub struct M(pub [__m256d; NV]);

macro_rules! each {
    ($k:ident => $($e:tt)*) => { std::array::from_fn(|$k| unsafe { $($e)* }) };
}

impl V {
    #[inline(always)]
    pub fn splat(x: f64) -> V {
        let r = unsafe { _mm256_set1_pd(x) };
        V([r; NV])
    }
    #[inline(always)]
    pub fn load(a: &[f64; L]) -> V {
        V(each!(k => _mm256_loadu_pd(a.as_ptr().add(4 * k))))
    }
    #[inline(always)]
    pub fn store(self, a: &mut [f64; L]) {
        for k in 0..NV {
            unsafe { _mm256_storeu_pd(a.as_mut_ptr().add(4 * k), self.0[k]) }
        }
    }
    /// self * b + c, fused
    #[inline(always)]
    pub fn fma(self, b: V, c: V) -> V {
        V(each!(k => _mm256_fmadd_pd(self.0[k], b.0[k], c.0[k])))
    }
    #[inline(always)]
    pub fn sqrt(self) -> V {
        V(each!(k => _mm256_sqrt_pd(self.0[k])))
    }
    #[inline(always)]
    pub fn abs(self) -> V {
        V(each!(k => _mm256_andnot_pd(_mm256_set1_pd(-0.0), self.0[k])))
    }
    /// lane-wise max; a NaN in `self` yields `b`
    #[inline(always)]
    pub fn max(self, b: V) -> V {
        V(each!(k => _mm256_max_pd(self.0[k], b.0[k])))
    }
    #[inline(always)]
    pub fn lt(self, b: V) -> M {
        M(each!(k => _mm256_cmp_pd::<_CMP_LT_OQ>(self.0[k], b.0[k])))
    }
    #[inline(always)]
    pub fn gt(self, b: V) -> M {
        M(each!(k => _mm256_cmp_pd::<_CMP_GT_OQ>(self.0[k], b.0[k])))
    }
    #[inline(always)]
    pub fn ge(self, b: V) -> M {
        M(each!(k => _mm256_cmp_pd::<_CMP_GE_OQ>(self.0[k], b.0[k])))
    }
    #[inline(always)]
    pub fn eq(self, b: V) -> M {
        M(each!(k => _mm256_cmp_pd::<_CMP_EQ_OQ>(self.0[k], b.0[k])))
    }
    #[inline(always)]
    fn bits_shl52(self) -> V {
        V(each!(k => _mm256_castsi256_pd(_mm256_slli_epi64::<52>(_mm256_castpd_si256(self.0[k])))))
    }
    #[inline(always)]
    fn bits_shr52(self) -> V {
        V(each!(k => _mm256_castsi256_pd(_mm256_srli_epi64::<52>(_mm256_castpd_si256(self.0[k])))))
    }
    #[inline(always)]
    fn bits_and(self, mask: u64) -> V {
        V(
            each!(k => _mm256_and_pd(self.0[k], _mm256_castsi256_pd(_mm256_set1_epi64x(mask as i64)))),
        )
    }
    #[inline(always)]
    fn bits_or(self, bits: u64) -> V {
        V(each!(k => _mm256_or_pd(self.0[k], _mm256_castsi256_pd(_mm256_set1_epi64x(bits as i64)))))
    }
}

impl M {
    /// lanes of `a` where set, else `b`
    #[inline(always)]
    pub fn select(self, a: V, b: V) -> V {
        V(each!(k => _mm256_blendv_pd(b.0[k], a.0[k], self.0[k])))
    }
    #[inline(always)]
    pub fn and(self, o: M) -> M {
        M(each!(k => _mm256_and_pd(self.0[k], o.0[k])))
    }
    #[inline(always)]
    pub fn any(self) -> bool {
        (0..NV).any(|k| unsafe { _mm256_movemask_pd(self.0[k]) != 0 })
    }
}

macro_rules! binop {
    ($tr:ident, $f:ident, $intr:ident) => {
        impl $tr for V {
            type Output = V;
            #[inline(always)]
            fn $f(self, b: V) -> V {
                V(each!(k => $intr(self.0[k], b.0[k])))
            }
        }
    };
}
binop!(Add, add, _mm256_add_pd);
binop!(Sub, sub, _mm256_sub_pd);
binop!(Mul, mul, _mm256_mul_pd);
binop!(Div, div, _mm256_div_pd);
impl Neg for V {
    type Output = V;
    #[inline(always)]
    fn neg(self) -> V {
        V(each!(k => _mm256_xor_pd(self.0[k], _mm256_set1_pd(-0.0))))
    }
}

const MAGIC: f64 = 6_755_399_441_055_744.0; // 1.5 * 2^52: round to nearest integer
const TWO52: f64 = 4_503_599_627_370_496.0; // 2^52
const LN2_HI: f64 = 6.931_471_803_691_238_164_90e-01;
const LN2_LO: f64 = 1.908_214_929_270_587_700_02e-10;

/// exp(x): ~1 ulp on [-708.39, 709]; 0 below (true values are subnormal,
/// < 2.3e-308), +inf above 709 (exact overflow is at 709.78), NaN kept.
#[inline(always)]
pub fn exp(x: V) -> V {
    let lo = V::splat(-708.39);
    let hi = V::splat(709.0);
    let below = x.lt(lo);
    let above = x.gt(hi);
    let xc = above.select(hi, below.select(lo, x));
    let k = xc.fma(V::splat(std::f64::consts::LOG2_E), V::splat(MAGIC)) - V::splat(MAGIC);
    let r = (-k).fma(V::splat(LN2_LO), (-k).fma(V::splat(LN2_HI), xc));
    // Taylor to degree 13 on |r| <= ln2/2: truncation < 4e-18
    const C: [f64; 14] = [
        1.0 / 6_227_020_800.0,
        1.0 / 479_001_600.0,
        1.0 / 39_916_800.0,
        1.0 / 3_628_800.0,
        1.0 / 362_880.0,
        1.0 / 40_320.0,
        1.0 / 5_040.0,
        1.0 / 720.0,
        1.0 / 120.0,
        1.0 / 24.0,
        1.0 / 6.0,
        0.5,
        1.0,
        1.0,
    ];
    let mut p = V::splat(C[0]);
    for &c in &C[1..] {
        p = p.fma(r, V::splat(c));
    }
    let scale = (k + V::splat(TWO52 + 1023.0)).bits_shl52();
    let y = p * scale;
    above.select(V::splat(f64::INFINITY), below.select(V::splat(0.0), y))
}

/// Natural log (fdlibm e_log): < 1 ulp for positive normal and subnormal
/// inputs; ln(0) = -inf, ln(+inf) = +inf, negative or NaN -> NaN.
#[inline(always)]
pub fn ln(x: V) -> V {
    const LG: [f64; 7] = [
        6.666_666_666_666_735_130e-01,
        3.999_999_999_940_941_908e-01,
        2.857_142_874_366_239_149e-01,
        2.222_219_843_214_978_396e-01,
        1.818_357_216_161_805_012e-01,
        1.531_383_769_920_937_332e-01,
        1.479_819_860_511_658_591e-01,
    ];
    let tiny = x.lt(V::splat(f64::MIN_POSITIVE));
    let xs = tiny.select(x * V::splat(18_014_398_509_481_984.0), x); // 2^54
    let e_raw = xs.bits_shr52().bits_or(TWO52.to_bits()) - V::splat(TWO52 + 1023.0);
    let mut e = tiny.select(e_raw - V::splat(54.0), e_raw);
    let mut m = xs
        .bits_and(0x000F_FFFF_FFFF_FFFF)
        .bits_or(0x3FF0_0000_0000_0000);
    let big = m.gt(V::splat(std::f64::consts::SQRT_2));
    m = big.select(m * V::splat(0.5), m);
    e = big.select(e + V::splat(1.0), e);
    let f = m - V::splat(1.0);
    let s = f / (V::splat(2.0) + f);
    let z = s * s;
    let w = z * z;
    let t1 = w * V::splat(LG[5])
        .fma(w, V::splat(LG[3]))
        .fma(w, V::splat(LG[1]));
    let t2 = z * V::splat(LG[6])
        .fma(w, V::splat(LG[4]))
        .fma(w, V::splat(LG[2]))
        .fma(w, V::splat(LG[0]));
    let r = t2 + t1;
    let hfsq = V::splat(0.5) * f * f;
    let y = e * V::splat(LN2_HI) - ((hfsq - s.fma(hfsq + r, e * V::splat(LN2_LO))) - f);
    let zero = V::splat(0.0);
    let inf = V::splat(f64::INFINITY);
    let good = x.gt(zero).and(x.lt(inf));
    good.select(
        y,
        x.eq(zero).select(
            V::splat(f64::NEG_INFINITY),
            x.eq(inf).select(inf, V::splat(f64::NAN)),
        ),
    )
}

/// log(1 + x) for x > -1: x ln(u) / (u - 1) with u = 1 + x (Goldberg's
/// correction of the rounding of u), x itself where u rounds to 1, +inf for
/// +inf.
#[inline(always)]
pub fn ln1p(x: V) -> V {
    let one = V::splat(1.0);
    let u = one + x;
    let r = x * ln(u) / (u - one);
    let tiny = u.eq(one);
    let inf = V::splat(f64::INFINITY);
    x.eq(inf).select(inf, tiny.select(x, r))
}

/// Chebyshev coefficients of log(erfc(z) / t) in ty = 4t - 2, t = 2/(2+z)
/// (Numerical Recipes 3rd ed., `Erf::erfccheb`; ~1.2e-16 relative before
/// the rounding of z^2).
const ERFC_COF: [f64; 28] = [
    -1.3026537197817094,
    6.4196979235649026e-1,
    1.9476473204185836e-2,
    -9.561514786808631e-3,
    -9.46595344482036e-4,
    3.66839497852761e-4,
    4.2523324806907e-5,
    -2.0278578112534e-5,
    -1.624290004647e-6,
    1.303655835580e-6,
    1.5626441722e-8,
    -8.5238095915e-8,
    6.529054439e-9,
    5.059343495e-9,
    -9.91364156e-10,
    -2.27365122e-10,
    9.6467911e-11,
    2.394038e-12,
    -6.886027e-12,
    8.94487e-13,
    3.13092e-13,
    -1.12708e-13,
    3.81e-16,
    7.106e-15,
    -1.523e-15,
    -9.4e-17,
    1.21e-16,
    -2.8e-17,
];

/// erfc(x) on the real line: the Chebyshev form for |x|, reflected
/// (2 - erfc|x|) for negative x.
#[inline(always)]
pub fn erfc(x: V) -> V {
    let z = x.abs();
    let t = V::splat(2.0) / (V::splat(2.0) + z);
    let ty = V::splat(4.0) * t - V::splat(2.0);
    let (mut d, mut dd) = (V::splat(0.0), V::splat(0.0));
    for j in (1..ERFC_COF.len()).rev() {
        let tmp = d;
        d = ty.fma(d, V::splat(ERFC_COF[j]) - dd);
        dd = tmp;
    }
    let arg = (-z).fma(z, V::splat(0.5) * ty.fma(d, V::splat(ERFC_COF[0])) - dd);
    let v = t * exp(arg);
    x.ge(V::splat(0.0)).select(v, V::splat(2.0) - v)
}
