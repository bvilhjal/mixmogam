//! Multi-register f64 lanes on AVX2 + FMA (x86-64) or NEON (ARM64), with
//! exp, ln and erfc.
//!
//! The dispatcher checks the CPU's features before entering the SIMD kernels,
//! where these operations inline. Every function is
//! branch-free over lanes. No f64 <-> i64 conversions are used (AVX2 has
//! none): exponents move through the bits of 2^52 + j.

use reg::{F, B, W};
use std::ops::{Add, Div, Mul, Neg, Sub};

macro_rules! ops {
    ($($name:ident($($arg:ident: $t:ty),*) -> $r:ty = $e:expr;)*) => {
        $(#[inline(always)]
        #[allow(unused_unsafe)] // NEON is a baseline feature: its intrinsics are safe
        pub unsafe fn $name($($arg: $t),*) -> $r { unsafe { $e } })*
    };
}

/// One AVX2 register, F of f64 lanes or B of lane masks.
#[cfg(target_arch = "x86_64")]
mod reg {
    use std::arch::x86_64::*;
    pub use std::arch::x86_64::{
        __m256d as F, __m256d as B, _mm256_add_pd as add, _mm256_and_pd as both, _mm256_div_pd as div,
        _mm256_fmadd_pd as fma, _mm256_loadu_pd as load, _mm256_max_pd as max, _mm256_mul_pd as mul,
        _mm256_set1_pd as splat, _mm256_sqrt_pd as sqrt, _mm256_storeu_pd as store, _mm256_sub_pd as sub,
    };
    /// Lanes per register.
    pub const W: usize = 4;
    ops! {
        abs(a: F) -> F = _mm256_andnot_pd(_mm256_set1_pd(-0.0), a);
        neg(a: F) -> F = _mm256_xor_pd(a, _mm256_set1_pd(-0.0));
        lt(a: F, b: F) -> B = _mm256_cmp_pd::<_CMP_LT_OQ>(a, b);
        gt(a: F, b: F) -> B = _mm256_cmp_pd::<_CMP_GT_OQ>(a, b);
        ge(a: F, b: F) -> B = _mm256_cmp_pd::<_CMP_GE_OQ>(a, b);
        eq(a: F, b: F) -> B = _mm256_cmp_pd::<_CMP_EQ_OQ>(a, b);
        shl52(a: F) -> F = _mm256_castsi256_pd(_mm256_slli_epi64::<52>(_mm256_castpd_si256(a)));
        shr52(a: F) -> F = _mm256_castsi256_pd(_mm256_srli_epi64::<52>(_mm256_castpd_si256(a)));
        and_bits(a: F, bits: u64) -> F = _mm256_and_pd(a, _mm256_castsi256_pd(_mm256_set1_epi64x(bits as i64)));
        or_bits(a: F, bits: u64) -> F = _mm256_or_pd(a, _mm256_castsi256_pd(_mm256_set1_epi64x(bits as i64)));
        select(m: B, a: F, b: F) -> F = _mm256_blendv_pd(b, a, m);
        any(m: B) -> bool = _mm256_movemask_pd(m) != 0;
    }
}

/// One NEON register, F of f64 lanes or B of lane masks.
#[cfg(target_arch = "aarch64")]
mod reg {
    use std::arch::aarch64::*;
    pub use std::arch::aarch64::{
        float64x2_t as F, uint64x2_t as B, vabsq_f64 as abs, vaddq_f64 as add, vandq_u64 as both,
        vbslq_f64 as select, vceqq_f64 as eq, vcgeq_f64 as ge, vcgtq_f64 as gt, vcltq_f64 as lt,
        vdivq_f64 as div, vdupq_n_f64 as splat, vld1q_f64 as load, vmulq_f64 as mul, vnegq_f64 as neg,
        vsqrtq_f64 as sqrt, vst1q_f64 as store, vsubq_f64 as sub,
    };
    /// Lanes per register.
    pub const W: usize = 2;
    ops! {
        fma(a: F, b: F, c: F) -> F = vfmaq_f64(c, a, b);
        max(a: F, b: F) -> F = vbslq_f64(vcgtq_f64(a, b), a, b); // as _mm256_max_pd: a NaN yields b
        shl52(a: F) -> F = vreinterpretq_f64_u64(vshlq_n_u64::<52>(vreinterpretq_u64_f64(a)));
        shr52(a: F) -> F = vreinterpretq_f64_u64(vshrq_n_u64::<52>(vreinterpretq_u64_f64(a)));
        and_bits(a: F, bits: u64) -> F = vreinterpretq_f64_u64(vandq_u64(vreinterpretq_u64_f64(a), vdupq_n_u64(bits)));
        or_bits(a: F, bits: u64) -> F = vreinterpretq_f64_u64(vorrq_u64(vreinterpretq_u64_f64(a), vdupq_n_u64(bits)));
        any(m: B) -> bool = vmaxvq_u32(vreinterpretq_u32_u64(m)) != 0;
    }
}

/// Registers per value: independent FMA chains in flight, which hide
/// FMA latency in the long polynomial and Clenshaw recurrences.
pub const NV: usize = 4;
/// Lanes per value: 16 with AVX2, 8 with NEON.
pub const L: usize = W * NV;

#[derive(Clone, Copy)]
pub struct V(pub [F; NV]);

#[derive(Clone, Copy)]
pub struct M(pub [B; NV]);

macro_rules! each {
    ($k:ident => $($e:tt)*) => { std::array::from_fn(|$k| { #[allow(unused_unsafe)] unsafe { $($e)* } }) };
}

impl V {
    #[inline(always)]
    pub fn splat(x: f64) -> V {
        V(each!(_k => reg::splat(x)))
    }
    #[inline(always)]
    pub fn load(a: &[f64; L]) -> V {
        V(each!(k => reg::load(a.as_ptr().add(W * k))))
    }
    #[inline(always)]
    pub fn store(self, a: &mut [f64; L]) {
        for k in 0..NV {
            unsafe { reg::store(a.as_mut_ptr().add(W * k), self.0[k]) }
        }
    }
    /// self * b + c, fused
    #[inline(always)]
    pub fn fma(self, b: V, c: V) -> V {
        V(each!(k => reg::fma(self.0[k], b.0[k], c.0[k])))
    }
    #[inline(always)]
    pub fn sqrt(self) -> V {
        V(each!(k => reg::sqrt(self.0[k])))
    }
    #[inline(always)]
    pub fn abs(self) -> V {
        V(each!(k => reg::abs(self.0[k])))
    }
    /// lane-wise max; a NaN in `self` yields `b`
    #[inline(always)]
    pub fn max(self, b: V) -> V {
        V(each!(k => reg::max(self.0[k], b.0[k])))
    }
    #[inline(always)]
    pub fn lt(self, b: V) -> M {
        M(each!(k => reg::lt(self.0[k], b.0[k])))
    }
    #[inline(always)]
    pub fn gt(self, b: V) -> M {
        M(each!(k => reg::gt(self.0[k], b.0[k])))
    }
    #[inline(always)]
    pub fn ge(self, b: V) -> M {
        M(each!(k => reg::ge(self.0[k], b.0[k])))
    }
    #[inline(always)]
    pub fn eq(self, b: V) -> M {
        M(each!(k => reg::eq(self.0[k], b.0[k])))
    }
    #[inline(always)]
    fn bits_shl52(self) -> V {
        V(each!(k => reg::shl52(self.0[k])))
    }
    #[inline(always)]
    fn bits_shr52(self) -> V {
        V(each!(k => reg::shr52(self.0[k])))
    }
    #[inline(always)]
    fn bits_and(self, mask: u64) -> V {
        V(each!(k => reg::and_bits(self.0[k], mask)))
    }
    #[inline(always)]
    fn bits_or(self, bits: u64) -> V {
        V(each!(k => reg::or_bits(self.0[k], bits)))
    }
}

impl M {
    /// lanes of `a` where set, else `b`
    #[inline(always)]
    pub fn select(self, a: V, b: V) -> V {
        V(each!(k => reg::select(self.0[k], a.0[k], b.0[k])))
    }
    #[inline(always)]
    pub fn and(self, o: M) -> M {
        M(each!(k => reg::both(self.0[k], o.0[k])))
    }
    #[inline(always)]
    pub fn any(self) -> bool {
        #[allow(unused_unsafe)]
        (0..NV).any(|k| unsafe { reg::any(self.0[k]) })
    }
}

macro_rules! binop {
    ($tr:ident, $f:ident) => {
        impl $tr for V {
            type Output = V;
            #[inline(always)]
            fn $f(self, b: V) -> V {
                V(each!(k => reg::$f(self.0[k], b.0[k])))
            }
        }
    };
}
binop!(Add, add);
binop!(Sub, sub);
binop!(Mul, mul);
binop!(Div, div);
impl Neg for V {
    type Output = V;
    #[inline(always)]
    fn neg(self) -> V {
        V(each!(k => reg::neg(self.0[k])))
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
/// correction of the rounding of u), x itself where u rounds to 1, ln(x)
/// where u rounds to x (x ln(u) could overflow), +inf included.
#[inline(always)]
pub fn ln1p(x: V) -> V {
    let one = V::splat(1.0);
    let u = one + x;
    let l = ln(u);
    u.eq(x).select(l, u.eq(one).select(x, x * l / (u - one)))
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

/// Mills' ratio R(y) = (1 - Phi(y)) / phi(y) over t = 4.5 / (4.5 + y), as a
/// polynomial in x = 2 t - 1 on [-1, 1]: the Chebyshev expansion of R / t
/// computed with 50 digits and cut after degree 22, where its terms fall
/// below 3e-17 of the first. Even and odd powers of x, highest first.
const MILLS_EVEN: [f64; 12] = [
    5.81551798883709e-10,
    -6.267290771089585e-09,
    3.932739820640289e-08,
    -2.1125903202117207e-07,
    1.1935315991366684e-06,
    -7.929697583798929e-06,
    6.24109260336004e-05,
    -0.000511210948675888,
    0.0023526730469767393,
    0.06204328130339185,
    0.2486867783404288,
    0.4251411608840636,
];
const MILLS_ODD: [f64; 11] = [
    -1.4829662761555927e-10,
    3.4373506716660007e-09,
    -3.67928903917109e-08,
    2.8060029889055295e-07,
    -1.7780702499988923e-06,
    8.875541482743376e-06,
    -3.554563581811512e-06,
    -0.0009741484664454069,
    0.018867294198004668,
    0.14100719849960522,
    0.3566418233113611,
];

/// The polynomial with coefficients `c`, highest first.
#[inline(always)]
fn horner(x: V, c: &[f64]) -> V {
    c[1..].iter().fold(V::splat(c[0]), |p, &c| p.fma(x, V::splat(c)))
}

/// Mills' ratio R(y) and 1 - y R(y) for y >= 0. From y = 20 the second comes
/// from his expansion: the difference would cancel.
#[inline(always)]
pub fn mills(y: V) -> (V, V) {
    let one = V::splat(1.0);
    let t = V::splat(4.5) / (V::splat(4.5) + y);
    let x = t + t - one;
    let x2 = x * x;
    let r = t * horner(x2, &MILLS_ODD).fma(x, horner(x2, &MILLS_EVEN));
    let g = (-y).fma(r, one);
    let tail = y.ge(V::splat(20.0));
    (r, if tail.any() { tail.select(mills_tail(y * y), g) } else { g })
}

/// 1 - y R(y) at y2 = y^2 >= 400: nine terms, as `_vb._mills_tail`.
#[inline(always)]
pub fn mills_tail(y2: V) -> V {
    let inv = V::splat(1.0) / y2;
    inv * horner(inv, &[-2027025.0, 135135.0, -10395.0, 945.0, -105.0, 15.0, -3.0, 1.0])
}
