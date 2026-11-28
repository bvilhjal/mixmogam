//! Gauss-Seidel block sweeps of `mixmogam._vb` over lanes of model columns.
//!
//! The Numba sweep updates one model column at a time and spends most of
//! each SNP update in scalar `exp`/`log`/`erfc` calls of the posterior
//! mean. Columns are independent, so at each SNP the posterior means of
//! `L` columns are evaluated together (`vmath::V`). Each column keeps its
//! serial SNP order and every lane is computed independently of the others,
//! so a column's result does not depend on which columns share its chunk or
//! on the number of threads.

use crate::vmath::{erfc, exp, ln, ln1p, L, M, V};
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

pub const PRIOR_MIXTURE: i64 = 0;
pub const PRIOR_ENET: i64 = 1;
const LOG_2PI: f64 = 1.837_877_066_409_345_5; // ln(2 pi)

/// (log Phi(x), phi(x) / Phi(x)): the Numba `_ndtr_parts` semantics, Phi
/// from erfc for x > -20 and the same Mills expansion at and below -20.
#[inline(always)]
fn ndtr_parts(x: V) -> (V, V) {
    let half_erfc = V::splat(0.5) * erfc(x * V::splat(-std::f64::consts::FRAC_1_SQRT_2));
    let lphi = ln(half_erfc);
    let dens = exp((V::splat(-0.5) * x).fma(x, V::splat(-0.5 * LOG_2PI)));
    let mills = dens / half_erfc;
    let tail = V::splat(-20.0).ge(x);
    if !tail.any() {
        return (lphi, mills);
    }
    let x2 = x * x;
    let inv = V::splat(1.0) / x2;
    let mut series = V::splat(2027025.0);
    for coefficient in [-135135.0, 10395.0, -945.0, 105.0, -15.0, 3.0, -1.0, 1.0] {
        series = series.fma(inv, V::splat(coefficient));
    }
    let neg_x = tail.select(-x, V::splat(1.0));
    let tail_l = V::splat(-0.5) * x2 - ln(neg_x) - V::splat(0.5 * LOG_2PI) + ln(series);
    let tail_m = -x / series;
    (tail.select(tail_l, lphi), tail.select(tail_m, mills))
}

/// Combine two log-weighted component means (each disabled lane has weight
/// -inf); 0 when both are disabled. The tail of Numba's `_pm_*`.
#[inline(always)]
fn combine(lw1: V, m1: V, lw2: V, m2: V) -> V {
    let mx = lw1.max(lw2);
    let finite = mx.gt(V::splat(f64::NEG_INFINITY));
    let w1 = exp(finite.select(lw1 - mx, V::splat(0.0)));
    let w2 = exp(finite.select(lw2 - mx, V::splat(0.0)));
    finite.select((w1 * m1 + w2 * m2) / (w1 + w2), V::splat(0.0))
}

/// A prior's per-chunk constants and its posterior mean.
pub trait Prior: Sized {
    /// Constants of columns `cols` (at most L); `prior` is (P, 3) row-major.
    fn new(prior: &[f64], s2e: &[f64], cols: std::ops::Range<usize>) -> Self;
    /// Posterior means given x'r_{-j} = u and x'x = gjj, for SNP scale sc > 0.
    fn mean(&self, u: V, gjj: V, sc: f64) -> V;
}

#[inline(always)]
fn lanes(cols: &std::ops::Range<usize>, fill: f64, f: impl Fn(usize) -> f64) -> V {
    let mut a = [fill; L];
    for (j, p) in cols.clone().enumerate() {
        a[j] = f(p);
    }
    V::load(&a)
}

/// Scalar per-lane constants (libm, as Numba's math module).
#[inline(always)]
fn scalar_lanes(cols: &std::ops::Range<usize>, fill: f64, f: impl Fn(usize) -> f64) -> V {
    lanes(cols, fill, f)
}

/// p Laplace(rate lam) + (1 - p) N(0, v), per SNP lam / sqrt(scale) and
/// v * scale (HRATT). An infinite rate is a point mass at zero and v = 0 a
/// point-mass normal component, as in `mixmogam._vb._pm_enet`.
pub struct Enet {
    s2e: V,
    lam0: V,
    v0: V,
    l_p: V,   // ln p
    l_q: V,   // log1p(-p)
    l_hl0: V, // ln(lam0 / 2)
    laplace: M,    // p > 0, 0 < lam < inf: the Laplace slab
    point: M,      // p > 0, lam = inf: a point mass at zero
    normal: M,     // p < 1, v >= 0 (scale > 0 keeps the sign of v)
}

impl Prior for Enet {
    #[inline(always)]
    fn new(prior: &[f64], s2e: &[f64], cols: std::ops::Range<usize>) -> Self {
        // Unused lanes get a valid prior; their results are discarded.
        let p = lanes(&cols, 0.5, |c| prior[3 * c]);
        let lam = lanes(&cols, 1.0, |c| prior[3 * c + 1]);
        let v0 = lanes(&cols, 1.0, |c| prior[3 * c + 2]);
        let (zero, one, inf) = (V::splat(0.0), V::splat(1.0), V::splat(f64::INFINITY));
        let pos = p.gt(zero);
        Enet {
            s2e: lanes(&cols, 1.0, |c| s2e[c]),
            lam0: lam,
            v0,
            l_p: scalar_lanes(&cols, 0.0, |c| if prior[3 * c] > 0.0 { prior[3 * c].ln() } else { 0.0 }),
            l_q: scalar_lanes(&cols, 0.0, |c| if prior[3 * c] < 1.0 { (-prior[3 * c]).ln_1p() } else { 0.0 }),
            l_hl0: scalar_lanes(&cols, 0.0, |c| {
                let l = prior[3 * c + 1];
                if l > 0.0 && l.is_finite() { (0.5 * l).ln() } else { 0.0 }
            }),
            laplace: pos.and(lam.gt(zero)).and(lam.lt(inf)),
            point: pos.and(lam.eq(inf)),
            normal: p.lt(one).and(v0.ge(zero)),
        }
    }

    /// Numba `_pm_enet(u, gjj, s2e, p, lam / sqrt(sc), v * sc)`, sc > 0.
    #[inline(always)]
    fn mean(&self, u: V, gjj: V, sc: f64) -> V {
        let scv = V::splat(sc);
        let zero = V::splat(0.0);
        let lam = self.laplace.select(self.lam0 / scv.sqrt(), zero); // finite placeholder
        let v = self.normal.select(self.v0 * scv, zero);
        let l_hl = self.l_hl0 - V::splat(0.5 * sc.ln());
        let a = gjj / self.s2e;
        let b = u / self.s2e;
        let sa = a.sqrt();
        let (bm, bp) = (b - lam, b + lam);
        let (mp, mn) = (bm / a, bp / a);
        let (lphi_p, mills_p) = ndtr_parts(mp * sa);
        let (lphi_n, mills_n) = ndtr_parts(-mn * sa);
        let two_a = V::splat(2.0) * a;
        let lzp = bm * bm / two_a + lphi_p;
        let lzn = bp * bp / two_a + lphi_n;
        let mz = lzp.max(lzn);
        let wp = exp(lzp - mz);
        let wn = exp(lzn - mz);
        let ws = wp + wn;
        let ml = (wp * (mp + mills_p / sa) + wn * (mn - mills_n / sa)) / ws;
        // ln(ws) - ln(a) / 2 as one log
        let lwl = self.l_p + l_hl + V::splat(0.5 * LOG_2PI) + mz + ln(ws / sa);
        let av = a * v;
        let mnn = b * (v / (V::splat(1.0) + av));
        let lwn = self.l_q - V::splat(0.5) * ln1p(av) + V::splat(0.5) * b * mnn;
        let ninf = V::splat(f64::NEG_INFINITY);
        combine(
            self.laplace.select(lwl, self.point.select(self.l_p, ninf)),
            self.laplace.select(ml, zero),
            self.normal.select(lwn, ninf),
            self.normal.select(mnn, zero),
        )
    }
}

/// pi N(0, v1) + (1 - pi) N(0, v2), per SNP variances times the scale
/// (BOLT-LMM); a zero variance is a point mass, as in `_pm_mixture`.
pub struct Mixture {
    s2e: V,
    v10: V,
    v20: V,
    l_pi: V, // ln pi
    l_q: V,  // log1p(-pi)
    on1: M,  // pi > 0, v1 >= 0
    on2: M,  // pi < 1, v2 >= 0
}

impl Prior for Mixture {
    #[inline(always)]
    fn new(prior: &[f64], s2e: &[f64], cols: std::ops::Range<usize>) -> Self {
        let pi = lanes(&cols, 0.5, |c| prior[3 * c]);
        let v10 = lanes(&cols, 1.0, |c| prior[3 * c + 1]);
        let v20 = lanes(&cols, 1.0, |c| prior[3 * c + 2]);
        let (zero, one) = (V::splat(0.0), V::splat(1.0));
        Mixture {
            s2e: lanes(&cols, 1.0, |c| s2e[c]),
            v10,
            v20,
            l_pi: scalar_lanes(&cols, 0.0, |c| if prior[3 * c] > 0.0 { prior[3 * c].ln() } else { 0.0 }),
            l_q: scalar_lanes(&cols, 0.0, |c| if prior[3 * c] < 1.0 { (-prior[3 * c]).ln_1p() } else { 0.0 }),
            on1: pi.gt(zero).and(v10.ge(zero)),
            on2: pi.lt(one).and(v20.ge(zero)),
        }
    }

    /// Numba `_pm_mixture(u, gjj, s2e, pi, v1 * sc, v2 * sc)`, sc > 0.
    #[inline(always)]
    fn mean(&self, u: V, gjj: V, sc: f64) -> V {
        let scv = V::splat(sc);
        let (zero, one, half) = (V::splat(0.0), V::splat(1.0), V::splat(0.5));
        let v1 = self.on1.select(self.v10 * scv, zero);
        let v2 = self.on2.select(self.v20 * scv, zero);
        let a = gjj / self.s2e;
        let b = u / self.s2e;
        let (av1, av2) = (a * v1, a * v2);
        let m1 = b * (v1 / (one + av1));
        let m2 = b * (v2 / (one + av2));
        let lw1 = self.l_pi - half * ln1p(av1) + half * b * m1;
        let lw2 = self.l_q - half * ln1p(av2) + half * b * m2;
        let ninf = V::splat(f64::NEG_INFINITY);
        combine(self.on1.select(lw1, ninf), self.on1.select(m1, zero),
                self.on2.select(lw2, ninf), self.on2.select(m2, zero))
    }
}

/// The genotype storage precision of the Gram matrices (float32 by default).
pub trait GramElem: Copy + Send + Sync {
    fn to_f64(self) -> f64;
}
impl GramElem for f32 {
    #[inline(always)]
    fn to_f64(self) -> f64 {
        self as f64
    }
}
impl GramElem for f64 {
    #[inline(always)]
    fn to_f64(self) -> f64 {
        self
    }
}

/// Validated inputs of one block sweep (see `mixmogam._vb._sweep_block`).
pub struct Block<'a, G> {
    pub nb: usize,
    pub n_cols: usize,
    pub grams: &'a [G], // (slots, tri) packed upper triangles, row a holds columns a..nb-1
    pub tri: usize,     // nb (nb + 1) / 2
    pub slot: &'a [i64],
    pub skip: &'a [bool],
    pub prior: &'a [f64], // (P, 3)
    pub scale: &'a [f64],
    pub s2e: &'a [f64],
}

/// Raw views of the arrays a sweep writes. U and D (nb, P) have contiguous
/// columns `ustride` / `dstride` apart; beta (nb, P) is row-major. Chunks
/// write disjoint columns, so they may run on different threads.
#[derive(Clone, Copy)]
pub struct Out {
    pub u: *mut f64,
    pub ustride: isize,
    pub d: *mut f64,
    pub dstride: isize,
    pub beta: *mut f64,
}
unsafe impl Send for Out {}
unsafe impl Sync for Out {}

/// One Gauss-Seidel sweep of columns `cols` (at most L).
///
/// # Safety
/// `out` must address arrays of the shapes in `blk`, whose columns
/// `cols` no other thread accesses during the call.
#[target_feature(enable = "avx2,fma")]
unsafe fn sweep_chunk<G: GramElem, P: Prior>(blk: &Block<G>, cols: std::ops::Range<usize>, out: Out) {
    let prior = P::new(blk.prior, blk.s2e, cols.clone());
    let (nb, n_cols, tri) = (blk.nb, blk.n_cols, blk.tri);
    let mut base = [0usize; L];
    let mut u_cols: [&mut [f64]; L] = std::array::from_fn(|_| <&mut [f64]>::default());
    let mut d_cols: [&mut [f64]; L] = std::array::from_fn(|_| <&mut [f64]>::default());
    for (j, p) in cols.clone().enumerate() {
        base[j] = blk.slot[p] as usize * tri;
        u_cols[j] = unsafe { std::slice::from_raw_parts_mut(out.u.offset(p as isize * out.ustride), nb) };
        d_cols[j] = unsafe { std::slice::from_raw_parts_mut(out.d.offset(p as isize * out.dstride), nb) };
    }
    let beta = |a: usize, p: usize| unsafe { out.beta.add(a * n_cols + p) };
    let (mut uu, mut gg, mut post) = ([0.0; L], [1.0; L], [0.0; L]);
    for a in 0..nb {
        let sc = blk.scale[a];
        let o = a * (2 * nb - a + 1) / 2; // (a, a) in the packed triangle
        for (j, p) in cols.clone().enumerate() {
            let gjj = blk.grams[base[j] + o].to_f64();
            gg[j] = if gjj > 0.0 { gjj } else { 1.0 };
            uu[j] = u_cols[j][a] + gjj * unsafe { *beta(a, p) };
        }
        if sc != 0.0 {
            prior.mean(V::load(&uu), V::load(&gg), sc).store(&mut post);
        }
        for (j, p) in cols.clone().enumerate() {
            let gjj = blk.grams[base[j] + o].to_f64();
            if blk.skip[p] || gjj <= 0.0 {
                d_cols[j][a] = 0.0;
                continue;
            }
            let b_old = unsafe { *beta(a, p) };
            // A zero genetic-variance component is a point mass at zero.
            let b_new = if sc == 0.0 { 0.0 } else { post[j] };
            let d = b_new - b_old;
            d_cols[j][a] = d;
            if d != 0.0 {
                unsafe { *beta(a, p) = b_new };
                // row a, columns a + 1..nb
                let row = &blk.grams[base[j] + o + 1..base[j] + o + (nb - a)];
                for (uc, &g) in u_cols[j][a + 1..].iter_mut().zip(row) {
                    *uc -= g.to_f64() * d;
                }
            }
        }
    }
}

pub fn pool(threads: usize) -> Arc<rayon::ThreadPool> {
    static POOLS: OnceLock<Mutex<HashMap<usize, Arc<rayon::ThreadPool>>>> = OnceLock::new();
    let mut pools = POOLS.get_or_init(Default::default).lock().unwrap();
    pools
        .entry(threads)
        .or_insert_with(|| {
            Arc::new(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .thread_name(|i| format!("mixmogam-rust-{i}"))
                    .build()
                    .expect("rayon pool"),
            )
        })
        .clone()
}

/// Sweep every column in chunks of L, on `threads` workers when there is
/// more than one chunk. Results are identical at every thread count.
///
/// # Safety
/// The CPU must support AVX2 and FMA. As for `sweep_chunk`, for all columns.
pub unsafe fn sweep<G: GramElem, P: Prior>(blk: &Block<G>, out: Out, threads: usize) {
    let chunks: Vec<std::ops::Range<usize>> =
        (0..blk.n_cols).step_by(L).map(|s| s..(s + L).min(blk.n_cols)).collect();
    let threads = threads.min(chunks.len()).max(1);
    if threads == 1 {
        for c in chunks {
            unsafe { sweep_chunk::<G, P>(blk, c, out) };
        }
    } else {
        pool(threads).install(|| {
            chunks.into_par_iter().for_each(|c| unsafe { sweep_chunk::<G, P>(blk, c, out) });
        });
    }
}
