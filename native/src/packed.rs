//! Experimental: genotype products straight from two-bit codes.
//!
//! mixmogam's streamed passes decode each variant's two-bit (or int8)
//! calls into float32 rows and hand them to BLAS: `T = z P` and
//! `out += z' T`. At biobank scale the decoded rows are 16 times the
//! packed bytes and every pass writes and re-reads them. These kernels
//! compute the same products from the codes:
//!
//! - `dense`: decode an L1 tile (6 variants x 512 samples) and multiply it
//!   at once, with register-blocked FMAs; floats never reach memory.
//! - `class`: a variant's standardized row takes four values (calls 0, 1,
//!   2 and the imputed no-call), so z_j P = v_b sum_i P_i + sum_c (v_c -
//!   v_b) sum_{i in c} P_i with b the variant's most common code. Only the
//!   other codes are visited (a bit scan of 32 samples per word).
//!
//! Layout (PLINK, `mixmogam._packed`): variant rows of ceil(n / 4) bytes,
//! sample i at bits 2 (i % 4) of byte i / 4; codes 0 = call 2, 1 = no-call,
//! 2 = call 1, 3 = call 0; unused bits zero.

use crate::sweep::pool;
use rayon::prelude::*;

pub const TS: usize = 512; // samples per tile: 128 bytes, 16 words
const VB: usize = 6; // variants per dense register block
const CC: usize = 16; // columns per register chunk (2 AVX2 f32 vectors)
const FLUSH: usize = 252; // variants per float32 partial sum (a multiple of VB)
const LO: u64 = 0x5555_5555_5555_5555;

/// Inputs shared by the kernels.
pub struct Packed<'a> {
    pub data: &'a [u8], // (m, nb)
    pub n: usize,
    pub nb: usize,
    pub lut: &'a [f32], // (m, 4) by call & 3: calls 0, 1, 2, no-call
}

impl Packed<'_> {
    pub fn m(&self) -> usize {
        self.lut.len() / 4
    }
    /// The standardized value of each two-bit code of variant j.
    #[inline(always)]
    fn code_values(&self, j: usize) -> [f32; 4] {
        let l = &self.lut[4 * j..4 * j + 4];
        [l[2], l[3], l[1], l[0]]
    }
    /// 32 codes of variant j from sample 32 w on; fields past n are masked
    /// by `valid`.
    #[inline(always)]
    fn word(&self, j: usize, w: usize) -> (u64, u64) {
        let row = &self.data[j * self.nb..(j + 1) * self.nb];
        let start = 8 * w;
        let word = if start + 8 <= self.nb {
            u64::from_le_bytes(row[start..start + 8].try_into().unwrap())
        } else {
            let mut b = [0u8; 8];
            let take = self.nb.saturating_sub(start);
            b[..take].copy_from_slice(&row[start..start + take]);
            u64::from_le_bytes(b)
        };
        let left = self.n.saturating_sub(32 * w);
        let valid = if left >= 32 { u64::MAX } else { (1u64 << (2 * left)) - 1 };
        (word, valid)
    }
    /// The most common code of variant j.
    fn base_code(&self, j: usize) -> u8 {
        let mut counts = [0u32; 4];
        for w in 0..self.n.div_ceil(32) {
            let (word, valid) = self.word(j, w);
            for (c, count) in counts.iter_mut().enumerate() {
                let x = word ^ (LO * c as u64);
                *count += (!(x | (x >> 1)) & LO & valid).count_ones();
            }
        }
        (0..4).max_by_key(|&c| counts[c]).unwrap() as u8
    }
}

/// 32 codes of one variant row from sample 32 w on, and the mask of fields
/// below n.
#[inline(always)]
fn row_word(row: &[u8], n: usize, w: usize) -> (u64, u64) {
    let start = 8 * w;
    let word = if start + 8 <= row.len() {
        // SAFETY: start + 8 <= row.len()
        unsafe { (row.as_ptr().add(start) as *const u64).read_unaligned() }.to_le()
    } else {
        let mut b = [0u8; 8];
        let take = row.len().saturating_sub(start);
        b[..take].copy_from_slice(&row[start..start + take]);
        u64::from_le_bytes(b)
    };
    let left = n.saturating_sub(32 * w);
    let valid = if left >= 32 { u64::MAX } else { (1u64 << (2 * left)) - 1 };
    (word, valid)
}

/// P padded to `cp` columns (a multiple of CC) and to whole tiles of rows.
pub fn pad(p: &[f32], n: usize, c: usize) -> (Vec<f32>, usize) {
    let cp = c.div_ceil(CC).max(1) * CC;
    let rows = n.div_ceil(TS) * TS;
    let mut out = vec![0.0f32; rows * cp];
    for i in 0..n {
        out[i * cp..i * cp + c].copy_from_slice(&p[i * c..(i + 1) * c]);
    }
    (out, cp)
}

/// Decode samples [t0, t0 + TS) of variant j into `z` (padding samples
/// decode to code 0's value; they meet zero rows of the padded operand).
#[inline(always)]
fn decode_tile(g: &Packed, j: usize, t0: usize, z: &mut [f32; TS]) {
    let vals = g.code_values(j);
    let row = &g.data[j * g.nb..(j + 1) * g.nb];
    let b0 = t0 / 4;
    for b in 0..TS / 4 {
        let byte = if b0 + b < g.nb { row[b0 + b] } else { 0 };
        z[4 * b] = vals[(byte & 3) as usize];
        z[4 * b + 1] = vals[((byte >> 2) & 3) as usize];
        z[4 * b + 2] = vals[((byte >> 4) & 3) as usize];
        z[4 * b + 3] = vals[(byte >> 6) as usize];
    }
}

/// T (m, c) f64 = z P, dense fused kernel. Each task owns FLUSH variants
/// and walks the sample tiles once, so a tile of P (TS x cp floats, L2)
/// serves all of the task's variant blocks.
///
/// # Safety
/// The CPU must support AVX2 and FMA.
#[target_feature(enable = "avx2,fma")]
pub unsafe fn forward_dense(g: &Packed, pp: &[f32], cp: usize, c: usize, threads: usize) -> Vec<f64> {
    let m = g.m();
    let tiles = g.n.div_ceil(TS);
    let mut t = vec![0.0f64; m * c];
    pool(threads).install(|| {
        t.par_chunks_mut(FLUSH * c).enumerate().for_each(|(task, tout)| {
            let j_task = task * FLUSH;
            let nt = tout.len() / c;
            let mut z = [[0.0f32; TS]; VB];
            for tile in 0..tiles {
                let t0 = tile * TS;
                for b0 in (0..nt).step_by(VB) {
                    let nv = (nt - b0).min(VB);
                    for v in 0..nv {
                        decode_tile(g, j_task + b0 + v, t0, &mut z[v]);
                    }
                    for v in nv..VB {
                        z[v] = [0.0; TS];
                    }
                    for cc in (0..cp).step_by(CC) {
                        let mut acc = [[0.0f32; CC]; VB];
                        for i in 0..TS {
                            let prow: &[f32; CC] = pp[(t0 + i) * cp + cc..(t0 + i) * cp + cc + CC].try_into().unwrap();
                            for v in 0..VB {
                                let zv = z[v][i];
                                for l in 0..CC {
                                    acc[v][l] = zv.mul_add(prow[l], acc[v][l]);
                                }
                            }
                        }
                        for v in 0..nv {
                            for l in 0..CC.min(c.saturating_sub(cc)) {
                                tout[(b0 + v) * c + cc + l] += acc[v][l] as f64;
                            }
                        }
                    }
                }
            }
        });
    });
    t
}

/// out (n, c) f64 = z' T with T (m, c) float32, dense fused kernel.
///
/// # Safety
/// The CPU must support AVX2 and FMA.
#[target_feature(enable = "avx2,fma")]
pub unsafe fn backward_dense(g: &Packed, tt: &[f32], c: usize, threads: usize) -> Vec<f64> {
    let m = g.m();
    let cp = c.div_ceil(CC).max(1) * CC;
    // T padded to cp columns
    let mut tp = vec![0.0f32; m.div_ceil(VB) * VB * cp];
    for j in 0..m {
        tp[j * cp..j * cp + c].copy_from_slice(&tt[j * c..(j + 1) * c]);
    }
    let mut out = vec![0.0f64; g.n * c];
    pool(threads).install(|| {
        out.par_chunks_mut(TS * c).enumerate().for_each(|(tile, otile)| {
            let t0 = tile * TS;
            let rows = otile.len() / c;
            let mut acc32 = vec![0.0f32; TS * cp];
            let mut z = [[0.0f32; TS]; VB];
            let mut since = 0;
            for j0 in (0..m).step_by(VB) {
                let nv = (m - j0).min(VB);
                for v in 0..nv {
                    decode_tile(g, j0 + v, t0, &mut z[v]);
                }
                for v in nv..VB {
                    z[v] = [0.0; TS];
                }
                for cc in (0..cp).step_by(CC) {
                    let tv: [[f32; CC]; VB] = std::array::from_fn(|v| {
                        tp[(j0 + v) * cp + cc..(j0 + v) * cp + cc + CC].try_into().unwrap()
                    });
                    for i in 0..TS {
                        let a: &mut [f32; CC] = (&mut acc32[i * cp + cc..i * cp + cc + CC]).try_into().unwrap();
                        for v in 0..VB {
                            let zv = z[v][i];
                            for l in 0..CC {
                                a[l] = zv.mul_add(tv[v][l], a[l]);
                            }
                        }
                    }
                }
                since += VB;
                if since >= FLUSH || j0 + VB >= m {
                    for i in 0..rows {
                        for l in 0..c {
                            otile[i * c + l] += acc32[i * cp + l] as f64;
                        }
                    }
                    acc32.iter_mut().for_each(|x| *x = 0.0);
                    since = 0;
                }
            }
        });
    });
    out
}

/// T (m, c) f64 = z P, class-sum kernel: tasks of FLUSH variants walk the
/// sample tiles once (a tile of P stays in L2); per variant and tile one
/// bit scan per word adds whole P rows into per-code float32 sums.
///
/// # Safety
/// The CPU must support AVX2 and FMA.
#[target_feature(enable = "avx2,fma")]
pub unsafe fn forward_class(g: &Packed, pp: &[f32], cp: usize, c: usize, threads: usize) -> Vec<f64> {
    let m = g.m();
    let tiles = g.n.div_ceil(TS);
    let mut colsum = vec![0.0f64; tiles * cp];
    for tile in 0..tiles {
        for i in tile * TS..((tile + 1) * TS).min(g.n) {
            for l in 0..cp {
                colsum[tile * cp + l] += pp[i * cp + l] as f64;
            }
        }
    }
    let mut t = vec![0.0f64; m * c];
    pool(threads).install(|| {
        t.par_chunks_mut(FLUSH * c).enumerate().for_each(|(task, tout)| {
            let j_task = task * FLUSH;
            let nt = tout.len() / c;
            let bases: Vec<usize> = (0..nt).map(|v| g.base_code(j_task + v) as usize).collect();
            let mut tot = vec![0.0f64; nt * cp];
            let mut acc = vec![0.0f32; 4 * cp];
            for tile in 0..tiles {
                let w0 = tile * TS / 32;
                let words = (g.n - tile * TS).min(TS).div_ceil(32);
                for v in 0..nt {
                    let j = j_task + v;
                    let row = &g.data[j * g.nb..(j + 1) * g.nb];
                    let b = bases[v];
                    let base_pat = LO * b as u64;
                    acc.iter_mut().for_each(|x| *x = 0.0);
                    for w in w0..w0 + words {
                        let (word, valid) = row_word(row, g.n, w);
                        let x = word ^ base_pat;
                        let mut nz = (x | (x >> 1)) & LO & valid;
                        while nz != 0 {
                            let bit = nz.trailing_zeros() as usize;
                            let code = ((word >> bit) & 3) as usize;
                            let i = 32 * w + bit / 2;
                            let prow = &pp[i * cp..(i + 1) * cp];
                            let a = &mut acc[code * cp..(code + 1) * cp];
                            for (al, pl) in a.iter_mut().zip(prow) {
                                *al += *pl;
                            }
                            nz &= nz - 1;
                        }
                    }
                    let vals = g.code_values(j);
                    let tv = &mut tot[v * cp..(v + 1) * cp];
                    for l in 0..cp {
                        let mut sum = vals[b] as f64 * colsum[tile * cp + l];
                        for code in 0..4 {
                            if code != b {
                                sum += (vals[code] - vals[b]) as f64 * acc[code * cp + l] as f64;
                            }
                        }
                        tv[l] += sum;
                    }
                }
            }
            for v in 0..nt {
                tout[v * c..(v + 1) * c].copy_from_slice(&tot[v * cp..v * cp + c]);
            }
        });
    });
    t
}

/// out (n, c) f64 = z' T with T (m, c) float32, class-sum kernel.
///
/// # Safety
/// The CPU must support AVX2 and FMA.
#[target_feature(enable = "avx2,fma")]
pub unsafe fn backward_class(g: &Packed, tt: &[f32], c: usize, threads: usize) -> Vec<f64> {
    let m = g.m();
    let cp = c.div_ceil(CC).max(1) * CC;
    // per variant: base code and (v_code - v_base) T_j for the other codes
    let bases: Vec<u8> = pool(threads).install(|| (0..m).into_par_iter().map(|j| g.base_code(j)).collect());
    let mut delta = vec![0.0f32; m * 4 * cp];
    let mut base_row = vec![0.0f64; c];
    for j in 0..m {
        let vals = g.code_values(j);
        let b = bases[j] as usize;
        for code in 0..4 {
            if code != b {
                for l in 0..c {
                    delta[(j * 4 + code) * cp + l] = (vals[code] - vals[b]) * tt[j * c + l];
                }
            }
        }
        for l in 0..c {
            base_row[l] += vals[b] as f64 * tt[j * c + l] as f64;
        }
    }
    let mut out = vec![0.0f64; g.n * c];
    pool(threads).install(|| {
        out.par_chunks_mut(TS * c).enumerate().for_each(|(tile, otile)| {
            let t0 = tile * TS;
            let rows = otile.len() / c;
            let mut acc32 = vec![0.0f32; TS * cp];
            let words = rows.div_ceil(32);
            for j in 0..m {
                let base_pat = LO * bases[j] as u64;
                let row = &g.data[j * g.nb..(j + 1) * g.nb];
                for w in 0..words {
                    let (word, valid) = row_word(row, g.n, t0 / 32 + w);
                    let x = word ^ base_pat;
                    let mut nz = (x | (x >> 1)) & LO & valid;
                    while nz != 0 {
                        let bit = nz.trailing_zeros() as usize;
                        let code = ((word >> bit) & 3) as usize;
                        let i = 32 * w + bit / 2;
                        let d = &delta[(j * 4 + code) * cp..(j * 4 + code + 1) * cp];
                        let a = &mut acc32[i * cp..(i + 1) * cp];
                        for (al, dl) in a.iter_mut().zip(d) {
                            *al += *dl;
                        }
                        nz &= nz - 1;
                    }
                }
                if (j + 1) % FLUSH == 0 || j + 1 == m {
                    for i in 0..rows {
                        for l in 0..c {
                            otile[i * c + l] += acc32[i * cp + l] as f64;
                        }
                    }
                    acc32.iter_mut().for_each(|x| *x = 0.0);
                }
            }
            for i in 0..rows {
                for l in 0..c {
                    otile[i * c + l] += base_row[l];
                }
            }
        });
    });
    out
}
