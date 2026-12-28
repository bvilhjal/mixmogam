//! Optional native kernels for mixmogam (`--rust`, `rust=True`).
//!
//! - `sweep_block`: the variational block sweep of `mixmogam._vb` for both
//!   priors, evaluating 16 (AVX2) or 8 (NEON) model columns per SNP in lanes
//!   (`sweep`).
//! - `read_regmap_numeric`: the per-cell loop of `read_regmap` (`regmap`).
//! - `packed_forward` / `packed_backward`: experimental genotype products
//!   from two-bit codes (`packed`); nothing in mixmogam calls them yet.
//!
//! On x86-64 the dispatcher is baseline code and the SIMD kernels require AVX2
//! and FMA, checked at runtime. On ARM64 they use NEON, a baseline feature.

#[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
compile_error!("mixmogam-rust supports x86-64 (AVX2 and FMA) and ARM64 (NEON)");
#[cfg(all(target_arch = "x86_64", any(target_feature = "avx", target_feature = "fma")))]
compile_error!("build mixmogam-rust for baseline x86-64; remove global AVX/FMA target flags");

use numpy::{
    PyArray1, PyArrayMethods, PyReadonlyArray1, PyReadonlyArray2, PyReadwriteArray2,
    PyUntypedArrayMethods,
};
use pyo3::exceptions::{PyImportError, PyValueError};
use pyo3::prelude::*;

mod packed;
mod regmap;
mod sweep;
mod vmath;
use sweep::{Block, Enet, GramElem, Mixture, Out, Prior, PRIOR_ENET, PRIOR_MIXTURE};
use vmath::{L, V, erfc, exp, ln, ln1p, mills};

/// Bumped whenever a Python-visible signature or result changes.
const API_VERSION: u32 = 5;

fn bad(msg: &str) -> PyErr {
    PyValueError::new_err(msg.to_string())
}

/// Data pointer and column stride, in elements, of a (nb, P) array with
/// contiguous, disjoint columns. rust-numpy's views round byte strides down to
/// whole elements, so these are checked before anything is addressed.
fn columns(a: &PyReadwriteArray2<f64>) -> PyResult<(*mut f64, isize)> {
    const ITEM: isize = size_of::<f64>() as isize;
    let (nb, n_cols) = (a.shape()[0] as isize, a.shape()[1]);
    let (down, across) = (a.strides()[0], a.strides()[1]);
    if !a.is_aligned() || (nb > 1 && down != ITEM) || (n_cols > 1 && across % ITEM != 0) {
        return Err(bad("U and D columns must be aligned and contiguous"));
    }
    if n_cols > 1 && across < nb * ITEM {
        return Err(bad("U and D columns must not overlap"));
    }
    Ok((a.data(), across / ITEM))
}

#[allow(clippy::too_many_arguments)]
fn sweep_typed<G: GramElem + numpy::Element>(
    py: Python<'_>,
    u: &mut PyReadwriteArray2<f64>,
    beta: &mut PyReadwriteArray2<f64>,
    grams: &PyReadonlyArray2<G>,
    slot: &PyReadonlyArray1<i64>,
    skip: &PyReadonlyArray1<bool>,
    prior_type: i64,
    prior: &PyReadonlyArray2<f64>,
    scale: &PyReadonlyArray1<f64>,
    s2e: &PyReadonlyArray1<f64>,
    d: &mut PyReadwriteArray2<f64>,
    n_threads: usize,
) -> PyResult<()> {
    let (nb, n_cols) = (u.shape()[0], u.shape()[1]);
    let tri = nb * (nb + 1) / 2;
    let gshape = grams.shape();
    if gshape[1] != tri || d.shape() != [nb, n_cols] || beta.shape() != [nb, n_cols] {
        return Err(bad("inconsistent block shapes (grams must be (slots, nb (nb + 1) / 2) packed triangles)"));
    }
    if prior.shape() != [n_cols, 3] {
        return Err(bad("prior must be (P, 3)"));
    }
    let grams = c_slice(grams, "grams")?;
    let slot = slot.as_slice().map_err(|_| bad("slot must be contiguous"))?;
    let skip = skip.as_slice().map_err(|_| bad("skip must be contiguous"))?;
    let prior = c_slice(prior, "prior")?;
    let scale = scale.as_slice().map_err(|_| bad("scale must be contiguous"))?;
    let s2e = s2e.as_slice().map_err(|_| bad("s2e must be contiguous"))?;
    let slots = gshape[0] as i64;
    if slot.len() != n_cols
        || slot.iter().any(|&g| g < 0 || g >= slots)
        || skip.len() != n_cols
        || scale.len() < nb
        || s2e.len() != n_cols
    {
        return Err(bad("inconsistent column arguments"));
    }
    if !beta.is_c_contiguous() {
        return Err(bad("beta must be C-contiguous"));
    }
    let beta_ptr = beta.as_slice_mut().map_err(|_| bad("beta must be aligned"))?.as_mut_ptr();
    let ((u_ptr, us), (d_ptr, ds)) = (columns(u)?, columns(d)?);
    let out = Out { u: u_ptr, ustride: us, d: d_ptr, dstride: ds, beta: beta_ptr };
    let blk = Block { nb, n_cols, grams, tri, slot, skip, prior, scale, s2e };
    let threads = n_threads.max(1);
    // SAFETY: shapes and strides were validated above; numpy holds the
    // three output arrays mutably borrowed for this call.
    py.detach(|| unsafe {
        match prior_type {
            PRIOR_ENET => sweep::sweep::<G, Enet>(&blk, out, threads),
            _ => sweep::sweep::<G, Mixture>(&blk, out, threads),
        }
    });
    Ok(())
}

/// One Gauss-Seidel sweep over a block of SNPs for every model column:
/// the arguments of `mixmogam._vb._sweep_block` (Gram matrices as packed
/// upper triangles, `slot` selecting each column's) plus `n_threads`. U
/// and D (nb, P) need contiguous columns. Beta (nb, P), grams (float32
/// or float64) and prior use C order. Results do not depend on `n_threads`.
#[pyfunction]
#[allow(clippy::too_many_arguments)]
fn sweep_block<'py>(
    py: Python<'py>,
    mut u: PyReadwriteArray2<'py, f64>,
    mut beta: PyReadwriteArray2<'py, f64>,
    grams: Bound<'py, PyAny>,
    slot: PyReadonlyArray1<'py, i64>,
    skip: PyReadonlyArray1<'py, bool>,
    prior_type: i64,
    prior: PyReadonlyArray2<'py, f64>,
    scale: PyReadonlyArray1<'py, f64>,
    s2e: PyReadonlyArray1<'py, f64>,
    mut d: PyReadwriteArray2<'py, f64>,
    n_threads: usize,
) -> PyResult<()> {
    require_cpu()?;
    if prior_type != PRIOR_ENET && prior_type != PRIOR_MIXTURE {
        return Err(bad("prior_type must be 0 (mixture) or 1 (elastic net)"));
    }
    if let Ok(g) = grams.extract::<PyReadonlyArray2<f32>>() {
        sweep_typed(py, &mut u, &mut beta, &g, &slot, &skip, prior_type, &prior, &scale, &s2e, &mut d, n_threads)
    } else if let Ok(g) = grams.extract::<PyReadonlyArray2<f64>>() {
        sweep_typed(py, &mut u, &mut beta, &g, &slot, &skip, prior_type, &prior, &scale, &s2e, &mut d, n_threads)
    } else {
        Err(bad("grams must be a 2-D float32 or float64 array"))
    }
}

fn c_slice<'a, T: numpy::Element>(a: &'a PyReadonlyArray2<T>, what: &str) -> PyResult<&'a [T]> {
    // as_slice() alone accepts both NumPy memory orders.
    if !a.is_c_contiguous() {
        return Err(bad(&format!("{what} must be C-contiguous")));
    }
    a.as_slice().map_err(|_| bad(&format!("{what} must be aligned")))
}

fn packed_inputs<'a>(
    data: &'a PyReadonlyArray2<u8>,
    n: usize,
    lut: &'a PyReadonlyArray2<f32>,
) -> PyResult<packed::Packed<'a>> {
    let (m, nb) = (data.shape()[0], data.shape()[1]);
    if nb != n.div_ceil(4) || lut.shape() != [m, 4] {
        return Err(bad("data must be (m, ceil(n / 4)) and lut (m, 4)"));
    }
    Ok(packed::Packed { data: c_slice(data, "data")?, n, nb, lut: c_slice(lut, "lut")? })
}

/// Experimental: T = z P from two-bit codes, (m, c) float64. `method` is
/// "dense" (fused decode and FMA) or "class" (sums over genotype classes).
/// All matrices passed to this kernel must be C-contiguous.
#[pyfunction]
fn packed_forward<'py>(
    py: Python<'py>,
    data: PyReadonlyArray2<'py, u8>,
    n: usize,
    lut: PyReadonlyArray2<'py, f32>,
    p: PyReadonlyArray2<'py, f32>,
    method: &str,
    n_threads: usize,
) -> PyResult<Bound<'py, numpy::PyArray2<f64>>> {
    require_cpu()?;
    let g = packed_inputs(&data, n, &lut)?;
    let c = p.shape()[1];
    if p.shape()[0] != n {
        return Err(bad("P must be (n, c)"));
    }
    let p = c_slice(&p, "P")?;
    let kernel = match method {
        "dense" => packed::forward_dense,
        "class" => packed::forward_class,
        _ => return Err(bad("method must be 'dense' or 'class'")),
    };
    let t = if c == 0 {
        Vec::new()
    } else {
        py.detach(|| {
            let (pp, cp) = packed::pad(p, n, c);
            // SAFETY: require_cpu checked the kernel features.
            unsafe { kernel(&g, &pp, cp, c, n_threads.max(1)) }
        })
    };
    Ok(numpy::PyArray1::from_vec(py, t).reshape([g.m(), c])?)
}

/// Experimental: out = z' T from two-bit codes, (n, c) float64, with T
/// (m, c) float32. All input matrices must be C-contiguous.
#[pyfunction]
fn packed_backward<'py>(
    py: Python<'py>,
    data: PyReadonlyArray2<'py, u8>,
    n: usize,
    lut: PyReadonlyArray2<'py, f32>,
    t: PyReadonlyArray2<'py, f32>,
    method: &str,
    n_threads: usize,
) -> PyResult<Bound<'py, numpy::PyArray2<f64>>> {
    require_cpu()?;
    let g = packed_inputs(&data, n, &lut)?;
    if t.shape()[0] != g.m() {
        return Err(bad("T must be (m, c)"));
    }
    let c = t.shape()[1];
    let tt = c_slice(&t, "T")?;
    let kernel = match method {
        "dense" => packed::backward_dense,
        "class" => packed::backward_class,
        _ => return Err(bad("method must be 'dense' or 'class'")),
    };
    let out = if c == 0 {
        Vec::new()
    } else {
        // SAFETY: require_cpu checked the kernel features.
        py.detach(|| unsafe { kernel(&g, tt, c, n_threads.max(1)) })
    };
    Ok(numpy::PyArray1::from_vec(py, out).reshape([n, c])?)
}

/// Element-wise posterior means (`_pm_mixture` or `_pm_enet` at unit SNP
/// scale) through the sweep's own lanes; for accuracy checks.
#[pyfunction]
fn posterior_batch<'py>(
    py: Python<'py>,
    prior_type: i64,
    u: PyReadonlyArray1<'py, f64>,
    gjj: PyReadonlyArray1<'py, f64>,
    s2e: PyReadonlyArray1<'py, f64>,
    prior: PyReadonlyArray2<'py, f64>,
) -> PyResult<Bound<'py, PyArray1<f64>>> {
    require_cpu()?;
    let (u, gjj, s2e) = (u.as_slice()?, gjj.as_slice()?, s2e.as_slice()?);
    let n = u.len();
    if gjj.len() != n || s2e.len() != n || prior.shape() != [n, 3] {
        return Err(bad("inputs must describe the same elements"));
    }
    let prior = c_slice(&prior, "prior")?;
    // SAFETY: require_cpu checked the kernel features.
    let out = unsafe {
        match prior_type {
            PRIOR_ENET => posterior_kernel::<Enet>(u, gjj, s2e, prior),
            PRIOR_MIXTURE => posterior_kernel::<Mixture>(u, gjj, s2e, prior),
            _ => return Err(bad("prior_type must be 0 or 1")),
        }
    };
    Ok(PyArray1::from_vec(py, out))
}

#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
unsafe fn posterior_kernel<P: Prior>(u: &[f64], gjj: &[f64], s2e: &[f64], prior: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; u.len()];
    let elements: Vec<usize> = (0..u.len()).collect();
    for (cols, res) in elements.chunks(L).zip(out.chunks_mut(L)) {
        let (mut uu, mut gg, mut o) = ([0.0; L], [1.0; L], [0.0; L]);
        for (j, &i) in cols.iter().enumerate() {
            uu[j] = u[i];
            gg[j] = gjj[i];
        }
        P::new(prior, s2e, cols).mean(V::load(&uu), V::load(&gg), 1.0).store(&mut o);
        res.copy_from_slice(&o[..cols.len()]);
    }
    out
}

/// Element-wise lane exp, ln, ln1p, erfc or Mills' ratio (x >= 0); for
/// accuracy checks.
#[pyfunction]
fn math_batch<'py>(py: Python<'py>, which: &str, x: PyReadonlyArray1<'py, f64>) -> PyResult<Bound<'py, PyArray1<f64>>> {
    require_cpu()?;
    let x = x.as_slice()?;
    // SAFETY: require_cpu checked the kernel features.
    let out = unsafe {
        match which {
            "exp" => math_kernel(x, exp),
            "ln" => math_kernel(x, ln),
            "ln1p" => math_kernel(x, ln1p),
            "erfc" => math_kernel(x, erfc),
            "mills" => math_kernel(x, |y| mills(y).0),
            _ => return Err(bad("which: exp, ln, ln1p, erfc or mills")),
        }
    };
    Ok(PyArray1::from_vec(py, out))
}

#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
unsafe fn math_kernel(x: &[f64], f: impl Fn(V) -> V) -> Vec<f64> {
    let mut out = vec![0.0; x.len()];
    for start in (0..x.len()).step_by(L) {
        let w = (x.len() - start).min(L);
        let mut a = [1.0; L];
        a[..w].copy_from_slice(&x[start..start + w]);
        let mut o = [0.0; L];
        f(V::load(&a)).store(&mut o);
        out[start..start + w].copy_from_slice(&o[..w]);
    }
    out
}

/// True when this CPU can run the SIMD kernels.
#[pyfunction]
fn cpu_supported() -> bool {
    #[cfg(target_arch = "x86_64")]
    let supported = std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma");
    #[cfg(target_arch = "aarch64")]
    let supported = std::arch::is_aarch64_feature_detected!("neon");
    supported
}

fn require_cpu() -> PyResult<()> {
    if cpu_supported() {
        Ok(())
    } else {
        Err(PyImportError::new_err("the Rust backend needs an x86-64 CPU with AVX2 and FMA, or an ARM64 one"))
    }
}

#[pymodule]
fn mixmogam_rust(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("API_VERSION", API_VERSION)?;
    m.add("LANES", L)?;
    m.add_function(wrap_pyfunction!(sweep_block, m)?)?;
    m.add_function(wrap_pyfunction!(packed_forward, m)?)?;
    m.add_function(wrap_pyfunction!(packed_backward, m)?)?;
    m.add_function(wrap_pyfunction!(posterior_batch, m)?)?;
    m.add_function(wrap_pyfunction!(math_batch, m)?)?;
    m.add_function(wrap_pyfunction!(cpu_supported, m)?)?;
    m.add_function(wrap_pyfunction!(regmap::read_regmap_numeric, m)?)?;
    Ok(())
}
