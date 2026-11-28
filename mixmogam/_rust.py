"""Optional Rust backend: ``rust=True`` in the API, ``--rust`` on the CLI.

The ``mixmogam_rust`` extension (``native/`` in the source tree) provides

- the coordinate sweeps of the variational fits of :mod:`mixmogam._vb` for
  both priors (``method="hratt"`` and ``method="bolt"``), evaluating 16
  model columns per SNP in AVX2 lanes. Each column keeps its SNP order;
  only exp, log, log1p and erfc differ from the scalar Numba path (by about
  an ulp), so fits agree to rounding. Rust results are identical at every
  thread count.
- the numeric cell parser of :func:`mixmogam.io.regmap.read_regmap`, whose
  calls are identical to the Python reader's.

It is built separately (``python -m pip install ./native``, with a Rust
toolchain) for x86-64 CPUs with AVX2 and FMA. Requesting it when it is
missing or unusable raises ImportError; nothing falls back silently.
"""

from __future__ import annotations

import numpy as np

API_VERSION = 3

__all__ = ["API_VERSION", "available", "require", "sweep_block"]


def require():
    """The extension module, or ImportError saying how to obtain it."""
    try:
        import mixmogam_rust
    except ImportError as exc:
        raise ImportError(
            "rust=True (--rust) requires the optional Rust backend. From the mixmogam "
            "checkout, build it with 'python -m pip install ./native' (needs a Rust toolchain).") from exc
    if getattr(mixmogam_rust, "API_VERSION", None) != API_VERSION:
        raise ImportError(
            f"the installed mixmogam_rust has API version {getattr(mixmogam_rust, 'API_VERSION', None)}, "
            f"this mixmogam needs {API_VERSION}; rebuild it with 'python -m pip install ./native'")
    if not mixmogam_rust.cpu_supported():
        raise ImportError("the Rust backend needs an x86-64 CPU with AVX2 and FMA, which this one lacks")
    return mixmogam_rust


def available() -> bool:
    """True when :func:`require` would succeed."""
    try:
        require()
    except ImportError:
        return False
    return True


def _columns(a: np.ndarray) -> np.ndarray:
    """``a`` when each column is contiguous (as the sweeps' F-order
    workspaces and their row slices are), otherwise an F-order copy."""
    if a.dtype == np.float64 and (a.shape[0] <= 1 or (
            a.strides[0] == a.itemsize
            and (a.shape[1] <= 1 or a.strides[1] >= a.itemsize * a.shape[0]))):
        return a
    return np.asfortranarray(a, dtype=np.float64)


def sweep_block(native, U, beta, grams, slot, skip, prior_type, prior, scale, s2e, D, n_threads=1):
    """:func:`mixmogam._vb._sweep_block` in Rust, on ``n_threads`` workers.

    The arrays the sweep updates (U, beta, D) are written in place; other
    layouts than the engine's own are copied in and back.
    """
    Uc, Dc = _columns(U), _columns(D)
    bc = beta if (beta.dtype == np.float64 and beta.flags.c_contiguous) else np.ascontiguousarray(beta, dtype=np.float64)
    native.sweep_block(
        Uc, bc, np.ascontiguousarray(grams), np.ascontiguousarray(slot, dtype=np.int64),
        np.ascontiguousarray(skip, dtype=bool), int(prior_type),
        np.ascontiguousarray(prior, dtype=np.float64), np.ascontiguousarray(scale, dtype=np.float64),
        np.ascontiguousarray(s2e, dtype=np.float64), Dc, int(n_threads))
    for out, work in ((U, Uc), (D, Dc), (beta, bc)):
        if out is not work:
            out[...] = work
