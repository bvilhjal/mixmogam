"""Optional Rust backend: ``rust=True`` in the API, ``--rust`` on the CLI.

The ``mixmogam_rust`` extension (``native/`` in the source tree) provides

- the coordinate sweeps of the variational fits of :mod:`mixmogam._vb` for
  both priors (``method="hratt"`` and ``method="bolt"``), evaluating 16
  (AVX2) or 8 (NEON) model columns per SNP in lanes. Each column keeps its
  SNP order.
  A sweep on the same inputs gives identical results at every thread count.
  In a complete fit, parallel matrix products can change rounding.
- the numeric cell parser of :func:`mixmogam.io.regmap.read_regmap`, whose
  calls are identical to the Python reader's.

It is built separately (``python -m pip install ./native``, with a Rust
toolchain) for x86-64 CPUs with AVX2 and FMA, and for ARM64 ones. Requesting
it when it is missing or unusable raises ImportError; nothing falls back
silently.
"""

from __future__ import annotations

import numpy as np

API_VERSION = 5

__all__ = ["API_VERSION", "available", "require", "sweep_block"]


def require():
    """The extension module, or ImportError saying how to obtain it."""
    try:
        import mixmogam_rust
    except ImportError as exc:
        raise ImportError(
            "rust=True (--rust) requires the optional Rust backend. From the mixmogam "
            "checkout, build it with 'python -m pip install ./native' (needs a Rust toolchain "
            "and an x86-64 CPU with AVX2 and FMA, or an ARM64 one).") from exc
    if getattr(mixmogam_rust, "API_VERSION", None) != API_VERSION:
        raise ImportError(
            f"the installed mixmogam_rust has API version {getattr(mixmogam_rust, 'API_VERSION', None)}, "
            f"this mixmogam needs {API_VERSION}; rebuild it with 'python -m pip install ./native'")
    if not mixmogam_rust.cpu_supported():
        raise ImportError("the Rust backend needs an x86-64 CPU with AVX2 and FMA, or an ARM64 one")
    return mixmogam_rust


def available() -> bool:
    """True when :func:`require` would succeed."""
    try:
        require()
    except ImportError:
        return False
    return True


def _columns(a: np.ndarray) -> np.ndarray:
    """``a`` when it is aligned and its columns are contiguous and a whole
    number of elements apart (as the sweeps' F-order workspaces and their
    row slices are), otherwise an F-order copy."""
    if (a.dtype == np.float64 and a.flags.aligned
            and (a.shape[0] <= 1 or a.strides[0] == a.itemsize)
            and (a.shape[1] <= 1 or (a.strides[1] % a.itemsize == 0
                                     and a.strides[1] >= a.itemsize * a.shape[0]))):
        return a
    return np.array(a, dtype=np.float64, order="F")


def _rows(a, dtype=None) -> np.ndarray:
    """``a`` in C order and aligned, copied if it is not."""
    a = np.ascontiguousarray(a, dtype=dtype)
    return a if a.flags.aligned else a.copy()


def sweep_block(native, U, beta, grams, slot, skip, prior_type, prior, scale, s2e, D, n_threads=1):
    """:func:`mixmogam._vb._sweep_block` in Rust, on ``n_threads`` workers.

    The arrays the sweep updates (U, beta, D) are written in place; other
    layouts than the engine's own are copied in and back.
    """
    Uc, Dc = _columns(U), _columns(D)
    bc = _rows(beta, np.float64)
    native.sweep_block(
        Uc, bc, _rows(grams), _rows(slot, np.int64), _rows(skip, bool), int(prior_type),
        _rows(prior, np.float64), _rows(scale, np.float64), _rows(s2e, np.float64), Dc, int(n_threads))
    for out, work in ((U, Uc), (D, Dc), (beta, bc)):
        if out is not work:
            out[...] = work
