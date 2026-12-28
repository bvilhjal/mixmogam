"""Direct native calls must respect CPU capabilities and NumPy row order."""

import os

import numpy as np
import pytest


def test_native_cpu_dispatch():
    native = pytest.importorskip("mixmogam_rust")
    if os.environ.get("NPY_DISABLE_CPU_FEATURES") or os.environ.get("NPY_ENABLE_CPU_FEATURES"):
        pytest.skip("NumPy's independent CPU feature probe is overridden")
    try:
        from numpy._core._multiarray_umath import __cpu_features__ as features
    except ImportError:  # NumPy 1.x
        from numpy.core._multiarray_umath import __cpu_features__ as features

    supported = (features["AVX2"] and features["FMA3"]) or features["NEON"]
    assert native.cpu_supported() == supported
    if supported:
        np.testing.assert_array_equal(native.math_batch("exp", np.zeros(1)), [1.0])
    else:
        # The extension must remain importable with direct SIMD calls guarded,
        # including when the Python wrapper is bypassed.
        with pytest.raises(ImportError, match="AVX2 and FMA"):
            native.math_batch("exp", np.zeros(1))


@pytest.fixture
def native():
    from mixmogam import _rust

    if not _rust.available():
        pytest.skip("requires the matching Rust backend and an AVX2/FMA or ARM64 CPU")
    return _rust.require()


@pytest.mark.parametrize("method", ["dense", "class"])
def test_packed_products_layout_and_empty_columns(native, method):
    data = np.array([[75, 2], [177, 3]], dtype=np.uint8)
    lut = np.array([[0, 1, 2, 0], [-2, 0, 2, 0]], dtype=np.float32)
    z = np.array([[0, 1, 2, 0, 1], [0, 2, -2, 0, -2]])
    for kernel, matrix in ((native.packed_forward, z), (native.packed_backward, z.T)):
        rhs = np.arange(matrix.shape[1] * 2, dtype=np.float32).reshape(-1, 2)
        expected = matrix @ rhs
        args = [data, 5, lut, rhs, method, 1]
        np.testing.assert_array_equal(kernel(*args), expected)
        for idx in (0, 2, 3):
            alternate = args.copy()
            alternate[idx] = np.asfortranarray(args[idx])
            with pytest.raises(ValueError, match="C-contiguous"):
                kernel(*alternate)
        args[3] = rhs[:, :0]
        assert kernel(*args).shape == (matrix.shape[0], 0)


def test_native_sweeps_require_row_major_flat_inputs(native):
    u = np.zeros((2, 2), order="F")
    beta = np.zeros((2, 2))
    grams = np.array([[1., 0., 1.], [2., 0., 2.]])
    prior = np.array([[0.2, 0.1, 0.01], [0.1, 0.2, 0.03]])
    args = [u, beta, grams, np.arange(2, dtype=np.int64), np.zeros(2, dtype=bool),
            0, prior, np.ones(2), np.ones(2), u.copy(order="F"), 1]
    for idx in (1, 2, 6):
        alternate = args.copy()
        alternate[idx] = np.asfortranarray(args[idx])
        with pytest.raises(ValueError, match="C-contiguous"):
            native.sweep_block(*alternate)
    with pytest.raises(ValueError, match="C-contiguous"):
        native.posterior_batch(0, np.ones(2), np.ones(2), np.ones(2), np.asfortranarray(prior))
