"""RegMap inputs accepted by both implementations, including unusual line endings."""

import numpy as np
import pytest

from mixmogam import _rust
from mixmogam.io.regmap import read_regmap


@pytest.fixture(params=[False, True], ids=["python", "rust"])
def rust(request):
    if request.param and not _rust.available():
        pytest.skip("requires the Rust backend")
    return request.param


@pytest.mark.parametrize("sep", [b"\r", b"\r\n", b"\n"])
def test_path_and_selected_numeric_cells(tmp_path, rust, sep):
    path = tmp_path / "calls.csv"
    # Invalid and fractional cells in the unselected column must be ignored.
    # The last row has no newline, and the selection reverses file order.
    path.write_bytes(sep.join([b"Chromosome,Position,a,b,c", b"1,10,0,invalid,\t2",
                               b"2,20,1,0.5,NA", b"\t3,\t30,\t2.0,skip,1"]))
    gt = read_regmap([path], sample_ids=["c", "a"], stride=2, rust=rust)
    np.testing.assert_array_equal(gt.G, [[2, 1], [0, 2]])
    np.testing.assert_array_equal(gt.chromosome, [1, 3])
    np.testing.assert_array_equal(gt.position, [10, 30])
    assert list(gt.sample_ids) == ["c", "a"]


def test_mixed_newlines_across_read_buffer(tmp_path, rust):
    path = tmp_path / "mixed.csv"
    first = b"Chromosome,Position,a\r1,10,1"
    # The CRLF between the two variants straddles the 4 MiB reader buffer.
    path.write_bytes(first + b" " * ((1 << 22) - 1 - len(first)) + b"\r\n2,20,2\n")
    gt = read_regmap([path], rust=rust)
    np.testing.assert_array_equal(gt.G, [[1, 2]])
    np.testing.assert_array_equal(gt.position, [10, 20])


@pytest.mark.parametrize("chrom", [-(2**31) - 1, 2**31, 2**32 + 1])
def test_chromosome_overflow_is_rejected(tmp_path, rust, chrom):
    path = tmp_path / "overflow.csv"
    path.write_text(f"Chromosome,Position,a\n{chrom},10,1\n")
    with pytest.raises(OverflowError):
        read_regmap([path], rust=rust)


def test_numeric_spellings_and_whitespace(tmp_path, rust):
    path = tmp_path / "numeric.txt"
    path.write_text("Chromosome Position a b\n1\u00a010_000\u00a0０\u00a0２\n", encoding="utf-8")
    gt = read_regmap([path], rust=rust)
    np.testing.assert_array_equal(gt.position, [10_000])
    np.testing.assert_array_equal(gt.G, [[0], [2]])


@pytest.mark.parametrize("sep", [",", "\t"])
def test_utf8_sample_ids(tmp_path, rust, sep):
    path = tmp_path / "calls.txt"
    sample = "\u00e6\u03b2"
    path.write_text(sep.join(["Chromosome", "Position", sample, "b"]) + "\n"
                    + sep.join(["1", "10", "2", "0"]) + "\n", encoding="utf-8-sig")
    gt = read_regmap([path], sample_ids=[sample], rust=rust)
    assert list(gt.sample_ids) == [sample]
    np.testing.assert_array_equal(gt.G, [[2]])
