//! Streaming parser for numeric RegMap genotype CSVs (the hot loop of
//! `mixmogam.io.regmap.read_regmap` for the numeric formats).

use numpy::{PyArray1, PyArray2, PyArrayMethods};
use pyo3::exceptions::{PyOverflowError, PyUnicodeDecodeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyFloat, PyInt};
use std::borrow::Cow;
use std::fs::File;
use std::io::{self, BufRead, BufReader};
use std::path::PathBuf;

const MISSING: i8 = -1;

/// Read one logical line, as Python's text mode does for LF, CRLF and CR.
/// Only the current line can grow beyond the buffered chunk.
fn read_record(reader: &mut impl BufRead, line: &mut Vec<u8>) -> io::Result<bool> {
    line.clear();
    loop {
        let buf = reader.fill_buf()?;
        if buf.is_empty() {
            return Ok(!line.is_empty());
        }
        if let Some(end) = memchr::memchr2(b'\r', b'\n', buf) {
            let cr = buf[end] == b'\r';
            line.extend_from_slice(&buf[..end]);
            reader.consume(end + 1);
            if cr && reader.fill_buf()?.first() == Some(&b'\n') {
                reader.consume(1);
            }
            return Ok(true);
        }
        line.extend_from_slice(buf);
        let n = buf.len();
        reader.consume(n);
    }
}

fn text(bytes: &[u8]) -> PyResult<&str> {
    std::str::from_utf8(bytes)
        .map_err(|e| Python::attach(|py| PyUnicodeDecodeError::new_err_from_utf8(py, bytes, e)))
}

/// Cells of one line, as the Python reader splits it.
fn width(line: &str, comma: bool) -> usize {
    let bytes = line.as_bytes();
    if comma {
        return memchr::memchr_iter(b',', bytes).count() + 1;
    }
    if !line.is_ascii() {
        return line.split_whitespace().count();
    }
    // A cell starts where a non-space follows a space.
    let space = |b: u8| matches!(b, b' ' | b'\t'..=b'\r');
    let first = bytes.first().is_some_and(|&b| !space(b));
    first as usize + bytes.windows(2).filter(|w| space(w[0]) && !space(w[1])).count()
}

// Comma-delimited RegMap removes literal spaces even within a cell. The
// common padding at a cell's edges needs no allocation.
fn unpad(cell: &[u8]) -> PyResult<Cow<'_, str>> {
    let s = text(cell)?.trim_matches(' ');
    Ok(if s.contains(' ') {
        Cow::Owned(s.replace(' ', ""))
    } else {
        Cow::Borrowed(s)
    })
}

fn integer(cell: &[u8]) -> PyResult<i64> {
    let unpadded = unpad(cell)?;
    let s = unpadded.trim();
    // Python int also accepts Unicode decimal digits and digit separators.
    match s.parse::<i64>() {
        Ok(n) => Ok(n),
        Err(_) => Python::attach(|py| py.get_type::<PyInt>().call1((s,))?.extract()),
    }
}

/// One cell as a hard call, with the Python reader's rules: "NA", "N", "-"
/// and blank are missing; anything else parses as a float that must be
/// -1, 0, 1 or 2.
#[inline]
fn call(cell: &[u8]) -> PyResult<i8> {
    match cell {
        [digit @ b'0'..=b'2'] | [b' ', digit @ b'0'..=b'2'] => Ok((digit - b'0') as i8),
        b"-1" | b" -1" | b"NA" | b" NA" => Ok(MISSING),
        _ => numeric_call(cell),
    }
}

fn numeric_call(cell: &[u8]) -> PyResult<i8> {
    let unpadded = unpad(cell)?;
    if matches!(&*unpadded, "" | "NA" | "N" | "-") {
        return Ok(MISSING);
    }
    let s = unpadded.trim();
    let v = match s.parse::<f64>() {
        Ok(v) => v,
        Err(_) => Python::attach(|py| py.get_type::<PyFloat>().call1((s,))?.extract::<f64>())?,
    };
    if v.is_nan() {
        return Ok(MISSING);
    }
    if v.fract() != 0.0 || !(-1.0..=2.0).contains(&v) {
        return Err(PyValueError::new_err(
            "G must contain hard calls 0/1/2 and -1 for missing",
        ));
    }
    Ok(v as i8)
}

/// Chromosome, position and calls of a row known to hold `need` samples. For
/// the usual full panel, decode cells straight into the output. An
/// arbitrary selection needs random access only through its last column.
fn parse_row<'a>(
    mut cells: impl Iterator<Item = &'a [u8]>,
    col_idx: &[usize],
    file_order: bool,
    need: usize,
    calls: &mut Vec<i8>,
) -> PyResult<(i32, i64)> {
    let mut next = || cells.next().expect("the row's width was checked");
    let chrom = i32::try_from(integer(next())?)
        .map_err(|_| PyOverflowError::new_err("chromosome is outside the int32 range"))?;
    let pos = integer(next())?;
    if file_order {
        for _ in col_idx {
            calls.push(call(next())?);
        }
    } else {
        let sample_cells: Vec<_> = cells.take(need).collect();
        for &col in col_idx {
            calls.push(call(sample_cells[col])?);
        }
    }
    Ok((chrom, pos))
}

/// Rows after the header of one RegMap file: (chromosomes, positions,
/// calls (m, k)) for the sample columns `col_idx` (0-based among the
/// sample columns). `comma`: comma-delimited with spaces removed, else
/// whitespace-delimited. Every `stride`-th data row is kept, at most
/// `max_rows` of them. As in the Python reader, a kept row must have as many
/// cells as the header, and every row read must be UTF-8.
#[pyfunction]
#[pyo3(signature = (path, comma, col_idx, stride = 1, max_rows = None))]
#[allow(clippy::type_complexity)]
pub fn read_regmap_numeric<'py>(
    py: Python<'py>,
    path: PathBuf,
    comma: bool,
    col_idx: Vec<usize>,
    stride: usize,
    max_rows: Option<usize>,
) -> PyResult<(
    Bound<'py, PyArray1<i32>>,
    Bound<'py, PyArray1<i64>>,
    Bound<'py, PyArray2<i8>>,
)> {
    if stride == 0 {
        return Err(PyValueError::new_err("stride must be positive"));
    }
    let k = col_idx.len();
    let file_order = col_idx.iter().copied().eq(0..k);
    let need = col_idx
        .iter()
        .copied()
        .max()
        .map_or(0, |c| c.saturating_add(1));
    let (chroms, poss, calls) = py.detach(|| -> PyResult<_> {
        let mut reader = BufReader::with_capacity(1 << 22, File::open(&path)?);
        let mut line = Vec::with_capacity(1 << 16);
        read_record(&mut reader, &mut line)?; // header
        let expected = width(text(&line)?, comma);
        if expected < need.saturating_add(2) {
            return Err(PyValueError::new_err("requested sample columns exceed the header's"));
        }
        let (mut chroms, mut poss, mut calls) = (Vec::new(), Vec::new(), Vec::new());
        let mut i = 0usize;
        while max_rows != Some(chroms.len()) && read_record(&mut reader, &mut line)? {
            i += 1;
            let row = text(&line)?;
            if (i - 1) % stride != 0 {
                continue;
            }
            let found = width(row, comma);
            if found != expected {
                return Err(PyValueError::new_err(format!(
                    "{}: row {} has {found} cells, expected {expected}",
                    path.display(),
                    i + 1
                )));
            }
            let (chrom, pos) = if comma {
                parse_row(line.split(|&b| b == b','), &col_idx, file_order, need, &mut calls)?
            } else {
                parse_row(row.split_whitespace().map(str::as_bytes), &col_idx, file_order, need, &mut calls)?
            };
            chroms.push(chrom);
            poss.push(pos);
        }
        Ok((chroms, poss, calls))
    })?;
    let m = chroms.len();
    let calls = PyArray1::from_vec(py, calls).reshape([m, k])?;
    Ok((
        PyArray1::from_vec(py, chroms),
        PyArray1::from_vec(py, poss),
        calls,
    ))
}
