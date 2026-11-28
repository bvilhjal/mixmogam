//! Streaming parser for numeric RegMap genotype CSVs (the hot loop of
//! `mixmogam.io.regmap.read_regmap` for the numeric formats).

use numpy::{PyArray1, PyArray2, PyArrayMethods};
use pyo3::exceptions::{PyIOError, PyValueError};
use pyo3::prelude::*;
use std::fs::File;
use std::io::{BufRead, BufReader};

const MISSING: i8 = -1;

/// One cell as a hard call, with the Python reader's rules: "NA", "N", "-"
/// and blank are missing; anything else parses as a float that must be
/// -1, 0, 1 or 2.
#[inline]
fn call(cell: &[u8]) -> Result<i8, String> {
    match cell {
        b"" | b"NA" | b"N" | b"-" => return Ok(MISSING),
        b"0" => return Ok(0),
        b"1" => return Ok(1),
        b"2" => return Ok(2),
        b"-1" => return Ok(-1),
        _ => {}
    }
    let s = std::str::from_utf8(cell).map_err(|_| "non-UTF-8 cell".to_string())?;
    let v: f64 = s
        .parse()
        .map_err(|_| format!("could not convert string to float: {s:?}"))?;
    if v.is_nan() {
        return Ok(MISSING);
    }
    if v.fract() != 0.0 || !(-1.0..=2.0).contains(&v) {
        return Err("G must contain hard calls 0/1/2 and -1 for missing".to_string());
    }
    Ok(v as i8)
}

/// Rows after the header of one RegMap file: (chromosomes, positions,
/// calls (m, k)) for the sample columns `col_idx` (0-based among the
/// sample columns). `comma`: comma-delimited with spaces removed, else
/// whitespace-delimited. Every `stride`-th data row is kept, at most
/// `max_rows` of them.
#[pyfunction]
#[pyo3(signature = (path, comma, col_idx, stride = 1, max_rows = None))]
#[allow(clippy::type_complexity)]
pub fn read_regmap_numeric<'py>(
    py: Python<'py>,
    path: &str,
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
    let need = col_idx.iter().copied().max().map_or(0, |c| c + 1);
    let (chroms, poss, calls, m) = py
        .detach(|| -> Result<_, String> {
            let file = File::open(path).map_err(|e| format!("cannot open {path}: {e}"))?;
            let mut reader = BufReader::with_capacity(1 << 22, file);
            let mut line = Vec::with_capacity(1 << 16);
            reader
                .read_until(b'\n', &mut line)
                .map_err(|e| e.to_string())?; // header
            let (mut chroms, mut poss, mut calls) = (Vec::new(), Vec::new(), Vec::new());
            let mut row = vec![0i8; need];
            let mut squeezed = Vec::with_capacity(1 << 16);
            let mut m = 0usize;
            let mut i = 0usize;
            loop {
                if max_rows == Some(m) {
                    break;
                }
                line.clear();
                if reader
                    .read_until(b'\n', &mut line)
                    .map_err(|e| e.to_string())?
                    == 0
                {
                    break;
                }
                i += 1;
                if (i - 1) % stride != 0 {
                    continue;
                }
                let mut text: &[u8] = &line;
                while let [rest @ .., b'\n' | b'\r'] = text {
                    text = rest;
                }
                // per-line cell slices borrow this line's buffer
                let mut cells: Vec<&[u8]> = Vec::with_capacity(need + 2);
                if comma {
                    squeezed.clear();
                    squeezed.extend(text.iter().copied().filter(|&b| b != b' '));
                    cells.extend(squeezed.split(|&b| b == b','));
                } else {
                    cells.extend(
                        text.split(|b| b.is_ascii_whitespace())
                            .filter(|c| !c.is_empty()),
                    );
                }
                if cells.len() < 2 + need {
                    return Err(format!(
                        "{path}: data row {} has {} cells, expected at least {}",
                        i,
                        cells.len(),
                        2 + need
                    ));
                }
                let parse_int = |c: &[u8]| -> Result<i64, String> {
                    std::str::from_utf8(c)
                        .ok()
                        .and_then(|s| s.parse().ok())
                        .ok_or_else(|| format!("invalid integer {:?}", String::from_utf8_lossy(c)))
                };
                chroms.push(parse_int(cells[0])? as i32);
                poss.push(parse_int(cells[1])?);
                for (j, cell) in cells[2..2 + need].iter().enumerate() {
                    row[j] = call(cell)?;
                }
                calls.extend(col_idx.iter().map(|&c| row[c]));
                m += 1;
            }
            Ok((chroms, poss, calls, m))
        })
        .map_err(|e| {
            if e.starts_with("cannot open ") {
                PyIOError::new_err(e)
            } else {
                PyValueError::new_err(e)
            }
        })?;
    let calls = PyArray1::from_vec(py, calls).reshape([m, k])?;
    Ok((
        PyArray1::from_vec(py, chroms),
        PyArray1::from_vec(py, poss),
        calls,
    ))
}
