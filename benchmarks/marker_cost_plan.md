# Cost of marker-specific LOCO calibration

Prespecified 28 December 2026. How much does the marker correction add
to a warm BOLT-style inf GWAS on a fixed mixed-trait panel with siblings?
Repeat the experiment for discrete ancestry and continuous admixture.
Repeated timings on the same phenotype give no estimate of power or
calibration.

```sh
python benchmarks/marker_cost.py --discrete "$D" --continuous "$C" --out "$OUT"
```

Supply a new output directory and two NPZ files. Each contains sample-by-marker
int8 calls `G`, `chromosome`, `position`, phenotype `y`, covariates `X`, sibling
pairs `i`, `j`, `r` (zero-based indices and twice kinship), and an `ancestry`
vector matching one column of `X`. Ancestry is 0 or 1 for the discrete
panel and a proportion for the continuous panel. Keep both files for
replay with the saved `src/marker_cost.py` and verify their SHA-256 hashes
against the manifest.

All arms load the same data and request `method="bolt-inf"`. The default
omits both denominator and pairs. Retrospective and its identical noise
control pass the known pairs and `denominator="retrospective"`. Marker
passes the same pairs, `denominator="marker"` and the ancestry vector as
`variance_groups` (discrete) or `variance_axis` (continuous).

Use the frozen source, one thread and a shared temporary Numba cache.
Prime the cache with one excluded marker worker per panel. Rotate the
order default, retrospective, marker, noise by one place each repeat.
Five repeats per panel give 40 measured workers plus two primers and
84 GWAS calls. Run sequentially in fresh processes. Require AC power
with Low Power Mode off on macOS. Record load before every worker
without delaying or discarding busy runs. Include primers in total
one-core wall hours.

Measure input preparation, first GWAS and second (warm) GWAS separately.
Both calls include fitting and scanning. Worker wall time and peak RSS
include imports, input, both fits, validation and output. Record median
and maximum peak RSS by arm, paired median RSS differences, and the
largest absolute difference between duplicate workers.

Apply the retrospective cost checks to every fit. Require the requested
denominator, pair count, sample count and marker order. Check finite
effects, positive SEs, finite chi-squares and p-values in (0, 1].
Check chi-square against the squared effect-to-SE ratio and p against
the chi-square survival function with one degree of freedom (relative
tolerance 1e-10). Require identical first and warm statistics and identical
retrospective and noise statistics. Across methods allow SEs and tests to
change but check effects to relative tolerance 1e-12. Require identical
counts of right-hand sides and CG iterations for every paired LOCO solve.
Any failed worker or comparison invalidates the layout for timing claims.

Report the median and quartiles of paired warm time ratios for marker over
retrospective (primary), marker over default and noise over retrospective.
Use the larger of 1.05 and the largest duplicate time ratio in either
direction as the panel's noise factor. Call marker slower if its median
ratio exceeds the factor, faster if below its reciprocal, requiring at
least four of five ratios in that direction. Otherwise report the times
as indistinguishable under this rule. Always show measured ratios, since
an inconclusive comparison can still include a material slowdown.
