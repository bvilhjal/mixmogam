# File formats

For repeated hard-call analyses use PLINK BED with memory mapping
(`Genotypes.load_plink(prefix, mmap=True)`, CLI `--mmap`). The file already
stores four calls per byte in variant order, the layout the engine consumes;
mapping defers reads until access but still scans the calls. Selecting
samples from a mapped panel (`filter_samples`, as the CLI does for complete
cases) repacks them into a temporary file in `TMPDIR` and maps that, so it
needs disk rather than a resident copy. Variant filtering likewise keeps a
mapped subset. Unchanged samples and contiguous variants share the original
read-only mapping. HDF5 is kept for compatibility. The [25 October review](review-2026-10-25.md) compares them.

`Genotypes.load(path, format="auto", packed=False)` and both CLI commands
dispatch the inputs below. Auto-detection uses a filename suffix or
an unambiguous fileset prefix; use `format=` / `--geno-format` when several
filesets share a prefix. All sample and variant rows retain their order.

| Input | Counted allele | Contract and dependency |
|---|---|---|
| PLINK 1 BED/BIM/FAM | BIM A1 | SNP-major BED; `packed` or `mmap`; NumPy only |
| PLINK 2 PGEN/PVAR/PSAM | PVAR ALT | Stored hard calls; diploid autosomes/PAR only; `pgenlib`; `.pvar.zst` also needs `zstandard` |
| VCF, `.vcf.gz` or BGZF VCF | ALT | Diploid GT, phased or unphased; NumPy only |
| BCF | ALT | Same GT contract; `pysam` |
| BGEN layout 2 (1.2/1.3) | Second listed allele | Compressed, unphased diploid biallelic probabilities. Hard calls require a threshold and `bgen-reader`. Step 2 reads 8- and 16-bit dosages directly. |
| EIGENSTRAT GENO/SNP/IND | First SNP allele column | Text calls 0/1/2/9; optional paired allele columns |
| PLINK TPED/TFAM | First sorted allele | Biallelic allele pairs; legacy mixmogam dosage rows warn |
| mixmogam HDF5 | Stored `allele1` | v2 layout and legacy v1; `h5py`; not arbitrary HDF5 schemas |

Install PGEN/BCF readers with `pip install -e ".[formats]"`. The `bgen`
extra installs the upstream BGEN reader and `hdf5` installs HDF5 support.
VCF, PGEN and BGEN hard-call readers build packed output
directly when asked. VCF makes two sequential passes to size the output and
PGEN/BGEN read bounded blocks; for repeated VCF analyses, convert once to
BED.

The PLINK 1 reader checks the complete BED length against the BIM and FAM
counts, even when reading a prefix. A FAM with the wrong sample order or
with a different count that occupies the same number of bytes per variant
can still pass. Keep the three original files together and check sample IDs
against the phenotype file.

For a one-pass scan use `mixmogam.io.iter_genotypes(path, chunk_bytes=...)`
and consume each block before requesting the next. BED maps its calls;
PGEN, VCF/BCF and thresholded BGEN yield bounded hard-call blocks with
per-block metadata (BED retains the full BIM). `iter_vcf`, `iter_pgen`
and `iter_bgen` are also available from their reader modules. The CLI
`step2` streams these formats and passes `--chunk-mb` to the readers.
For PGEN hard calls, `hratt_step2(fit, "chr1.pgen", out="chr1.tsv")`
also accepts a fileset prefix or a sequence of paths. Giving the reader a
path preserves access to the file's sparse hard calls. Eligible quantitative
fits score those records directly. All results retain file order.

`Genotypes.load` still constructs a whole-file container. The budget covers
call buffers, with one complete variant as the minimum; parser scratch,
metadata and native file indexes are additional. Legacy EIGENSTRAT, TPED
and HDF5 dispatch still loads the whole file. Validation happens as each
block is read; a malformed later block raises and earlier output may
already have been written. Close an iterator explicitly if stopping early.

The inference engine accepts integral 0/1/2 calls and -1 for missing. VCF
and PGEN use stored GT/hard calls, never DS values. BGEN conversion is
deliberate: `Genotypes.load_bgen(path, hard_call_threshold=0.9, packed=True)`
calls the most probable genotype only when its probability reaches 0.9 and
sets the rest missing. This discards probability information. HRATT's step 2
can test expected dosages instead: `mixmogam.io.bgen.iter_bgen_dosages(path)`
yields `Dosages` blocks of p(AB) + 2 p(BB) for the second listed allele (NaN
when the record marks a call missing), and `mixmogam step2 --dosage` reads
BGEN that way (unweighted quantitative traits). The default `backend="auto"`
decodes 8- and 16-bit integers directly. Zlib uses Python's standard library.
Zstandard can use `compression.zstd` on Python 3.14 or the `zstandard`
package. If neither is available, the file uses `bgen-reader`. Other bit
widths use `bgen-reader` from the first such record onward. To use the
upstream reader for the whole file, pass `backend="reader"`. With
`chunk_bytes`, the direct reader budgets 8 bytes per sample and variant for
the output tile. The upstream reader budgets 24 for its probability tile.
Each also needs sample metadata and per-record scratch.

BGEN's allele order does not establish
reference/alternate status, and its variant identifier is kept rather than
replaced by the rsID field.

VCF/BCF multiallelic or non-diploid GTs fail explicitly. FILTER is not
applied automatically. PGEN does not record per-call ploidy; its reader
therefore requires diploid autosomes/PAR and respects PVAR `##chrSet` for
non-human chromosome sets. Previously recoded haploid calls cannot be
recovered. BGEN requires real embedded sample IDs or an explicit Oxford
`.sample` file in genotype row order. Only the upstream reader creates a
metadata cache next to the input and initially scans the full file.
Uncompressed BGEN is rejected because the upstream backend can crash on it;
recompress it first.
All readers require unique sample IDs; PLINK uses IID, not a composite
FID/IID key. No reader normalizes alleles or performs liftover.

## Phenotypes, covariates and results

Phenotypes accept wide and long CSV/TSV, whitespace PLINK tables, and
gzip. PLINK headers may begin with `FID IID`, `#FID IID`, `IID` or `#IID`.
Headerless traits are `PHENO1`, `PHENO2`, etc.; explicitly select
`id_columns=1` or `2` when numeric IDs make the layout ambiguous.
`format="plink"` treats -9 as missing; generic wide/long quantitative
tables retain -9 as a possible observation. The CLI exposes these as
`--pheno-format` and `--pheno-id-columns`.

Binary outcomes remain 0/1 by default. For PLINK's 1=control, 2=case
encoding, use `--trait binary --binary-coding 1/2`; 0/-9 become missing.
Covariates accept PLINK headers and gzip too, with -9 treated as missing
in PLINK layouts. Use `read_covariates(..., format="wide")` or CLI
`--covar-format wide` to retain a genuine numeric -9. Numeric covariates must be
finite; resolve missing covariates before fitting. Duplicate sample IDs
or repeated sample/trait records require an explicit resolution.
These conventions follow the [PLINK input specification](https://www.cog-genomics.org/plink/2.0/input#pheno).

`result.write_csv(path)` / `GwasResult.read_csv(path)` use tabs for
`.tsv`/`.txt` and commas otherwise, with optional `.gz`; `delimiter=`
overrides the suffix. Effect alleles, effect-allele frequencies, the declared
genome build and effective sample size are separate columns, and binary
one-step effects keep their own column names.

```sh
mixmogam gwas --geno cohort --mmap --pheno traits.txt --pheno-format plink \
  --pheno-name height --covar pcs.txt --out height.tsv.gz
mixmogam gwas --geno cohort.pgen --packed --pheno case.txt \
  --trait binary --binary-coding 1/2 --out case.tsv.gz
mixmogam pca --geno cohort.vcf.gz --packed --k 10 --out pcs.txt.gz
```

The binary formats are checked against the official
[VCF/BCF specification](https://samtools.github.io/hts-specs/VCFv4.5.pdf),
[PLINK formats](https://www.cog-genomics.org/plink/2.0/formats), and
[BGEN specification](https://www.chg.ox.ac.uk/~gav/bgen_format/spec/latest.html).
