#!/bin/sh
# sh mage.sh DOWNLOADS PHASE3   writes genotypes.npz and expression.npz to the current directory.
# DOWNLOADS receives about 0.2 GB from Zenodo and GENCODE. PHASE3 holds the sample panel and the
# integrated v5b VCFs of chromosomes 21 and 22. Files that exist are not downloaded again.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$1"
V=$(cd "$1" && pwd) R=$(cd "$2" && pwd)
export V R
PY=${PY:-python}
test -s "$V/record.json" || curl -sSfL 'https://zenodo.org/api/records/10535719' -o "$V/record.json"
"$PY" "$here/mage_fetch.py" 103=sample.tsv 104=library.tsv 32=allcounts.csv 24=trends.README
test -s "$V/gencode.v38.annotation.gtf.gz" || curl -sSfL -o "$V/gencode.v38.annotation.gtf.gz" \
    'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/gencode.v38.annotation.gtf.gz'
"$PY" "$here/mage_genotypes.py"
"$PY" "$here/mage_tpm.py"
