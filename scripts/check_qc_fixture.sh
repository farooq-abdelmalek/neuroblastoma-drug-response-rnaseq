#!/usr/bin/env bash
# Independent smoke check for the revised synthetic quality character range.
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p .smoke
dir=$(mktemp -d "$PWD/.smoke/encoding.XXXXXXXX")
python3 scripts/qc_check.py fixture "$dir"
docker run --rm --network none --cpus 1 --memory 2g --user "$(id -u):$(id -g)" \
    -v "$dir:/qc" -w /qc "$(cat metadata/qc/fastqc.image)" \
    fastqc --quiet --threads 1 --memory 768 --noextract --outdir . synthetic.fastq.gz
python3 - "$dir" <<'PY'
from pathlib import Path
import sys
import zipfile
with zipfile.ZipFile(Path(sys.argv[1]) / 'synthetic_fastqc.zip') as z:
    text = z.read('synthetic_fastqc/fastqc_data.txt').decode().splitlines()
for line in ('Encoding\tSanger / Illumina 1.9', 'Total Sequences\t10000',
             '>>Per base sequence quality\tpass', '>>Per sequence quality scores\tpass'):
    if line not in text:
        raise SystemExit(f'Synthetic check failed: expected {line!r}')
print('PASS: synthetic Phred+33 encoding and both quality modules')
PY
