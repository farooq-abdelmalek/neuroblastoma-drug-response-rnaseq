#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
[[ $# == 0 && -z $(git status --porcelain) ]] || { echo 'Use a clean checkout.' >&2; exit 1; }
export NXF_VER=26.04.9
export NXF_OPTS="${NXF_OPTS:-} -Xms128m -Xmx1g"
root=$(realpath ..)
base="$root/results/GSE104526/gene_qc"
work="$root/work/gene_qc"
mkdir -p "$base" "$work" "$root/work/quant_pilot"
exec 9>"$root/work/quant_pilot/quant.lock"
flock -n 9 || { echo 'Another study task is running.' >&2; exit 1; }
out=$(mktemp -d "$base/run.XXXXXXXX")
echo "Sample QC folder: $out"
python3 -u scripts/check_gene_qc.py prepare "$out"
docker version --format '{{.Server.Version}}' | tee "$out/docker.version"
nextflow -version | tee "$out/nextflow.version"
grep -Eq 'version[[:space:]]+26\.04\.9([[:space:]]|$)' "$out/nextflow.version"
tx=$(cat "$out/tximport.image")
de=$(cat "$out/deseq2.image")
for image in "$tx" "$de"; do
    docker image inspect "$image" >/dev/null 2>&1 || docker pull "$image"
done
probe() {
    docker run --rm --pull=never --network none --cpus=2 --memory=4g --memory-swap=4g \
        --user "$(id -u):$(id -g)" -e HOME=/tmp -e TZ=UTC -e LC_ALL=C \
        -e OPENBLAS_NUM_THREADS=1 -e OMP_NUM_THREADS=1 \
        --mount "type=bind,src=$PWD,dst=/project,readonly" -w /project "$1" \
        Rscript --vanilla -e "$2"
}
probe "$tx" 'library(tximport); stopifnot(as.character(packageVersion("tximport"))=="1.38.2"); source("tests/test_gene_qc.R"); fixture_import()'
probe "$de" 'suppressPackageStartupMessages(library(DESeq2)); stopifnot(as.character(packageVersion("DESeq2"))=="1.50.2"); source("tests/test_gene_qc.R"); fixture_deseq()'
echo 'Importing gene estimates, then running blind sample QC. Nextflow may be quiet.'
nextflow run gene_qc.nf -profile docker -ansi-log false -resume -work-dir "$work/tasks" \
    -with-trace "$out/trace.tsv" --outdir "$out" --tx_image "$tx" --de_image "$de" \
    --primary "$root/results/GSE104526/quant_primary" \
    --txmap "$root/references/gencode_v50/primary/tx2gene.tsv" \
    --receipt "$(sha256sum "$out/inputs.json" | cut -d' ' -f1)" 2>&1 | tee "$out/nextflow.log"
cat "$out/trace.tsv"
python3 -u scripts/check_gene_qc.py finish "$out"
du -sh "$base" "$work"
printf 'Report: %s/review.json\n' "$out"
