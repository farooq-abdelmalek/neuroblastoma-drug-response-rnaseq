#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
[[ $# == 2 && -z $(git status --porcelain) ]] || { echo 'Expected a clean checkout and Phase 8 and 9 folders.' >&2; exit 1; }
export NXF_VER=26.04.9
export NXF_OPTS="${NXF_OPTS:-} -Xms128m -Xmx1g"
root=$(realpath ..)
base="$root/results/GSE104526/omissions"
work="$root/work/omissions"
mkdir -p "$base" "$work" "$root/work/quant_pilot"
exec 9>"$root/work/quant_pilot/quant.lock"
flock -n 9 || { echo 'Another study task is running.' >&2; exit 1; }
qc=$(realpath "$1")
baseline=$(realpath "$2")
out=$(mktemp -d "$base/run.XXXXXXXX")
echo "Phase 10A folder: $out"
python3 -u scripts/check_omission.py prepare "$out" --qc "$qc" --baseline "$baseline"
docker version --format '{{.Server.Version}}' | tee "$out/docker.version"
nextflow -version | tee "$out/nextflow.version"
grep -Eq 'version[[:space:]]+26\.04\.9([[:space:]]|$)' "$out/nextflow.version"
image=$(cat "$out/deseq2.image")
docker image inspect "$image" >/dev/null 2>&1 || docker pull "$image"
stage=$(mktemp -d "$work/check.XXXXXXXX")
cp scripts/{omission,differential,gene_qc}.R metadata/quantification/primary_qc.tsv "$stage/"
control() {
    timeout 1200s docker run --rm --pull=never --network none --cpus=4 --memory=8g --memory-swap=8g \
        --user "$(id -u):$(id -g)" -e HOME=/tmp -e TZ=UTC -e LC_ALL=C \
        -e OPENBLAS_NUM_THREADS=1 -e OMP_NUM_THREADS=1 -e MKL_NUM_THREADS=1 \
        --mount "type=bind,src=$stage,dst=/test" -w /test "$image" \
        Rscript --vanilla omission.R "$1" 2>&1 | tee "$out/$1.log"
}
echo 'Synthetic test with one gene that becomes entirely zero after omission'
control fixture
echo 'Rebuilding the original 16-library model with fresh normalization'
cp "$qc/qc/coding_normalized.rds" "$stage/"
cmp "$stage/coding_normalized.rds" "$qc/qc/coding_normalized.rds"
control full
cp -r "$stage/full" "$out/"
python3 -u scripts/check_omission.py full "$out"
nextflow run omission.nf -profile docker -ansi-log false -resume -work-dir "$work/tasks" \
    -with-trace "$out/trace.tsv" --outdir "$out" --de_image "$image" \
    --source_qc "$qc" --receipt "$(sha256sum "$out/inputs.json" | cut -d' ' -f1)" 2>&1 | tee "$out/nextflow.log"
python3 -u scripts/check_omission.py finish "$out"
du -sh "$base" "$work"
printf 'Report: %s/review.zip\n' "$out"
