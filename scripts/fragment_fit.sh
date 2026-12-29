#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
[[ $# == 2 && -z $(git status --porcelain) ]] || { echo 'Expected a clean checkout and Phase 8 and 9 folders.' >&2; exit 1; }
export NXF_VER=26.04.9
export NXF_OPTS="${NXF_OPTS:-} -Xms128m -Xmx1g"
root=$(realpath ..)
base="$root/results/GSE104526/fragment_fit"
work="$root/work/fragment_fit"
mkdir -p "$base" "$work" "$root/work/quant_pilot"
exec 9>"$root/work/quant_pilot/quant.lock"
flock -n 9 || { echo 'Another study task is running.' >&2; exit 1; }
qc=$(realpath "$1")
baseline=$(realpath "$2")
out=$(mktemp -d "$base/run.XXXXXXXX")
echo "Fragment fits directory: $out"
python3 -u scripts/check_fragment_fit.py prepare "$out" --qc "$qc" --baseline "$baseline"
docker version --format '{{.Server.Version}}' | tee "$out/docker.version"
nextflow -version | tee "$out/nextflow.version"
grep -Eq 'version[[:space:]]+26\.04\.9([[:space:]]|$)' "$out/nextflow.version"
tx=$(cat "$out/tximport.image")
de=$(cat "$out/deseq2.image")
for image in "$tx" "$de"; do
    docker image inspect "$image" >/dev/null 2>&1 || docker pull "$image"
done
receipt=$(sha256sum "$out/inputs.json" | cut -d' ' -f1)
for mean in 140 190; do
    echo "$mean bp: importing 16 sets of estimates, then fitting the original model"
    mkdir "$out/$mean"
    nextflow run fragment_fit.nf -profile docker -ansi-log false -resume -work-dir "$work/tasks" \
        -with-trace "$out/$mean/trace.tsv" --outdir "$out/$mean" --tx_image "$tx" --de_image "$de" \
        --quant_dir "$root/results/GSE104526/quant_fld$mean" --fld "$mean" --source_qc "$qc" \
        --txmap "$root/references/gencode_v50/primary/tx2gene.tsv" --receipt "$receipt" \
        2>&1 | tee "$out/$mean/nextflow.log"
    cat "$out/$mean/trace.tsv"
done
python3 -u scripts/check_fragment_fit.py finish "$out"
du -sh "$base" "$work"
printf 'Report: %s/review.zip\n' "$out"
