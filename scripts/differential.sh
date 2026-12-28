#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
[[ $# == 1 && -z $(git status --porcelain) ]] || { echo 'Expected a clean checkout and the original QC folder.' >&2; exit 1; }
export NXF_VER=26.04.9
export NXF_OPTS="${NXF_OPTS:-} -Xms128m -Xmx1g"
root=$(realpath ..)
base="$root/results/GSE104526/differential"
work="$root/work/differential"
mkdir -p "$base" "$work" "$root/work/quant_pilot"
exec 9>"$root/work/quant_pilot/quant.lock"
flock -n 9 || { echo 'Another study task is running.' >&2; exit 1; }
qc=$(realpath "$1")
out=$(mktemp -d "$base/run.XXXXXXXX")
echo "Phase 9 folder: $out"
python3 -u scripts/check_de.py prepare "$qc" "$out"
docker version --format '{{.Server.Version}}' | tee "$out/docker.version"
nextflow -version | tee "$out/nextflow.version"
grep -Eq 'version[[:space:]]+26\.04\.9([[:space:]]|$)' "$out/nextflow.version"
de=$(cat "$out/deseq2.image")
ape=$(cat "$out/apeglm.image")
for image in "$de" "$ape"; do
    docker image inspect "$image" >/dev/null 2>&1 || docker pull "$image"
done
testdir=$(mktemp -d "$work/fixture.XXXXXXXX")
cp scripts/differential.R scripts/gene_qc.R metadata/quantification/primary_qc.tsv "$testdir/"
probe() {
    timeout 300s docker run --rm --pull=never --network none --cpus=2 --memory=4g --memory-swap=4g \
        --user "$(id -u):$(id -g)" -e HOME=/tmp -e TZ=UTC -e LC_ALL=C \
        -e OPENBLAS_NUM_THREADS=1 -e OMP_NUM_THREADS=1 \
        --mount "type=bind,src=$testdir,dst=/test" -w /test "$1" \
        Rscript --vanilla differential.R "$2" fixture
}
echo 'Synthetic controls only. No study genes in these containers.'
probe "$de" fit 2>&1 | tee "$out/fixture-fit.log"
probe "$ape" shrink 2>&1 | tee "$out/fixture-ape.log"
python3 -u scripts/check_de.py fixture "$testdir" "$out"
echo 'Controls passed. Fitting the 16 study libraries, then shrinking the interaction for display.'
nextflow run differential.nf -profile docker -ansi-log false -resume -work-dir "$work/tasks" \
    -with-trace "$out/trace.tsv" --outdir "$out" --de_image "$de" --ape_image "$ape" \
    --source_qc "$qc" --receipt "$(sha256sum "$out/inputs.json" | cut -d' ' -f1)" 2>&1 | tee "$out/nextflow.log"
cat "$out/trace.tsv"
python3 -u scripts/check_de.py finish "$qc" "$out"
du -sh "$base" "$work"
printf 'Report: %s/review.zip\n' "$out"
