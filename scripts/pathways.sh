#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
[[ -z $(git status --porcelain) ]] || { echo 'Expected a clean checkout.' >&2; exit 1; }
export NXF_VER=26.04.9
export NXF_OPTS="${NXF_OPTS:-} -Xms128m -Xmx1g"
root=$(realpath ..)
base="$root/results/GSE104526/pathways"
work="$root/work/pathways"
mkdir -p "$base" "$work" "$root/work/quant_pilot"
exec 9>"$root/work/quant_pilot/quant.lock"
flock -n 9 || { echo 'Another study task is running.' >&2; exit 1; }
for volume in "$root" /mnt/c; do
    free=$(df -B1 --output=avail "$volume" | tail -1)
    (( free >= 34*1024*1024*1024 )) || { echo "Less than 34 GiB free on $volume." >&2; exit 1; }
done
out=$(mktemp -d "$base/run.XXXXXXXX")
echo "Phase 11 folder: $out"
git rev-parse HEAD > "$out/revision.txt"
python3 -u scripts/pathway_inputs.py "$out"
docker version --format '{{.Server.Version}}' | tee "$out/docker.version"
nextflow -version | tee "$out/nextflow.version"
grep -Eq 'version[[:space:]]+26\.04\.9([[:space:]]|$)' "$out/nextflow.version"
image=$(cat metadata/reactome/fgsea.image)
docker image inspect "$image" >/dev/null 2>&1 || docker pull "$image"
nextflow run pathways.nf -profile docker -ansi-log false -resume -work-dir "$work/tasks" \
    -with-trace "$out/trace.tsv" --outdir "$out" --fgsea_image "$image" 2>&1 | tee "$out/nextflow.log"
python3 -u scripts/pathway_review.py "$out"
du -sh "$base" "$work"
printf 'Report: %s/review.zip\n' "$out"
