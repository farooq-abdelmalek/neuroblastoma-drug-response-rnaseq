#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
[[ $# == 0 && -z $(git status --porcelain) ]] || { echo 'Pilot only. Use a clean checkout.' >&2; exit 1; }
export NXF_VER=26.04.9
export NXF_OPTS="${NXF_OPTS:-} -Xms128m -Xmx1g"
root=$(realpath ..)
base="$root/results/GSE104526/quant_pilot"
work="$root/work/quant_pilot"
mkdir -p "$base" "$work"
exec 9>"$work/quant.lock"
flock -n 9 || { echo 'A pilot is already running.' >&2; exit 1; }
out=$(mktemp -d "$base/run.XXXXXXXX")
echo "Pilot folder: $out"
python3 scripts/audit_acquisition.py
python3 -u scripts/quant_pilot.py prepare "$out/fingerprint"
docker version --format '{{.Server.Version}}' | tee "$out/docker.version"
nextflow -version | tee "$out/nextflow.version"
grep -Eq 'version[[:space:]]+26\.04\.9([[:space:]]|$)' "$out/nextflow.version"
echo 'SRR6127388 only. Allow up to 20 minutes for Salmon plus checks. Nextflow may be quiet.'
nextflow run quant.nf -ansi-log false -resume -work-dir "$work/tasks" \
    -with-trace "$out/trace.tsv" --outdir "$out" --fingerprint "$(cat "$out/fingerprint")" \
    2>&1 | tee "$out/nextflow.log"
cat "$out/trace.tsv"
python3 -u scripts/quant_pilot.py review "$out"
printf 'Report: %s/summary.json\n' "$out"
