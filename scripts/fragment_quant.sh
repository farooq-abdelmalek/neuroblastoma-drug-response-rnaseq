#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mean=${1:-}
limit=${2:-16}
[[ $# -le 2 && $mean =~ ^(140|190)$ && $limit =~ ^([1-9]|1[0-6])$ && -z $(git status --porcelain) ]] || {
    echo 'Use a clean checkout, a mean of 140 or 190 and an optional limit of 1 to 16 new runs.' >&2
    exit 1
}
export NXF_VER=26.04.9
export NXF_OPTS="${NXF_OPTS:-} -Xms128m -Xmx1g"
root=$(realpath ..)
base="$root/results/GSE104526/quant_fld${mean}"
work="$root/work/quant_fld${mean}"
mkdir -p "$base" "$work" "$root/work/quant_pilot"
exec 9>"$root/work/quant_pilot/quant.lock"
flock -n 9 || { echo 'Quantification already running.' >&2; exit 1; }
session=$(mktemp -d "$work/session.XXXXXXXX")
echo "Batch logs: $session"
python3 scripts/audit_acquisition.py
python3 -u scripts/fragment_quant.py prepare "$mean" "$session" --limit "$limit"
jobs=$(cat "$session/jobs.txt")
if [[ -n "$jobs" ]]; then
    docker version --format '{{.Server.Version}}' | tee "$session/docker.version"
    nextflow -version | tee "$session/nextflow.version"
    grep -Eq 'version[[:space:]]+26\.04\.9([[:space:]]|$)' "$session/nextflow.version"
    echo 'One library at a time. Allow up to 30 minutes per container plus checks.'
    nextflow run fragment_quant.nf -ansi-log false -work-dir "$work/tasks" \
        -with-trace "$session/trace.tsv" --jobs "$jobs" --fld "$mean" 2>&1 | tee "$session/nextflow.log"
fi
python3 -u scripts/fragment_quant.py finish "$mean" "$session"
du -sh "$base"
printf 'Report: %s/summary.json\n' "$session"
