#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export NXF_VER=26.04.9
mode=${1:-pilot}
[[ "$mode" == pilot || "$mode" == batch ]] || exit 2
root=$(realpath ..)
base="$root/results/GSE104526/qc"
raw="$root/data/GSE104526/raw"
mkdir -p "$base" "$root/work/qc"
python3 scripts/audit_acquisition.py
python3 scripts/qc_check.py preflight "$raw"
docker version > "$base/docker-version.txt"
nextflow -version | tee "$base/nextflow-version.txt"
grep -Eq 'version[[:space:]]+26\.04\.9([[:space:]]|$)' "$base/nextflow-version.txt"
resolve_image() {
    local ref=$1 lock=$2
    [[ "$ref" =~ @sha256:[0-9a-f]{64}$ ]] || return 1
    if [[ -s "$lock" && "$(cat "$lock")" != "$ref" ]]; then
        echo "QC image differs from the verified digest in $lock. Review before running." >&2
        return 1
    fi
    docker image inspect "$ref" >/dev/null 2>&1 || docker pull "$ref" >&2 || return 1
    printf '%s\n' "$ref" > "$lock"
    printf '%s\n' "$ref"
}
fq=$(resolve_image "$(cat metadata/qc/fastqc.image)" "$base/fastqc.image")
mq=$(resolve_image "$(cat metadata/qc/multiqc.image)" "$base/multiqc.image")
docker run --rm --network none "$fq" fastqc --version 2>&1 | tee "$base/fastqc.version"
docker run --rm --network none "$mq" multiqc --version 2>&1 | tee "$base/multiqc.version"
grep -Fq '0.12.1' "$base/fastqc.version"
grep -Fq '1.27.1' "$base/multiqc.version"
git rev-parse HEAD > "$base/revision.txt"
run_qc() {
    local stage=$1 inputs=$2 out="$base/$1"
    mkdir -p "$out"
    local trace="$out/trace-$(date +%s%N).tsv"
    nextflow run qc.nf -profile docker -ansi-log false -resume \
        -work-dir "$root/work/qc/$stage" -with-trace "$trace" \
        --outdir "$out" --reads "$inputs" --fastqc_image "$fq" --multiqc_image "$mq" \
        2>&1 | tee "$out/run.log"
    python3 scripts/qc_check.py "$stage" "$out"
    cat "$trace"
}
if [[ "$mode" == pilot ]]; then
    python3 scripts/qc_check.py fixture "$base"
    run_qc smoke "$base/synthetic.fastq.gz"
    run_qc pilot "$raw/SRR6127388.fastq.gz"
else
    python3 scripts/qc_check.py pilot "$base/pilot"
    run_qc batch "$raw/*.fastq.gz"
fi
df -h "$HOME" /mnt/c
du -sh "$base" "$root/work/qc"
printf 'QC reports: %s/%s\n' "$base" "$mode"
