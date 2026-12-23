#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "${BASH_SOURCE[0]}")/.."
export NXF_VER=26.04.9
mkdir -p .smoke
nextflow -version | tee .smoke/nextflow-version.txt
grep -Eq 'version[[:space:]]+26\.04\.9([[:space:]]|$)' .smoke/nextflow-version.txt
docker version > .smoke/docker-version.txt
image=ubuntu@sha256:541f4bc68ba6724c7bbf055e3f8e9fd1be134f690a5521a22e7904249ed82f09
docker pull "$image"
docker image inspect "$image" > /dev/null
digest=$image
[[ "$digest" =~ @sha256:[0-9a-f]{64}$ ]]
printf '%s\n' "$digest" > .smoke/image-digest.txt
# A fresh output and work directory ensure that the first run executes a task.
run_dir=$(mktemp -d .smoke/check.XXXXXXXX)
common=(-profile docker --smoke --smoke_image "$digest" -work-dir "$run_dir/work" --outdir "$run_dir/results")
nextflow run main.nf "${common[@]}" -ansi-log false | tee "$run_dir/first.log"
cmp tests/fixtures/smoke.txt "$run_dir/results/smoke-output.txt"
nextflow run main.nf "${common[@]}" -resume -ansi-log false | tee "$run_dir/resume.log"
cmp tests/fixtures/smoke.txt "$run_dir/results/smoke-output.txt"
grep -Eiq 'cached' "$run_dir/resume.log"
printf 'PASS: infrastructure smoke and cached rerun. Evidence: %s\n' "$run_dir"
