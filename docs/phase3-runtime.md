# Phase 3 runtime verification

**23 December 2026.** The measurements and Docker runs below come from the original Ubuntu WSL2 terminal transcript. The Windows session could run the base R design tests but could not access WSL or Docker to repeat the container runs independently.

| Item | Observed |
|---|---|
| Distribution | Ubuntu 26.04.1 LTS |
| Kernel | 6.18.58.1-microsoft-standard-WSL2 |
| Logical CPUs | 12 |
| Linux RAM | 15 GiB total, 14 GiB available |
| Swap | 4 GiB |
| Virtual Linux filesystem | 1007G total, 952G available |
| Host C: | 256G total, 101G available |
| Git | 2.53.0 |
| Python | 3.14.4 |
| Java | OpenJDK 21.0.13.1 |
| Installed Nextflow default | 26.10.5 |
| Pinned execution Nextflow | 26.04.9, build 14305 |
| Docker Desktop | 4.99.0 |
| Docker client/server | 29.9.3, linux/amd64 |
| DNS | github.com and registry-1.docker.io resolved |
| Project path | ~/projects/bulk-rnaseq/ngp-hci2509-rnaseq |

At setup, the 101G available on C: was enough for the estimated 49.90 GiB peak and a 30 GiB reserve if both WSL and Docker used that drive. The 952G available inside Ubuntu described a virtual filesystem. The [acquisition checks](acquisition.md) used the physical backing volume as well.

## Git migration

Restoring the Git bundle in Ubuntu preserved all four commits. The working tree was clean on `main` at `cbe2138e681a52fdd4ecdb8ea396f8c3dbf78274`. The bundle path was removed as a remote and the GitHub noreply address was configured for this repository only.

## Initial smoke test

The first run of `bash scripts/smoke.sh` used the dated Ubuntu tag. The terminal recorded the image digest and the task identifier on both invocations.

```text
version 26.04.9 build 14305
noble-20261214: Pulling from library/ubuntu
Digest: sha256:541f4bc68ba6724c7bbf055e3f8e9fd1be134f690a5521a22e7904249ed82f09
[f3/2d96f2] Submitted process > SMOKE_COPY
[f3/2d96f2] Cached process > SMOKE_COPY
PASS: infrastructure smoke and cached rerun. Evidence: .smoke/check.plDZPG55
```

## Repeat with the image pinned by digest

The revised script and configuration selected the same digest directly. With Nextflow 26.04.9, `SMOKE_COPY` ran as `[a9/8c0e52]` and the second invocation reused that task. The transcript recorded a pass in `.smoke/check.P0642crv`.

In both tests, the script compared the published copy with the synthetic input and checked the cache marker. This verified file staging, execution, output publication and Nextflow resume. The smoke test used no study data and could not establish whether the later analysis containers would fit in memory. The separate design tests passed on Windows with R 4.6.1.

## GitHub synchronization

The fifth commit, `1d96118`, included the digest pin. The remote branch matched the local history. Renaming the repository to [neuroblastoma-drug-response-rnaseq](https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq) changed the origin URL while preserving all five commits and the local directory name.

## Sources

- [Docker image pull by digest](https://docs.docker.com/reference/cli/docker/image/pull/)
- [Nextflow training: resume](https://training.nextflow.io/latest/hello_nextflow/01_hello_world/)
- [Microsoft WSL disk space](https://learn.microsoft.com/en-us/windows/wsl/vhd-size)
