# Phase 3 runtime verification

Owner-provided interactive terminal evidence, 23 December 2026. Execution took place on the owner's Ubuntu WSL2 environment; the restricted Windows agent could not independently execute WSL or Docker.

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

Virtual filesystem capacity is not physical capacity. Confirm WSL/Docker backing volumes and host free space before acquiring reads. The host C: observation supports the planned ~49.90 GiB peak with >=30 GiB headroom if C: backs both. The initial local budget remains unchanged.

## Git migration

The owner restored the full bundle on the Linux filesystem. Four commits were preserved, HEAD cbe2138e681a52fdd4ecdb8ea396f8c3dbf78274, branch main, clean worktree. Bundle-path remote removed and repository-local GitHub noreply identity set. No remote GitHub repository was created.

## Smoke execution

Command: `bash scripts/smoke.sh`. Selected lines from the owner-provided terminal output:

```text
version 26.04.9 build 14305
noble-20261214: Pulling from library/ubuntu
Digest: sha256:541f4bc68ba6724c7bbf055e3f8e9fd1be134f690a5521a22e7904249ed82f09
[f3/2d96f2] Submitted process > SMOKE_COPY
[f3/2d96f2] Cached process > SMOKE_COPY
PASS: infrastructure smoke and cached rerun. Evidence: .smoke/check.plDZPG55
```

The smoke harness compares output bytes with a synthetic fixture on both runs and verifies the cache marker. Reported PASS establishes basic execution, data staging, output publishing and Nextflow resume, under the observed runtime. Pin the verified Ubuntu image to its immutable digest in the harness and config for future runs. The post-pin code must be rerun in Ubuntu before claiming that revised script was tested. No biological data or reference sequences have been acquired.

Windows R 4.6.1 design regression checks passed; the scientific R/Bioconductor environment remains to be installed in its corresponding phase. The smoke image is not the final scientific environment.

## Sources

- [Docker image pull by digest](https://docs.docker.com/reference/cli/docker/image/pull/)
- [Nextflow training: resume](https://training.nextflow.io/latest/hello_nextflow/01_hello_world/)
- [Microsoft WSL disk space](https://learn.microsoft.com/en-us/windows/wsl/vhd-size)

## Final validation and remote synchronization

Owner-provided terminal output subsequently verified the digest-pinned script: Nextflow 26.04.9, the same pinned image digest, task [a9/8c0e52] submitted then cached, PASS and evidence .smoke/check.P0642crv. The repository head was synchronized and confirmed remotely; private repository renamed to [neuroblastoma-drug-response-rnaseq](https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq), local origin updated without altering the five commits. The owner approved Phase 3 and progression to Phase 4. Confirm physical backing volume before large downloads.