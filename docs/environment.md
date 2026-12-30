# Computing environment

## Checking the published results

A full Git clone and Python 3.12 are sufficient to [verify the archived results](reproduction.md). Some checks use the commit history, so a ZIP download will not work for those checks.

```bash
git clone https://github.com/farooq-abdelmalek/neuroblastoma-drug-response-rnaseq.git
cd neuroblastoma-drug-response-rnaseq
python3 scripts/study_report.py --check
```

Rendering the HTML report also requires Quarto CLI 1.10.18. The [independent statistical checks](phase13-audit.md#reproduce-the-checks) used base R 4.6.1. Neither task requires the raw reads.

## Original analysis environment

The study ran on Ubuntu 26.04.1 LTS under WSL2 with Docker Desktop, OpenJDK 21 and Nextflow 26.04.9. The initial design checks ran on Windows with R 4.6.1. The [runtime record](phase3-runtime.md) lists the versions and describes the original transfer of Git history to Ubuntu by bundle. The public clone above contains that history.

For a separate run, place the checkout under `~/projects/bulk-rnaseq/` alongside `data/`, `references/`, `work/` and `results/`. The original checkout was named `ngp-hci2509-rnaseq`. The scripts locate those directories relative to the checkout. See the [full rerun requirements](reproduction.md#what-a-full-rerun-requires) for checks tied to the original files and run records.

### Disk space

Check the physical drive holding Ubuntu's virtual disk and the location of Docker Desktop's disk image. The original Ubuntu filesystem reported 952 GiB available while the Windows host had only 101 GiB free.

The initial estimate of 49.90 GiB included 14.90 GiB for ENA FASTQs and 35 GiB for computation. The regenerated SRA files occupied 16.34 GiB. Keep a further **30 GiB free on the host** and use the [acquisition limits](acquisition.md) for the chosen download route.

### Windows and Ubuntu checks

In PowerShell, check that Ubuntu uses WSL version 2 and that Docker reports both a client and a server. Replace `C` with the backing drive if it differs.

```powershell
wsl --list --verbose
docker version
Get-PSDrive C
```

Start Docker Desktop if needed and enable [WSL integration](https://docs.docker.com/desktop/features/wsl/) for the Ubuntu distribution. Review existing workloads before converting or reinstalling a distribution.

In Ubuntu, check the available resources, software and network access. The example assumes that the backing drive is mounted at `/mnt/c`.

```bash
uname -a
cat /etc/os-release
df -h "$HOME" /mnt/c
free -h
nproc
git --version
java -version
docker version
getent hosts github.com
getent hosts registry-1.docker.io
```

If Java 21 is missing, a suitable Ubuntu package is `openjdk-21-jre-headless` where available. Installation needs network access and package installation privileges. Follow the [Nextflow installation guide](https://training.nextflow.io/latest/envsetup/02_local/) and verify the study version with `NXF_VER=26.04.9 nextflow -version`. The original machine's default was 26.10.5.

### Test Nextflow and Docker

From the checkout in Ubuntu, run the [smoke test](../scripts/smoke.sh).

```bash
bash scripts/smoke.sh
```

The script selects [Nextflow 26.04.9](https://github.com/nextflow-io/nextflow/releases/tag/v26.04.9) and pulls `ubuntu@sha256:541f4bc68ba6724c7bbf055e3f8e9fd1be134f690a5521a22e7904249ed82f09`. The task requests 1 CPU and 256 MB of memory. It copies a synthetic file, repeats the workflow with `-resume` and checks the output bytes on both runs. The second log must show a cached task. Logs and outputs stay under `.smoke/`.

Both the initial test and the digest-pinned repeat passed. This checks file staging, container execution, publishing and cache reuse. Each analysis stage has its own images and [resource requirements](https://training.nextflow.io/latest/config_exec/02_resources_and_retries/). The smoke test does not measure capacity for indexing or quantification.
