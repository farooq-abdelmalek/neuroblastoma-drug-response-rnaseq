# Environment and runtime validation

## Boundaries

The Windows staging repository can be inspected with Git and base R. It cannot certify Linux or container execution. The target is Ubuntu WSL2 with Docker Desktop WSL integration, Java 21 LTS and Nextflow 26.04.9. No paid services, HPC jobs, large files or biological containers are required for this phase.

The target local execution root is ~/projects/bulk-rnaseq/. Keep the repository, work, data, references and results as separate siblings. Check backing-drive free space in Windows and available Linux filesystem space before committing to that layout. Keep at least 30 GiB free on the underlying host drive. The approved study needs about 14.90 GiB compressed and an estimated 49.90 GiB peak.

## 1. Check from an interactive Windows PowerShell

```powershell
wsl --list --verbose
docker version
Get-PSDrive C
```

Launch Docker Desktop manually if the daemon is not running. In Docker Desktop settings enable WSL integration for the intended Ubuntu distribution. Confirm version 2 in the WSL listing; do not convert or reinstall a distro without reviewing existing workloads.

## 2. Check from Ubuntu

```bash
uname -a
cat /etc/os-release
df -h "$HOME"
free -h
nproc
git --version
java -version
docker version
getent hosts github.com
getent hosts registry-1.docker.io
```

If Java 21 is absent, use the distribution package manager (e.g. on supported Ubuntu, openjdk-21-jre-headless); this requires network access and user authorization to install packages. Install Nextflow using its official instructions and set `NXF_VER=26.04.9`. Verify with `NXF_VER=26.04.9 nextflow -version`. No system configuration changes were executed by the staging workflow.

## 3. Migrate the Git history

The separate Git bundle contains all local commits. Copy the bundle to a location Ubuntu can read. From Ubuntu, substitute the actual bundle location and run:

```bash
mkdir -p "$HOME/projects/bulk-rnaseq"
cd "$HOME/projects/bulk-rnaseq"
git clone /path/to/ngp-hci2509-rnaseq.bundle ngp-hci2509-rnaseq
cd ngp-hci2509-rnaseq
git log --oneline
git status --short
```

Cloning from a bundle creates a local-path origin; remove that origin using `git remote remove origin` after verification. Configure repository-local author name and GitHub-provided noreply email before further commits. Never add a GitHub origin or push without authorization.

## 4. Validate the runtime

Run from the repository root in Ubuntu:

```bash
bash scripts/smoke.sh
```

The script verifies Nextflow version, Docker connectivity, pulls only the small smoke image at the immutable digest verified in phase3-runtime.md, records the digest and uses that image for both runs. It checks the published synthetic output against the input on the initial run and with resume. Inspect the second log for CACHED. Outputs and logs are ignored under .smoke/. A successful run demonstrates basic execution and caching only. The smoke image is not the final scientific environment. The initial run and cached rerun passed, and the digest is now recorded; repeat after synchronizing the lock commit.

R 4.6.1 base-R design tests were verified in Windows. Repeat in Linux when R is available or in an approved R container. Bioinformatics containers will use pinned versions and verified image digests before their first use. Full resource limits must be validated before biological work; the smoke task requests 1 CPU and 256 MB.

## Sources

- [Nextflow release 26.04.9](https://github.com/nextflow-io/nextflow/releases/tag/v26.04.9)
- [Nextflow training manual installation](https://training.nextflow.io/latest/envsetup/02_local/)
- [Nextflow resource management](https://training.nextflow.io/latest/config_exec/02_resources_and_retries/)
- [Ubuntu official container tags](https://hub.docker.com/_/ubuntu)
- [Docker Desktop WSL integration](https://docs.docker.com/desktop/features/wsl/)
- [Git commit email](https://docs.github.com/en/account-and-profile/how-tos/email-preferences/setting-your-commit-email-address)
