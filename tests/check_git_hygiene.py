"""Check tracked files only; works without biological inputs or third-party packages."""
import pathlib
import subprocess

root = pathlib.Path(__file__).resolve().parents[1]
tracked = subprocess.check_output(["git", "ls-files", "-z"], cwd=root).decode().split("\0")
for name in filter(None, tracked):
    path = pathlib.PurePosixPath(name)
    assert path.parts[0] not in {"data", "references", "work", "results", "reports", ".smoke", ".nextflow"}, name
    assert not name.lower().endswith((".fastq", ".fastq.gz", ".fq", ".fq.gz", ".bam", ".sam", ".cram", ".fa", ".fasta", ".gtf", ".sif", ".pem", ".key", ".sra", ".sra.part")), name
    assert (root / name).stat().st_size < 1024 * 1024, name
for name in ("data/example.fastq.gz", "references/genome.fa", ".smoke/result.txt", ".env", "work/tmp/cache"):
    result = subprocess.run(["git", "check-ignore", "-q", name], cwd=root)
    assert result.returncode == 0, f"not ignored: {name}"
print("PASS: tracked-file size and path checks; five prohibited paths ignored.")
