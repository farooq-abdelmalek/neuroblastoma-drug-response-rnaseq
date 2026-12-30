"""Protect the QC input set and reconcile FastQC and MultiQC outputs."""
import csv
import gzip
import json
from pathlib import Path
import random
import shutil
import sys
import zipfile

import acquire_fastq as ena
from acquire_sra import check_fastq

PILOT = "SRR6127388"
COUNT = 10000


def records():
    path = ena.ROOT / "metadata/acquisition/sra_acquisition_summary.json"
    return ena.by_run(json.loads(path.read_text(encoding="utf8"))["files"], "run")


def preflight(raw):
    runs = records()
    ena.require(raw.is_dir() and raw.resolve() == raw, "Invalid raw directory")
    host = Path("/mnt/c")
    ena.require(host.is_mount(), "Expected C: backing volume")
    for volume in (raw, host):
        ena.require(shutil.disk_usage(volume).free >= 35 * ena.GIB, "Need 30 GiB reserve and 5 GiB QC allowance")
    ena.require({p.name for p in raw.glob("*.fastq.gz")} == {r + ".fastq.gz" for r in runs},
                "Unexpected input set")
    print("Rechecking 16 input SHA-256 values before QC", flush=True)
    for run, report in runs.items():
        check_fastq(raw / (run + ".fastq.gz"), report)
    print("PASS: verified inputs and storage")


def fixture(folder):
    rng = random.Random(104526)
    seqs = []
    for i in range(COUNT):
        seq = "".join(rng.choices("ACGT", k=50))
        qual = "".join(rng.choices("DEFGHI", k=50))
        # Include Q25 (ASCII 58) to disambiguate Phred+33 in the smoke fixture.
        if i % 100 == 0:
            qual = ":" + qual[1:]
        seqs.append(f"@synthetic.{i+1}\n{seq}\n+\n{qual}\n")
    (folder / "synthetic.fastq.gz").write_bytes(gzip.compress("".join(seqs).encode(), mtime=0))


def reconcile(out, expected):
    folder = out / "fastqc"
    for suffix in ("zip", "html"):
        wanted = {f"{r}_fastqc.{suffix}" for r in expected}
        paths = list(folder.glob(f"*.{suffix}"))
        ena.require({p.name for p in paths} == wanted and all(p.stat().st_size for p in paths),
                    f"Missing or unexpected FastQC {suffix} output")
    combined = out / "multiqc"
    ena.require((combined / "multiqc_report.html").stat().st_size > 0, "Empty MultiQC report")
    tables = list((combined / "multiqc_data").glob("multiqc_fastqc.*"))
    tables = [p for p in tables if p.suffix in (".txt", ".tsv")]
    ena.require(len(tables) == 1, "Expected one MultiQC FastQC table")
    with tables[0].open(encoding="utf8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        next(reader)
        names = [row[0] for row in reader if row]
    ena.require(sorted(names) == sorted(expected), f"MultiQC sample mismatch: {names}")
    details = {}
    for run, count in expected.items():
        with zipfile.ZipFile(folder / f"{run}_fastqc.zip") as archive:
            ena.require(archive.testzip() is None, "Damaged FastQC archive")
            data = archive.read(f"{run}_fastqc/fastqc_data.txt").decode()
        stats = dict(line.split("\t", 1) for line in data.split(">>END_MODULE")[0].splitlines() if "\t" in line)
        ena.require(stats["Filename"] == f"{run}.fastq.gz" and int(stats["Total Sequences"]) == count
                    and stats["Sequence length"] == "50", f"{run}: unexpected identity, depth or length")
        details[run] = [line for line in data.splitlines() if line.startswith(">>") and "\t" in line]
        ena.require(any(line.startswith(">>Per base sequence quality\t") for line in details[run])
                    and any(line.startswith(">>Adapter Content\t") for line in details[run]), "Missing QC module")
        print(run, count, "reads;", " | ".join(details[run]))
    (out / "module_status.json").write_text(json.dumps(details, indent=2) + "\n", encoding="utf8")
    print(f"PASS: {len(expected)} matching QC report sets. Review flags in module_status.json against the criteria in docs/phase5-qc.md.")


if __name__ == "__main__":
    action, path = sys.argv[1:]
    path = Path(path)
    if action == "preflight":
        preflight(path)
    elif action == "fixture":
        fixture(path)
    elif action in ("smoke", "pilot", "batch"):
        counts = {r: v["fastq"]["reads"] for r, v in records().items()}
        expected = {"smoke": {"synthetic": COUNT}, "pilot": {PILOT: counts[PILOT]}, "batch": counts}
        reconcile(path, expected[action])
    else:
        raise SystemExit("Unknown QC action")
