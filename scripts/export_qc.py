"""Copy a small set of existing Phase 5 reports and header examples for review."""
import argparse
import gzip
from pathlib import Path
import zipfile

from qc_check import ena, records


def export(base, raw, target, runs):
    batch = base / "batch"
    files = [batch / "module_status.json", batch / "multiqc/multiqc_report.html", base / "revision.txt"]
    for tool in ("fastqc", "multiqc"):
        lock = base / (tool + ".image")
        pin = ena.ROOT / "metadata/qc" / lock.name
        ena.require(lock.read_text().strip() == pin.read_text().strip(), f"{tool} digest mismatch")
        files.extend([lock, base / (tool + ".version")])
    tables = [p for p in (batch / "multiqc/multiqc_data").glob("multiqc_fastqc.*")
              if p.suffix in (".txt", ".tsv")]
    ena.require(len(tables) == 1, "Missing or ambiguous MultiQC FastQC table")
    files.extend(tables)
    files.extend(batch.glob("trace-*.tsv"))
    files.append(base / "smoke/fastqc/synthetic_fastqc.zip")
    headers = []
    for run in sorted(runs):
        files.append(batch / "fastqc" / (run + "_fastqc.zip"))
        with gzip.open(raw / (run + ".fastq.gz"), "rt", encoding="ascii") as stream:
            header = stream.readline(2048)
        ena.require(header.startswith("@") and header.endswith("\n"), f"{run} invalid first header")
        headers.append(run + "\t" + header)
    ena.require(all(p.is_file() and not p.is_symlink() for p in files), "Missing or linked report")
    with zipfile.ZipFile(target, "x", compression=zipfile.ZIP_DEFLATED) as out:
        for path in files:
            out.write(path, path.relative_to(base).as_posix())
        out.writestr("first_headers.tsv", "run\theader\n" + "".join(headers))
    with zipfile.ZipFile(target) as bundle:
        ena.require(bundle.testzip() is None, "QC package CRC error")
    print(f"Exported {len(runs)} QC reports and MultiQC evidence to {target} ({target.stat().st_size:,} bytes)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", type=Path)
    args = parser.parse_args()
    root = ena.ROOT.parent
    export(root / "results/GSE104526/qc", root / "data/GSE104526/raw", args.target, records())
