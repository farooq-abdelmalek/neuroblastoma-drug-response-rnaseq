#!/usr/bin/env python3
"""Reconcile completed SRA acquisition evidence; optionally rehash local FASTQs."""
import argparse
import hashlib
import json
from pathlib import Path
import re

import acquire_fastq as ena
import acquire_sra as batch
import acquire_sra_pilot as sra


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw-dir", type=Path, help="Also verify every actual FASTQ SHA-256")
    args = parser.parse_args()
    evidence = ena.ROOT / "metadata/acquisition"
    report = json.loads((evidence / "sra_acquisition_summary.json").read_text(encoding="utf8"))
    sources_path = evidence / "sra_sources.json"
    live = evidence / "ena_sra_live.tsv"
    sources = json.loads(sources_path.read_text(encoding="utf8"))
    # Git stores this TSV with LF. Normalize checkout-only CRLF for Windows audits.
    manifest_sha = hashlib.sha256(ena.MANIFEST.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    rows = ena.validate_manifest(ena.parse_tsv(ena.MANIFEST.read_text(encoding="utf8"), ena.FIELDS),
                                 ena.parse_tsv(ena.DESIGN.read_text(encoding="utf8")))
    ena.compare_live(rows, ena.parse_tsv(live.read_text(encoding="utf8"), ena.FIELDS))
    ena.require(report["status"] == "complete" and report["live_metadata_comparison"] == "PASS"
                and report["image"] == sra.IMAGE and report["ena_manifest_sha256"] == manifest_sha,
                "Invalid summary or manifest identity")
    ena.require(report["live_metadata_sha256"] == ena.hash_file(live, "sha256")
                and report["source_manifest_sha256"] == ena.hash_file(sources_path, "sha256"),
                "Evidence file SHA-256 mismatch")
    expected = ena.by_run(rows)
    actual = ena.by_run(report["files"], "run")
    ena.require(set(expected) == set(actual) == set(sources), "Missing or unexpected runs")
    ena.require(sources[sra.RUN] == sra.SOURCE and actual[sra.RUN]["fastq"]["sha256"] == batch.PILOT_SHA
                and actual[sra.RUN]["sra_sha256"] == batch.PILOT_SRA_SHA, "Pilot provenance mismatch")
    for run, row in expected.items():
        source, result = sources[run], actual[run]
        ena.require(source["url"] == f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
                    and source["bytes"] > 0 and source["version_id"] not in ("", "null")
                    and re.fullmatch(r'"[0-9a-f]{32}(-[0-9]+)?"', source["etag"]), "Invalid source identity")
        batch.verify_report(result, row, source, manifest_sha)
        ena.require(result["ena_md5"] == row["fastq_md5"]
                    and result["ena_md5_comparison"] == "not applicable to regenerated FASTQ", "Misstated ENA MD5")
    for key, total in (("reads", 340194313), ("bases", 17009715650), ("bytes", 17547811763)):
        ena.require(sum(r["fastq"][key] for r in actual.values()) == report[f"verified_{key}"] == total,
                    f"Unexpected {key} totals")
    ena.require(report["verified_bytes"] <= batch.CAP and len({r["fastq"]["sha256"] for r in actual.values()}) == 16,
                "Storage cap or duplicate file hash")
    print("PASS: 16 run identities, exact live metadata, source identities, all validation records and aggregate totals")
    if args.raw_dir:
        ena.require({p.name for p in args.raw_dir.glob("*.fastq.gz")} == {f"{r}.fastq.gz" for r in actual},
                    "Unexpected or missing finalized FASTQs")
        for run, result in sorted(actual.items()):
            batch.check_fastq(args.raw_dir / f"{run}.fastq.gz", result)
            print(f"{run}: SHA-256 PASS", flush=True)
        print("PASS: all 16 actual FASTQs match acquisition evidence")


if __name__ == "__main__":
    main()
