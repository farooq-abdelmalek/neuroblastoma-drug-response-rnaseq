#!/usr/bin/env python3
"""Pilot only: verify and extract the public full-quality SRA run SRR6127388."""
import argparse
import gzip
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import urllib.request

import acquire_fastq as ena

RUN = "SRR6127388"
URL = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{RUN}/{RUN}"
SIZE = 655449113
ETAG = '"9a5aac593c4ef6a2f418dd8f7126e5c8-79"'
VERSION = "aw1OmBvwCJCpYedeeM7coi3gzDRDfsgJ"
IMAGE = "ncbi/sra-tools@sha256:1bf9aa259adc315df1cf9d6f8e9d5de7146f1d167e4b7abdc7a61438423da795"
MAX_FASTQ = 2 * ena.GIB
SOURCE = {"url": URL, "bytes": SIZE, "etag": ETAG, "version_id": VERSION}


def verify_response(response, offset, source=SOURCE):
    size = source["bytes"]
    ena.require(response.geturl() == source["url"], "Unexpected SRA response URL")
    ena.require(response.status == (206 if offset else 200), "Unexpected HTTP status")
    h = response.headers
    ena.require(h.get("ETag") == source["etag"] and h.get("x-amz-version-id") == source["version_id"],
                "SRA object identity changed")
    ena.require(h.get("Content-Length") == str(size - offset), "SRA response size mismatch")
    if offset:
        ena.require(h.get("Content-Range") == f"bytes {offset}-{size-1}/{size}",
                    "Invalid resume response range")


def download(archive, partial, source=SOURCE):
    size = source["bytes"]
    if archive.exists():
        ena.require(not partial.exists() and archive.stat().st_size == size,
                    "Existing archive/partial conflict")
        return
    offset = partial.stat().st_size if partial.exists() else 0
    ena.require(offset <= size, "Oversized partial archive")
    if offset < size:
        headers = {"If-Match": source["etag"], "Accept-Encoding": "identity"}
        if offset:
            headers["Range"] = f"bytes={offset}-"
        req = urllib.request.Request(source["url"], headers=headers)
        with urllib.request.urlopen(req, timeout=60) as response:
            verify_response(response, offset, source)
            with partial.open("ab") as out:
                while chunk := response.read(4 * 1024 * 1024):
                    offset += len(chunk)
                    ena.require(offset <= size, "SRA transfer exceeded expected size")
                    out.write(chunk)
                    if offset % (64 * 1024 * 1024) < len(chunk) or offset == size:
                        print(f"SRA transfer: {offset/size:.1%}", flush=True)
                ena.require(offset == size, "Incomplete SRA transfer; rerun to resume")
    partial.rename(archive)


def validate_fastq(path, expected_reads, expected_bases):
    reads = bases = varied_quality = 0
    valid_seq = re.compile(rb"[ACGTNacgtn]{50}")
    valid_qual = re.compile(rb"[!-~]{50}")
    with gzip.open(path, "rb") as stream:
        while header := stream.readline():
            sequence, plus, quality = (stream.readline() for _ in range(3))
            ena.require(all(x.endswith(b"\n") for x in (header, sequence, plus, quality)),
                        "Truncated FASTQ record")
            ena.require(header.startswith(b"@") and len(header) > 2 and plus.startswith(b"+"),
                        "Malformed FASTQ header/separator")
            sequence, quality = sequence[:-1], quality[:-1]
            ena.require(valid_seq.fullmatch(sequence) and valid_qual.fullmatch(quality),
                        "Unexpected sequence or quality length/characters")
            reads += 1
            bases += len(sequence)
            varied_quality += quality != quality[:1] * 50
    ena.require((reads, bases) == (expected_reads, expected_bases), "FASTQ read/base count mismatch")
    ena.require(varied_quality > 0, "All reads have constant quality within reads; investigate SRA Lite")
    return {"reads": reads, "bases": bases, "read_length": 50,
            "reads_with_variable_quality": varied_quality, "gzip": "PASS",
            "bytes": path.stat().st_size, "sha256": ena.hash_file(path, "sha256")}


def docker_command(pilot, tool, *args):
    return ["docker", "run", "--rm", "--network", "none", "--cpus", "2", "--memory", "4g",
            "--mount", f"type=bind,source={pilot},target=/input,readonly", IMAGE, tool, *args]


def convert(pilot, partial, log, run=RUN, limit=MAX_FASTQ):
    cmd = docker_command(pilot, "fastq-dump", "--stdout", "--split-spot", "--skip-technical",
                         f"/input/{run}.sra")
    with log.open("wb") as errors, partial.open("xb") as raw:
        with subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=errors) as child:
            try:
                with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as out:
                    while chunk := child.stdout.read(4 * 1024 * 1024):
                        out.write(chunk)
                        ena.require(raw.tell() <= limit, "FASTQ exceeded storage allocation")
                ena.require(child.wait() == 0, "fastq-dump failed; inspect conversion log")
            except BaseException:
                child.stdout.close()
                child.kill()
                raise
        ena.require(raw.tell() <= limit, "FASTQ exceeded storage allocation")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host-volume", required=True, type=Path)
    args = parser.parse_args()
    ena.require(sys.platform.startswith("linux"), "The SRA pilot requires Linux. The study used Ubuntu under WSL2.")
    rows = ena.validate_manifest(ena.parse_tsv(ena.MANIFEST.read_text(encoding="utf8"), ena.FIELDS),
                                 ena.parse_tsv(ena.DESIGN.read_text(encoding="utf8")))
    row = ena.by_run(rows)[RUN]
    root = ena.ROOT.parent / "data/GSE104526"
    provenance = root / "provenance"
    pilot = root / "sra_pilot" / RUN
    ena.require(provenance.is_dir() and provenance.resolve() == provenance,
                "Missing original ENA provenance")
    ena.compare_live(rows, ena.parse_tsv((provenance / "ena_live.tsv").read_text(encoding="utf8"), ena.FIELDS))
    ena.require(args.host_volume.is_dir() and os.path.ismount(args.host_volume), "Invalid host mount")
    # Keep entire original dataset estimate, future allowance, reserve, and pilot extras.
    need = ena.RESERVE + sum(int(r["fastq_bytes"]) for r in rows) + SIZE + MAX_FASTQ
    for volume in (root, args.host_volume):
        ena.require(shutil.disk_usage(volume).free >= need, f"Need {need/ena.GIB:.2f} GiB free on {volume}")
    print(f"Pilot storage preflight PASS: {need/ena.GIB:.2f} GiB including reserve", flush=True)
    lock = provenance / "acquisition.lock"
    with lock.open("x", encoding="utf8") as handle:
        handle.write(f"pid={os.getpid()} utc={ena.utc()}\n")
    try:
        pilot.mkdir(parents=True, exist_ok=True)
        ena.require(pilot.resolve() == pilot, "Refusing redirected pilot path")
        source_file = pilot / "source.json"
        archive, partial = pilot / f"{RUN}.sra", pilot / f"{RUN}.sra.part"
        fastq, fastq_partial = pilot / f"{RUN}.fastq.gz", pilot / f"{RUN}.fastq.gz.part"
        for path in (source_file, archive, partial, fastq, fastq_partial):
            ena.require(not path.is_symlink() and (not path.exists() or path.is_file()), f"Unsafe path: {path.name}")
        if source_file.exists():
            ena.require(json.loads(source_file.read_text(encoding="utf8")) == SOURCE, "Stored source mismatch")
        else:
            ena.require(not any((archive.exists(), partial.exists(), fastq.exists(), fastq_partial.exists())),
                        "Existing files without source provenance")
            ena.atomic_json(source_file, SOURCE)
        ena.require(not fastq_partial.exists(), "Failed FASTQ partial exists; review before rerun")
        report = {"status": "in_progress", "started_utc": ena.utc(), "run": RUN,
                  "source": SOURCE, "image": IMAGE, "ena_md5": row["fastq_md5"],
                  "ena_md5_comparison": "not applicable to regenerated FASTQ",
                  "ena_manifest_sha256": ena.hash_file(ena.MANIFEST, "sha256")}
        report_path = pilot / "pilot_summary.json"
        try:
            ena.atomic_json(report_path, report)
            print(f"Downloading {RUN} (625 MiB); may take several minutes", flush=True)
            download(archive, partial)
            report["sra_sha256"] = ena.hash_file(archive, "sha256")
            print("Validating SRA archive offline", flush=True)
            with (pilot / "vdb_validate.log").open("wb") as log:
                subprocess.run(docker_command(pilot, "vdb-validate", f"/input/{RUN}.sra"),
                               stdout=log, stderr=subprocess.STDOUT, check=True)
            report["vdb_validate"] = "PASS"
            if not fastq.exists():
                print("Converting SRA to compressed FASTQ offline", flush=True)
                convert(pilot, fastq_partial, pilot / "fastq_dump.log")
            candidate = fastq if fastq.exists() else fastq_partial
            print("Validating every FASTQ record, quality string, and archive read/base counts", flush=True)
            report["fastq"] = validate_fastq(candidate, int(row["read_count"]), int(row["base_count"]))
            if not fastq.exists():
                fastq_partial.rename(fastq)
            report["status"] = "complete_pilot_only"
            print("PILOT PASS (one run only)", flush=True)
        except BaseException as exc:
            report["status"] = "incomplete"
            report["error"] = str(exc)
            raise
        finally:
            report["finished_utc"] = ena.utc()
            ena.atomic_json(report_path, report)
            print(f"Pilot report: {report_path}", flush=True)
    finally:
        lock.unlink()


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, RuntimeError, subprocess.SubprocessError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
