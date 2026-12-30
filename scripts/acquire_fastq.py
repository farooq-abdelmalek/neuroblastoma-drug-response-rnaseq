#!/usr/bin/env python3
"""Download and verify GSE104526 FASTQs against the frozen ENA manifest (metadata/ena_PRJNA412925.tsv)."""
import argparse
import csv
import datetime as dt
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time
import urllib.parse
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
FIELDS = (
    "run_accession", "study_accession", "secondary_study_accession",
    "experiment_accession", "sample_accession", "sample_alias",
    "experiment_title", "instrument_model", "library_strategy",
    "library_selection", "library_layout", "read_count", "base_count",
    "fastq_bytes", "fastq_md5", "fastq_ftp",
)
API_URL = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + urllib.parse.urlencode({
    "accession": "PRJNA412925", "result": "read_run", "fields": ",".join(FIELDS),
    "format": "tsv",
})
GIB = 1024 ** 3
RESERVE = 65 * GIB  # 35 GiB allowance beyond reads + 30 GiB free-space floor.
MANIFEST = ROOT / "metadata/ena_PRJNA412925.tsv"
DESIGN = ROOT / "metadata/GSE104526_design.tsv"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def parse_tsv(text, expected_fields=None):
    reader = csv.DictReader(io.StringIO(text), delimiter="\t")
    require(reader.fieldnames is not None, "Missing TSV header")
    require(len(set(reader.fieldnames)) == len(reader.fieldnames), "Duplicate TSV header")
    if expected_fields is not None:
        require(set(reader.fieldnames) == set(expected_fields), "Unexpected ENA columns")
    rows = list(reader)
    require(rows and all(None not in row and all(v is not None and v != "" for v in row.values())
                         for row in rows), "Blank or malformed TSV row")
    return rows


def by_run(rows, key="run_accession"):
    mapping = {row[key]: row for row in rows}
    require(len(mapping) == len(rows), "Duplicate run accession")
    return mapping


def validate_manifest(rows, design):
    a, d = by_run(rows), by_run(design, "run")
    require(len(a) == len(d) == 16 and set(a) == set(d), "The ENA manifest and metadata/GSE104526_design.tsv must list the same 16 runs.")
    require(len({x["sample_alias"] for x in rows}) == 16, "Duplicate GEO sample")
    require(len({x["sample_accession"] for x in rows}) == 16, "Duplicate BioSample")
    require(len({x["experiment_accession"] for x in rows}) == 16, "Duplicate experiment")
    for run, row in a.items():
        ref = d[run]
        require(re.fullmatch(r"SRR[0-9]+", run), "Invalid run identifier")
        require(row["study_accession"] == "PRJNA412925" and
                row["secondary_study_accession"] == "SRP119279", f"{run}: study mismatch")
        require((row["sample_alias"], row["sample_accession"], row["experiment_accession"]) ==
                (ref["gsm"], ref["biosample"], ref["experiment"]), f"{run}: identity mismatch")
        require(row["experiment_title"] == f'Illumina HiSeq 2500 sequencing: {ref["gsm"]}: {ref["geo_title"]} Homo sapiens RNA-Seq',
                f"{run}: title mismatch")
        require(row["library_layout"] == "SINGLE" and row["library_strategy"] == "RNA-Seq"
                and row["instrument_model"] == "Illumina HiSeq 2500" and row["library_selection"] == "cDNA",
                f"{run}: library metadata conflict")
        require(all(re.fullmatch(r"[1-9][0-9]*", row[key]) for key in ("read_count", "base_count", "fastq_bytes")),
                f"{run}: invalid file counts")
        require((row["read_count"], row["base_count"], row["fastq_bytes"]) ==
                (ref["spots"], ref["bases"], ref["fastq_bytes"]), f"{run}: archive counts differ")
        require(int(row["base_count"]) == 50 * int(row["read_count"]), f"{run}: archived read length conflict")
        require(re.fullmatch(r"[0-9a-f]{32}", row["fastq_md5"]), f"{run}: invalid checksum")
        expected_path = f"ftp.sra.ebi.ac.uk/vol1/fastq/{run[:6]}/00{run[-1]}/{run}/{run}.fastq.gz"
        require(row["fastq_ftp"] == expected_path, f"{run}: unexpected FASTQ path")
    require(sum(int(x["fastq_bytes"]) for x in rows) == 15999909777, "Total bytes mismatch")
    require(sum(int(x["read_count"]) for x in rows) == 340194313, "Total reads mismatch")
    require(len({x["fastq_ftp"] for x in rows}) == 16, "Duplicate file path")
    return [a[r] for r in sorted(a)]


def compare_live(expected, live):
    actual = by_run(live)
    wanted = by_run(expected)
    require(set(actual) == set(wanted), "Live ENA run set changed")
    for run, row in wanted.items():
        changed = [key for key in FIELDS if row[key] != actual[run][key]]
        require(not changed, f"{run}: ENA values changed: {', '.join(changed)}. Review before downloading.")


def fetch_metadata():
    req = urllib.request.Request(API_URL, headers={"User-Agent": "GSE104526-reproducible-acquisition/0.1"})
    with urllib.request.urlopen(req, timeout=60) as response:
        require(urllib.parse.urlparse(response.geturl()).scheme == "https", "ENA metadata redirected to non-HTTPS")
        raw = response.read(2_000_001)
    require(len(raw) <= 2_000_000, "Unexpectedly large ENA response")
    return raw


def hash_file(path, algorithm):
    h = hashlib.new(algorithm)
    with path.open("rb") as stream:
        while chunk := stream.read(4 * 1024 * 1024):
            h.update(chunk)
    return h.hexdigest()


def verify_file(path, row):
    require(path.is_file() and not path.is_symlink(), f"Not a regular file: {path.name}")
    size = path.stat().st_size
    require(size == int(row["fastq_bytes"]), f"{path.name}: size mismatch")
    md5 = hash_file(path, "md5")
    require(md5 == row["fastq_md5"], f"{path.name}: MD5 mismatch")
    # Read the complete compressed stream to verify gzip decoding and CRC/trailer.
    try:
        with gzip.open(path, "rb") as stream:
            while stream.read(4 * 1024 * 1024):
                pass
    except (OSError, EOFError) as exc:
        raise ValueError(f"{path.name}: gzip integrity failure") from exc
    return {"run": row["run_accession"], "bytes": size, "md5": md5, "gzip": "PASS"}


def paths(raw, row):
    final = raw / (row["run_accession"] + ".fastq.gz")
    partial = raw / (final.name + ".part")
    require(not final.is_symlink() and not partial.is_symlink(), f"Refusing symlink: {final.name}")
    require(not (final.exists() and partial.exists()), f"Both final and partial exist: {final.name}; review")
    return final, partial


def missing_bytes(raw, rows):
    total = 0
    for row in rows:
        final, partial = paths(raw, row)
        candidate = final if final.exists() else partial
        count = candidate.stat().st_size if candidate.exists() else 0
        expected = int(row["fastq_bytes"])
        require(count <= expected and (not final.exists() or count == expected),
                f"{candidate.name}: unexpected file size")
        total += expected - count
    return total


def preflight(raw, rows, host_volume):
    need = missing_bytes(raw, rows) + RESERVE
    require(host_volume.is_dir() and os.path.ismount(host_volume), "Host volume must be a mounted filesystem")
    for volume in (raw, host_volume):
        free = shutil.disk_usage(volume).free
        require(free >= need, f"Insufficient space on {volume}: {free/GIB:.2f} GiB free; {need/GIB:.2f} required")
    print(f"Storage preflight passed: {need/GIB:.2f} GiB required including reserve", flush=True)


def curl_transfer(url, partial, expected_bytes):
    # Retry individual invocations so curl calculates a fresh resume offset.
    for attempt in range(1, 4):
        if partial.exists() and partial.stat().st_size >= expected_bytes:
            return
        command = ["curl", "--fail", "--location", "--proto", "=https", "--proto-redir", "=https",
                   "--connect-timeout", "30", "--speed-limit", "1024", "--speed-time", "120",
                   "--max-filesize", str(expected_bytes), "--continue-at", "-",
                   "--output", str(partial), url]
        result = subprocess.run(command, check=False)
        if result.returncode == 0:
            return
        if attempt < 3:
            time.sleep(2 ** attempt)
    raise RuntimeError(f"Transfer interrupted after three attempts: {partial.name}. Rerun to resume.")


def acquire_one(raw, row, transfer=curl_transfer, verify_only=False):
    final, partial = paths(raw, row)
    if final.exists():
        return dict(verify_file(final, row), status="verified_existing")
    require(not verify_only, f"Missing finalized FASTQ: {final.name}")
    expected = int(row["fastq_bytes"])
    require(not partial.exists() or partial.is_file(), f"Not a regular partial: {partial.name}")
    if not partial.exists() or partial.stat().st_size < expected:
        transfer("https://" + row["fastq_ftp"], partial, expected)
    # A bad partial is retained for diagnosis. Never mark it complete.
    check = verify_file(partial, row)
    require(not final.exists(), f"Final file appeared concurrently: {final.name}")
    partial.rename(final)
    return dict(check, status="downloaded_verified")


def utc():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def atomic_json(path, value):
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")
    temp.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check-manifest", action="store_true", help="Validate tracked snapshot only; no network")
    mode.add_argument("--download", action="store_true", help="Compare live ENA report then acquire missing files")
    mode.add_argument("--verify-only", action="store_true", help="Revalidate local files and saved live metadata")
    parser.add_argument("--host-volume", type=Path, help="Verified backing Windows mount, e.g. /mnt/c")
    args = parser.parse_args()
    snapshot = MANIFEST.read_text(encoding="utf-8")
    rows = validate_manifest(parse_tsv(snapshot, FIELDS), parse_tsv(DESIGN.read_text(encoding="utf-8")))
    print(f"Manifest PASS: {len(rows)} single-end libraries, 15,999,909,777 compressed bytes", flush=True)
    if args.check_manifest:
        return
    require(sys.platform.startswith("linux"), "FASTQ download and file verification require Linux.")
    require(not args.download or (args.host_volume and shutil.which("curl")), "--download needs curl and --host-volume")
    root = ROOT.parent / "data/GSE104526"
    raw, provenance = root / "raw", root / "provenance"
    raw.mkdir(parents=True, exist_ok=True)
    provenance.mkdir(exist_ok=True)
    require(raw.resolve() == raw and provenance.resolve() == provenance, "Refusing redirected acquisition paths")
    lock = provenance / "acquisition.lock"
    with lock.open("x", encoding="utf-8") as handle:
        handle.write(f"pid={os.getpid()} utc={utc()}\n")
    summary_path = provenance / ("verification_summary.json" if args.verify_only else "acquisition_summary.json")
    run_summary_path = provenance / (dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ") + "-" + summary_path.name)
    summary = {"status": "in_progress", "started_utc": utc(),
               "snapshot_sha256": hash_file(MANIFEST, "sha256"), "ena_query": API_URL, "files": []}
    try:
        atomic_json(summary_path, summary)
        live_path = provenance / "ena_live.tsv"
        if args.download:
            preflight(raw, rows, args.host_volume)
            live_path.write_bytes(fetch_metadata())
        live = parse_tsv(live_path.read_text(encoding="utf-8"), FIELDS)
        compare_live(rows, live)
        summary["live_metadata_sha256"] = hash_file(live_path, "sha256")
        summary["live_metadata_comparison"] = "PASS"
        for row in rows:
            if args.download:
                preflight(raw, rows, args.host_volume)
            print(f'[{len(summary["files"])+1}/16] {row["run_accession"]}', flush=True)
            result = acquire_one(raw, row, verify_only=args.verify_only)
            summary["files"].append(result)
            atomic_json(summary_path, summary)
            print(f'{result["run"]}: {result["status"]}; MD5 and gzip PASS', flush=True)
        summary["verified_bytes"] = sum(x["bytes"] for x in summary["files"])
        summary["status"] = "complete"
        print(f'PASS: 16 FASTQs verified; {summary["verified_bytes"]} bytes. Report: {summary_path}', flush=True)
    except BaseException as exc:
        summary["status"] = "incomplete"
        summary["error"] = str(exc)
        raise
    finally:
        summary["finished_utc"] = utc()
        atomic_json(summary_path, summary)
        atomic_json(run_summary_path, summary)
        lock.unlink()


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, RuntimeError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
