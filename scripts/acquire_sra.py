#!/usr/bin/env python3
"""Retrieve the 16 runs in the GSE104526 manifest from public SRA, reusing the verified pilot."""
import argparse
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import urllib.request

import acquire_fastq as ena
import acquire_sra_pilot as sra

CAP = 25 * ena.GIB
PILOT_SHA = "0572c8be0c50491fc7eebc7b4146ad603dd66fce6edd592a633776ea243ac843"
PILOT_SRA_SHA = "509eea3d8a4b73ca67e7062d7e34dc7ed7ecf7a0fe7224cb4b99835bfe2db1df"


def load(path):
    return json.loads(path.read_text(encoding="utf8"))


def safe(path):
    ena.require(not path.is_symlink() and (not path.exists() or path.is_file()), f"Unsafe file: {path}")
    return path


def source_head(run):
    ena.require(re.fullmatch(r"SRR[0-9]+", run), "Invalid run")
    url = f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
    req = urllib.request.Request(url, method="HEAD", headers={"Accept-Encoding": "identity"})
    with urllib.request.urlopen(req, timeout=30) as response:
        h = response.headers
        ena.require(response.geturl() == url and response.status == 200, "Unexpected HEAD response")
        size = h.get("Content-Length", "")
        etag, version = h.get("ETag", ""), h.get("x-amz-version-id", "")
        ena.require(re.fullmatch(r"[1-9][0-9]*", size) and re.fullmatch(r'"[0-9a-f]{32}(-[0-9]+)?"', etag)
                    and version and version != "null", f"{run}: missing object identity")
        return {"url": url, "bytes": int(size), "etag": etag, "version_id": version}


def freeze_sources(rows, path, head=source_head):
    sources = {r["run_accession"]: head(r["run_accession"]) for r in rows}
    ena.require(sources[sra.RUN] == sra.SOURCE, "Pilot source changed since validation")
    if path.exists():
        ena.require(load(path) == sources, "Frozen SRA source identities changed; review")
    else:
        ena.atomic_json(path, sources)
    return sources


def verify_report(report, row, source, manifest_sha):
    run = row["run_accession"]
    ena.require(report["run"] == run and report["source"] == source and report["image"] == sra.IMAGE
                and report["ena_manifest_sha256"] == manifest_sha and report["vdb_validate"] == "PASS",
                f"{run}: provenance conflict")
    f = report["fastq"]
    ena.require(f["reads"] == int(row["read_count"]) and f["bases"] == int(row["base_count"])
                and f["read_length"] == 50 and f["gzip"] == "PASS"
                and 0 < f["reads_with_variable_quality"] <= f["reads"] and 0 < f["bytes"] <= CAP,
                f"{run}: validation report conflict")
    for digest in (f["sha256"], report["sra_sha256"]):
        ena.require(re.fullmatch(r"[0-9a-f]{64}", digest), "Invalid SHA-256")


def check_fastq(path, report):
    safe(path)
    ena.require(path.is_file() and path.stat().st_size == report["fastq"]["bytes"]
                and ena.hash_file(path, "sha256") == report["fastq"]["sha256"],
                f"{path.name}: FASTQ no longer matches validation evidence")


def promote(candidate, final, report):
    ena.require(not (candidate.exists() and final.exists()), f"Conflicting FASTQs: {final.name}")
    if final.exists():
        check_fastq(final, report)
    else:
        check_fastq(candidate, report)
        candidate.rename(final)


def discard_archive(archive, report):
    """Only a named, hash-verified temporary archive; never delete FASTQs."""
    safe(archive)
    if archive.exists():
        ena.require(archive.stat().st_size == report["source"]["bytes"]
                    and ena.hash_file(archive, "sha256") == report["sra_sha256"],
                    f"{archive.name}: refusing to remove unmatched archive")
        archive.unlink()


def preflight(root, host, retained, archive_bytes):
    ena.require(0 <= retained <= CAP, "25 GiB retained FASTQ cap exceeded")
    need = ena.RESERVE + CAP - retained + archive_bytes
    for volume in (root, host):
        ena.require(shutil.disk_usage(volume).free >= need,
                    f"Need {need/ena.GIB:.2f} GiB free on {volume}; storage stop")
    print(f"Storage PASS: {need/ena.GIB:.2f} GiB required including reserve", flush=True)


def acquire_run(row, source, raw, work, records, manifest_sha, limit):
    run = row["run_accession"]
    final = safe(raw / f"{run}.fastq.gz")
    folder = work / run
    folder.mkdir(exist_ok=True)
    ena.require(folder.resolve() == folder, "Redirected scratch path")
    archive = safe(folder / f"{run}.sra")
    partial = safe(folder / f"{run}.sra.part")
    candidate = safe(folder / f"{run}.fastq.gz.part")
    record = safe(records / f"{run}.json")
    if record.exists():
        report = load(record)
        verify_report(report, row, source, manifest_sha)
        ena.require(report["fastq"]["bytes"] <= limit or final.exists(), "FASTQ cap exceeded on resume")
    else:
        ena.require(not final.exists() and not candidate.exists(), f"{run}: unverified FASTQ exists; review")
        sra.download(archive, partial, source)
        report = {"run": run, "source": source, "image": sra.IMAGE, "started_utc": ena.utc(),
                  "ena_manifest_sha256": manifest_sha, "ena_md5": row["fastq_md5"],
                  "ena_md5_comparison": "not applicable to regenerated FASTQ",
                  "sra_sha256": ena.hash_file(archive, "sha256")}
        print("Validating archive and converting offline", flush=True)
        with safe(folder / "vdb_validate.log").open("wb") as log:
            subprocess.run(sra.docker_command(folder, "vdb-validate", f"/input/{run}.sra"),
                           stdout=log, stderr=subprocess.STDOUT, check=True)
        report["vdb_validate"] = "PASS"
        sra.convert(folder, candidate, safe(folder / "fastq_dump.log"), run, limit)
        print("Validating complete FASTQ", flush=True)
        report["fastq"] = sra.validate_fastq(candidate, int(row["read_count"]), int(row["base_count"]))
        verify_report(report, row, source, manifest_sha)
        report["finished_utc"] = ena.utc()
        ena.atomic_json(record, report)
    promote(candidate, final, report)
    discard_archive(archive, report)
    return report


def reuse_pilot(row, source, root, raw, records, manifest_sha):
    run = sra.RUN
    folder = root / "sra_pilot" / run
    ena.require(folder.resolve() == folder, "Redirected pilot directory")
    report = load(safe(folder / "pilot_summary.json"))
    ena.require(report["status"] == "complete_pilot_only" and report["fastq"]["sha256"] == PILOT_SHA
                and report["sra_sha256"] == PILOT_SRA_SHA, "Pilot differs from reviewed evidence")
    verify_report(report, row, source, manifest_sha)
    record = safe(records / f"{run}.json")
    if record.exists():
        ena.require(load(record) == report, "Pilot report changed")
    else:
        ena.atomic_json(record, report)
    promote(safe(folder / f"{run}.fastq.gz"), safe(raw / f"{run}.fastq.gz"), report)
    discard_archive(folder / f"{run}.sra", report)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--host-volume", type=Path, required=True)
    parser.add_argument("--discard-verified-sra", action="store_true", required=True,
                        help="Authorize removing only temporary SRA archives after verified FASTQ promotion")
    args = parser.parse_args()
    ena.require(sys.platform.startswith("linux"), "Run in Ubuntu")
    ena.require(args.host_volume.is_dir() and os.path.ismount(args.host_volume), "Invalid backing mount")
    rows = ena.validate_manifest(ena.parse_tsv(ena.MANIFEST.read_text(encoding="utf8"), ena.FIELDS),
                                 ena.parse_tsv(ena.DESIGN.read_text(encoding="utf8")))
    manifest_sha = ena.hash_file(ena.MANIFEST, "sha256")
    root = ena.ROOT.parent / "data/GSE104526"
    raw, provenance, work = root / "raw", root / "provenance", root / "sra_work"
    records = provenance / "sra_records"
    for path in (root, raw, provenance, work, records):
        path.mkdir(exist_ok=True)
        ena.require(path.resolve() == path, "Redirected data directory")
    lock = provenance / "acquisition.lock"
    with lock.open("x", encoding="utf8") as handle:
        handle.write(f"pid={os.getpid()} utc={ena.utc()}\n")
    summary = {"status": "in_progress", "started_utc": ena.utc(), "image": sra.IMAGE,
               "ena_manifest_sha256": manifest_sha, "files": []}
    summary_path = safe(provenance / "sra_acquisition_summary.json")
    try:
        # Recheck the preserved exact live ENA report and refresh it before downloading.
        ena.compare_live(rows, ena.parse_tsv((provenance / "ena_live.tsv").read_text(encoding="utf8"), ena.FIELDS))
        live = ena.fetch_metadata()
        ena.compare_live(rows, ena.parse_tsv(live.decode("utf8"), ena.FIELDS))
        safe(provenance / "ena_sra_live.tsv").write_bytes(live)
        summary["live_metadata_comparison"] = "PASS"
        summary["live_metadata_sha256"] = ena.hash_file(provenance / "ena_sra_live.tsv", "sha256")
        print("Freezing all 16 SRA object identities (HEAD only)", flush=True)
        sources = freeze_sources(rows, safe(provenance / "sra_sources.json"))
        summary["source_manifest_sha256"] = ena.hash_file(provenance / "sra_sources.json", "sha256")
        permitted = {f'{r["run_accession"]}.fastq.gz' for r in rows}
        existing = list(raw.glob("*.fastq.gz"))
        ena.require(all(p.name in permitted and (records / (p.name.removesuffix(".fastq.gz") + ".json")).is_file()
                        for p in existing), "Unexpected or unproven FASTQ in raw directory")
        retained = sum(safe(p).stat().st_size for p in existing)
        pilot = root / "sra_pilot" / sra.RUN / f"{sra.RUN}.fastq.gz"
        if pilot.exists():
            retained += safe(pilot).stat().st_size
        preflight(root, args.host_volume, retained, max(s["bytes"] for s in sources.values()))
        for row in rows:
            run = row["run_accession"]
            print(f'[{len(summary["files"])+1}/16] {run}', flush=True)
            source = sources[run]
            final_exists = (raw / f"{run}.fastq.gz").exists()
            if run == sra.RUN:
                report = reuse_pilot(row, source, root, raw, records, manifest_sha)
            else:
                preflight(root, args.host_volume, retained, source["bytes"])
                limit = min(CAP - retained, 2 * int(row["fastq_bytes"]))
                ena.require(final_exists or limit > 0, "No remaining compressed FASTQ allocation")
                report = acquire_run(row, source, raw, work, records, manifest_sha, limit)
                if not final_exists:
                    retained += report["fastq"]["bytes"]
            summary["files"].append(report)
            ena.atomic_json(summary_path, summary)
            print(f'{run}: PASS; {report["fastq"]["reads"]} reads', flush=True)
        summary["verified_bytes"] = sum(r["fastq"]["bytes"] for r in summary["files"])
        summary["verified_reads"] = sum(r["fastq"]["reads"] for r in summary["files"])
        summary["verified_bases"] = sum(r["fastq"]["bases"] for r in summary["files"])
        ena.require(len(summary["files"]) == 16 and summary["verified_reads"] == 340194313
                    and summary["verified_bases"] == 17009715650 and summary["verified_bytes"] <= CAP,
                    "Final dataset totals mismatch")
        summary["status"] = "complete"
        print("PASS: all 16 SRA-derived FASTQs verified", flush=True)
    except BaseException as exc:
        summary["status"] = "incomplete"
        summary["error"] = str(exc)
        raise
    finally:
        summary["finished_utc"] = ena.utc()
        ena.atomic_json(summary_path, summary)
        lock.unlink()
        print(f"Report: {summary_path}", flush=True)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, RuntimeError, subprocess.SubprocessError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
