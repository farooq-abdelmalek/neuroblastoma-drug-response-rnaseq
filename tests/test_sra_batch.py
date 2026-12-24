"""Synthetic batch regression checks; no Docker, network or biological data."""
import copy
import gzip
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import acquire_sra as m


class BatchTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.row = {"run_accession": "SRR0000001", "read_count": "1", "base_count": "50",
                    "fastq_bytes": "200", "fastq_md5": "0" * 32}
        self.source = {"url": "https://example.test/fixture", "bytes": 3, "etag": '"fixture"', "version_id": "test"}
        self.record = b"@fixture\n" + b"ACGTN"*10 + b"\n+\n" + b"IJ"*25 + b"\n"
        self.archive = self.root / "fixture.sra"
        self.archive.write_bytes(b"abc")
        self.candidate = self.root / "fixture.fastq.gz.part"
        self.candidate.write_bytes(gzip.compress(self.record, mtime=0))
        self.final = self.root / "fixture.fastq.gz"
        self.report = {"run": self.row["run_accession"], "source": self.source, "image": m.sra.IMAGE,
                       "ena_manifest_sha256": "fixture", "vdb_validate": "PASS",
                       "sra_sha256": m.ena.hash_file(self.archive, "sha256"),
                       "fastq": m.sra.validate_fastq(self.candidate, 1, 50)}

    def tearDown(self):
        self.tmp.cleanup()

    def test_promote_resume_cleanup(self):
        m.verify_report(self.report, self.row, self.source, "fixture")
        m.promote(self.candidate, self.final, self.report)
        m.promote(self.candidate, self.final, self.report)
        m.discard_archive(self.archive, self.report)
        m.discard_archive(self.archive, self.report)
        self.assertTrue(self.final.exists())
        self.assertFalse(self.archive.exists())

    def test_preserve_corrupt_archive(self):
        self.archive.write_bytes(b"xyz")
        with self.assertRaises(ValueError):
            m.discard_archive(self.archive, self.report)
        self.assertTrue(self.archive.exists())

    def test_preserve_invalid_fastq(self):
        self.candidate.write_bytes(b"bad")
        with self.assertRaises(ValueError):
            m.promote(self.candidate, self.final, self.report)
        self.assertFalse(self.final.exists())
        self.assertTrue(self.candidate.exists())

    def test_conflict(self):
        self.final.write_bytes(self.candidate.read_bytes())
        with self.assertRaises(ValueError):
            m.promote(self.candidate, self.final, self.report)

    def test_report_mismatch(self):
        for field, value in (("reads", 2), ("read_length", 49), ("bytes", m.CAP+1), ("sha256", "bad")):
            report = copy.deepcopy(self.report)
            report["fastq"][field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                m.verify_report(report, self.row, self.source, "fixture")

    def test_frozen_sources(self):
        rows = [self.row, {"run_accession": m.sra.RUN}]
        path = self.root / "sources.json"
        head = lambda run: m.sra.SOURCE if run == m.sra.RUN else self.source
        self.assertEqual(m.freeze_sources(rows, path, head)[m.sra.RUN], m.sra.SOURCE)
        m.freeze_sources(rows, path, head)
        self.source["version_id"] = "changed"
        with self.assertRaises(ValueError):
            m.freeze_sources(rows, path, head)

    def test_preflight_cap(self):
        with self.assertRaises(ValueError):
            m.preflight(self.root, self.root, m.CAP+1, 0)
        with patch.object(m.shutil, "disk_usage", return_value=type("Usage", (), {"free": 30*m.ena.GIB})()):
            with self.assertRaises(ValueError):
                m.preflight(self.root, self.root, 0, 0)

    def test_mock_acquisition_and_restart(self):
        raw, work, records = (self.root / p for p in ("raw", "work", "records"))
        for folder in (raw, work, records):
            folder.mkdir()
        def download(archive, partial, source):
            archive.write_bytes(b"abc")
        def convert(folder, candidate, log, run, limit):
            candidate.write_bytes(gzip.compress(self.record, mtime=0))
        with patch.object(m.sra, "download", side_effect=download) as transfer, \
             patch.object(m.sra, "convert", side_effect=convert), patch.object(m.subprocess, "run"):
            first = m.acquire_run(self.row, self.source, raw, work, records, "fixture", 200)
            second = m.acquire_run(self.row, self.source, raw, work, records, "fixture", 200)
            self.assertEqual(first, second)
            self.assertEqual(transfer.call_count, 1)
        self.assertTrue((raw / "SRR0000001.fastq.gz").exists())
        self.assertFalse((work / "SRR0000001/SRR0000001.sra").exists())


if __name__ == "__main__":
    unittest.main()
