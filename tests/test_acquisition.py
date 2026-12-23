"""Offline regression tests; no archive files or network required."""
import copy
import gzip
import hashlib
import importlib.util
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

root = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("acquire_fastq", root / "scripts/acquire_fastq.py")
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


class ManifestTests(unittest.TestCase):
    def setUp(self):
        self.rows = m.parse_tsv(m.MANIFEST.read_text(encoding="utf8"), m.FIELDS)
        self.design = m.parse_tsv(m.DESIGN.read_text(encoding="utf8"))

    def test_complete_order_independent(self):
        self.assertEqual(len(m.validate_manifest(list(reversed(self.rows)), self.design)), 16)
        m.compare_live(self.rows, list(reversed(self.rows)))

    def test_missing_and_duplicate(self):
        for bad in (self.rows[:-1], self.rows[:-1] + [self.rows[0]]):
            with self.subTest(bad=len(bad)), self.assertRaises(ValueError):
                m.validate_manifest(bad, self.design)

    def test_wrong_identity_layout_path_counts_md5(self):
        for key, value in (("sample_alias", "GSM9999999"), ("library_layout", "PAIRED"),
                           ("fastq_ftp", "other.example/file"), ("fastq_bytes", "10"), ("fastq_md5", "bad")):
            bad = copy.deepcopy(self.rows)
            bad[0][key] = value
            with self.subTest(key=key), self.assertRaises(ValueError):
                m.validate_manifest(bad, self.design)

    def test_live_checksum_change(self):
        bad = copy.deepcopy(self.rows)
        bad[0]["fastq_md5"] = "0"*32
        with self.assertRaisesRegex(ValueError, "ENA values changed"):
            m.compare_live(self.rows, bad)

    def test_bad_tsv(self):
        for text in ("a\ta\n1\t2\n", "a\tb\n1\n", "a\tb\n1\t2\t3\n"):
            with self.assertRaises(ValueError):
                m.parse_tsv(text)


class FileTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.raw = Path(self.directory.name)
        self.data = gzip.compress(b"synthetic test; not biological data\n", mtime=0)
        self.row = {"run_accession": "SRR0000001", "fastq_bytes": str(len(self.data)),
                    "fastq_md5": hashlib.md5(self.data).hexdigest(),
                    "fastq_ftp": "ftp.sra.ebi.ac.uk/fixture"}
        self.final, self.partial = m.paths(self.raw, self.row)

    def tearDown(self):
        self.directory.cleanup()

    def transfer(self, url, path, expected):
        self.assertEqual(expected, len(self.data))
        start = path.stat().st_size if path.exists() else 0
        with path.open("ab") as out:
            out.write(self.data[start:])

    def test_download_resume_skip(self):
        self.partial.write_bytes(self.data[:8])
        self.assertEqual(m.missing_bytes(self.raw, [self.row]), len(self.data)-8)
        result = m.acquire_one(self.raw, self.row, self.transfer)
        self.assertEqual(result["status"], "downloaded_verified")
        self.assertEqual(self.final.read_bytes(), self.data)
        self.assertFalse(self.partial.exists())
        self.assertEqual(m.acquire_one(self.raw, self.row, lambda *args: self.fail("unexpected transfer"),
                                       verify_only=True)["status"], "verified_existing")

    def test_corrupt_partial_not_promoted(self):
        self.partial.write_bytes(b"x" * len(self.data))
        with self.assertRaisesRegex(ValueError, "MD5 mismatch"):
            m.acquire_one(self.raw, self.row, self.transfer)
        self.assertFalse(self.final.exists())
        self.assertTrue(self.partial.exists())

    def test_truncated_gzip_with_matching_checksum(self):
        self.final.write_bytes(self.data[:-8])
        row = dict(self.row, fastq_bytes=str(len(self.data)-8), fastq_md5=hashlib.md5(self.data[:-8]).hexdigest())
        with self.assertRaisesRegex(ValueError, "gzip integrity"):
            m.verify_file(self.final, row)

    def test_bad_final_and_missing_verify(self):
        with self.assertRaisesRegex(ValueError, "Missing finalized"):
            m.acquire_one(self.raw, self.row, verify_only=True)
        self.final.write_bytes(b"bad")
        with self.assertRaisesRegex(ValueError, "size mismatch"):
            m.acquire_one(self.raw, self.row, self.transfer)

    def test_conflicting_files(self):
        self.final.write_bytes(self.data)
        self.partial.write_bytes(b"partial")
        with self.assertRaisesRegex(ValueError, "Both final and partial"):
            m.acquire_one(self.raw, self.row, self.transfer)

    def test_complete_partial_promotes_without_network(self):
        self.partial.write_bytes(self.data)
        m.acquire_one(self.raw, self.row, lambda *args: self.fail("unexpected transfer"))
        self.assertTrue(self.final.exists())

    def test_preflight_rejects_insufficient_space(self):
        class Disk:
            free = m.RESERVE
        with patch.object(m.os.path, "ismount", return_value=True), patch.object(m.shutil, "disk_usage", return_value=Disk()):
            with self.assertRaisesRegex(ValueError, "Insufficient space"):
                m.preflight(self.raw, [self.row], self.raw)

    def test_curl_resume_retries_interruption(self):
        def fake_run(command, check):
            self.assertIn("--continue-at", command)
            self.assertIn("=https", command)
            if not self.partial.exists():
                self.partial.write_bytes(self.data[:8])
                return type("Response", (), {"returncode": 18})()
            self.transfer("https://example.invalid", self.partial, len(self.data))
            return type("Response", (), {"returncode": 0})()

        with patch.object(m.subprocess, "run", side_effect=fake_run) as mock, patch.object(m.time, "sleep"):
            m.curl_transfer("https://example.invalid", self.partial, len(self.data))
            self.assertEqual(mock.call_count, 2)
        self.assertEqual(self.partial.read_bytes(), self.data)

if __name__ == "__main__":
    unittest.main()
