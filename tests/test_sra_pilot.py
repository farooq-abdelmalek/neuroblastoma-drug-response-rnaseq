"""Offline synthetic tests; no network, Docker, or sequencing data."""
import gzip
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import acquire_sra_pilot as m


class SourceTests(unittest.TestCase):
    def response(self, offset=0):
        headers = {"ETag": m.ETAG, "x-amz-version-id": m.VERSION,
                   "Content-Length": str(m.SIZE - offset)}
        if offset:
            headers["Content-Range"] = f"bytes {offset}-{m.SIZE-1}/{m.SIZE}"
        return SimpleNamespace(status=206 if offset else 200, headers=headers, geturl=lambda: m.URL)

    def test_correct_full_and_resume(self):
        for offset in (0, 100):
            m.verify_response(self.response(offset), offset)

    def test_changed_identity_or_size(self):
        for field in ("ETag", "x-amz-version-id", "Content-Length"):
            response = self.response()
            response.headers[field] = "changed"
            with self.subTest(field=field), self.assertRaises(ValueError):
                m.verify_response(response, 0)

    def test_wrong_range_and_status(self):
        response = self.response(100)
        response.headers["Content-Range"] = f"bytes 0-{m.SIZE-1}/{m.SIZE}"
        with self.assertRaises(ValueError):
            m.verify_response(response, 100)
        with self.assertRaises(ValueError):
            m.verify_response(self.response(), 100)

    def test_redirect(self):
        response = self.response()
        response.geturl = lambda: "https://example.org/other"
        with self.assertRaises(ValueError):
            m.verify_response(response, 0)


class FastqTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.path = Path(self.tmp.name) / "fixture.fastq.gz"
        self.record = b"@fixture\n" + b"ACGTN"*10 + b"\n+\n" + b"IJ"*25 + b"\n"

    def tearDown(self):
        self.tmp.cleanup()

    def write(self, records):
        self.path.write_bytes(gzip.compress(records, mtime=0))

    def test_valid(self):
        self.write(self.record*2)
        result = m.validate_fastq(self.path, 2, 100)
        self.assertEqual(result["reads_with_variable_quality"], 2)
        self.assertEqual(result["gzip"], "PASS")
        self.assertEqual(len(result["sha256"]), 64)

    def test_wrong_counts(self):
        self.write(self.record)
        with self.assertRaisesRegex(ValueError, "count mismatch"):
            m.validate_fastq(self.path, 2, 100)

    def test_truncated_record(self):
        self.write(self.record[:-4])
        with self.assertRaisesRegex(ValueError, "Truncated"):
            m.validate_fastq(self.path, 1, 50)

    def test_malformed_header_sequence_quality_separator(self):
        for old, new in ((b"@fixture", b"fixture"), (b"ACGTN", b"ACGTX"),
                         (b"IJ", b"\x01J"), (b"\n+\n", b"\n-\n")):
            self.write(self.record.replace(old, new, 1))
            with self.subTest(old=old), self.assertRaises(ValueError):
                m.validate_fastq(self.path, 1, 50)

    def test_constant_quality_rejected(self):
        self.write(self.record.replace(b"IJ"*25, b"I"*50))
        with self.assertRaisesRegex(ValueError, "constant quality"):
            m.validate_fastq(self.path, 1, 50)

    def test_truncated_gzip(self):
        self.write(self.record)
        self.path.write_bytes(self.path.read_bytes()[:-5])
        with self.assertRaises((OSError, EOFError)):
            m.validate_fastq(self.path, 1, 50)


if __name__ == "__main__":
    unittest.main()
