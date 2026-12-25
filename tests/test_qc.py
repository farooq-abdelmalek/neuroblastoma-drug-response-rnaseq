"""Synthetic fixtures only. These tests do not execute either QC tool."""
import gzip
import contextlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
import zipfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import qc_check as qc
from export_qc import export


class QCTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.out = Path(tmp.name)
        fq = self.out / "fastqc"
        mq = self.out / "multiqc/multiqc_data"
        fq.mkdir()
        mq.mkdir(parents=True)
        self.table = mq / "multiqc_fastqc.txt"
        self.table.write_text("Sample\tCount\nsynthetic\t10000\n")
        (mq.parent / "multiqc_report.html").write_text("fixture")
        (fq / "synthetic_fastqc.html").write_text("fixture")
        self.archive = fq / "synthetic_fastqc.zip"
        data = (">>Basic Statistics\tpass\nFilename\tsynthetic.fastq.gz\nTotal Sequences\t10000\n"
                "Sequence length\t50\n>>END_MODULE\n>>Per base sequence quality\tpass\n"
                ">>END_MODULE\n>>Adapter Content\tfail\n>>END_MODULE\n")
        with zipfile.ZipFile(self.archive, "w") as archive:
            archive.writestr("synthetic_fastqc/fastqc_data.txt", data)

    def test_flag_is_retained(self):
        with contextlib.redirect_stdout(io.StringIO()):
            qc.reconcile(self.out, {"synthetic": 10000})
        self.assertIn("fail", (self.out / "module_status.json").read_text())

    def test_wrong_depth(self):
        with self.assertRaises(ValueError):
            qc.reconcile(self.out, {"synthetic": 9999})

    def test_duplicate_or_wrong_id(self):
        for body in ("other\n", "synthetic\nsynthetic\n"):
            self.table.write_text("Sample\n" + body)
            with self.assertRaises(ValueError):
                qc.reconcile(self.out, {"synthetic": 10000})

    def test_missing_archive(self):
        self.archive.unlink()
        with self.assertRaises(ValueError):
            qc.reconcile(self.out, {"synthetic": 10000})

    def test_smoke_data(self):
        qc.fixture(self.out)
        data = gzip.decompress((self.out / "synthetic.fastq.gz").read_bytes()).splitlines()
        self.assertEqual(len(data), 40000)
        self.assertTrue(all(len(line) == 50 for line in data[1::2]))
        self.assertEqual(min(map(min, data[3::4])), 58)

    def test_biological_inputs(self):
        runs = qc.records()
        self.assertEqual(len(runs), 16)
        self.assertEqual(runs[qc.PILOT]["fastq"]["reads"], 19652946)

    def test_evidence_export(self):
        base = self.out / "qc"
        base.mkdir()
        for tool in ("fastqc", "multiqc"):
            pin = qc.ena.ROOT / "metadata/qc" / (tool + ".image")
            (base / pin.name).write_bytes(pin.read_bytes())
            (base / (tool + ".version")).write_text("test")
        (base / "revision.txt").write_text("test")
        smoke = base / "smoke/fastqc"
        smoke.mkdir(parents=True)
        (smoke / self.archive.name).write_bytes(self.archive.read_bytes())
        batch = base / "batch"
        batch.mkdir()
        (batch / "module_status.json").write_text("{}")
        (self.out / "fastqc").rename(batch / "fastqc")
        (self.out / "multiqc").rename(batch / "multiqc")
        qc.fixture(self.out)
        target = self.out / "review.zip"
        export(base, self.out, target, ["synthetic"])
        with zipfile.ZipFile(target) as bundle:
            self.assertEqual(bundle.read("first_headers.tsv"), b"run\theader\nsynthetic\t@synthetic.1\n")
            self.assertFalse(any(name.endswith(".fastq.gz") for name in bundle.namelist()))
        with self.assertRaises(FileExistsError):
            export(base, self.out, target, ["synthetic"])


if __name__ == "__main__":
    unittest.main()
