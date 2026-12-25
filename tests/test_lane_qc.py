"""Synthetic lane checks without sequencing data."""
from pathlib import Path
import tempfile
import gzip
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from check_lanes import count_lanes


class LaneTests(unittest.TestCase):
    def examine(self, lanes, count=2, extra=b'', run='SRR1'):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'fixture.fastq.gz'
            with gzip.open(path, 'wb') as stream:
                for i, lane in enumerate(lanes, 1):
                    stream.write(f'@SRR1.{i} instrument:166:ABC:{lane}:1101:15:40 length=2\nAC\n+\nII\n'.encode())
                stream.write(extra)
            return count_lanes(path, run, count)

    def test_single(self):
        self.assertEqual(self.examine([2, 2]), [['SRR1','instrument','166','ABC','2',2]])

    def test_mixed(self):
        self.assertEqual([x[-1] for x in self.examine([1, 2, 1], 3)], [2, 1])

    def test_wrong_count(self):
        with self.assertRaises(ValueError):
            self.examine([1])

    def test_truncated(self):
        with self.assertRaises(ValueError):
            self.examine([1, 1], extra=b'@SRR1.3\n')

    def test_wrong_id(self):
        with self.assertRaises(ValueError):
            self.examine([1, 1], run='SRR2')

    def test_invalid_lane(self):
        with self.assertRaises(ValueError):
            self.examine([1, 'x'])


if __name__ == '__main__':
    unittest.main()
