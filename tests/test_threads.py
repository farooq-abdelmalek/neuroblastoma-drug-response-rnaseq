"""Exercise the hardware trial and verify archived omission tables without a Docker daemon."""
import gzip
import hashlib
import json
import lzma
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import benchmark_threads as b
import review_omission as o


class Tests(unittest.TestCase):
    def test_quota_and_memory(self):
        cap = b.q.cap
        with patch.object(cap.os,'getuid',return_value=1000,create=True), \
                patch.object(cap.os,'getgid',return_value=1000,create=True):
            for threads in (4,8):
                cmd = cap.create_command(Path('/tmp/example'),b.command(threads),benchmark_threads=threads)
                self.assertIn('--cpus='+str(threads),cmd)
                self.assertIn('--memory=8g',cmd)
                self.assertIn('--memory-swap=8g',cmd)
                self.assertIn('/sys/fs/cgroup/cpu.stat',cmd[cmd.index('-ec')+1])
                self.assertEqual(cmd[cmd.index('-p')+1],str(threads))
                self.assertEqual(cmd[cmd.index('--fldMean')+1],'140')
            self.assertIn('--cpus=4',cap.create_command(Path('/tmp/example'),['index']))
            with self.assertRaises(ValueError):
                cap.create_command(Path('/tmp/example'),b.command(4),benchmark_threads=8)
        self.assertEqual(b.q.ARGS[b.q.ARGS.index('--fldMean')+1],'150')
        with self.assertRaises(ValueError):
            b.command(12)

    def test_prefix(self):
        with tempfile.TemporaryDirectory() as tmp:
            src, dst = Path(tmp)/'in.gz', Path(tmp)/'out.gz'
            rec = b'@r\nAC\n+\nII\n'
            src.write_bytes(gzip.compress(rec*8194))
            b.prefix(src,dst,8193)
            self.assertEqual(gzip.decompress(dst.read_bytes()),rec*8193)
            with self.assertRaises(ValueError):
                b.prefix(src, Path(tmp)/'short.gz',8195)

    def test_order_and_usage(self):
        trials = [dict(cpu_quota=c,seconds=s,cpu_usec=3000000*s,peak_bytes=3*b.GIB,
                       mapping=dict(processed=b.N,inferred='U',mapped=1870000))
                  for c,s in zip(b.ORDER,(90,60,62,93))]
        summary = b.summarize(trials)
        self.assertEqual(summary['speedup_4_over_8'],1.5)
        self.assertEqual(summary['mean_cpus_by_trial'],[3]*4)
        with self.assertRaises(ValueError):
            b.summarize(trials[:-1])
        trials[0]['mapping']['processed'] -= 1
        with self.assertRaises(ValueError):
            b.summarize(trials)

    def test_omissions(self):
        receipt = json.loads((o.DEST/'summary.json').read_text())
        for k in o.o.KEYS:
            raw = lzma.decompress((o.DEST/(k+'.tsv.xz')).read_bytes())
            self.assertEqual(hashlib.sha256(raw).hexdigest(),receipt['sha256'][k+'_stability.tsv'])
            self.assertEqual(len(raw.splitlines()),17846)
        counts = json.loads((o.DEST/'retention.json').read_text())
        self.assertEqual(counts['export_sha256'],o.PIN)
        self.assertEqual(sum(counts['by_number_of_calls']),receipt['statistics']['interaction']['primary'])
        self.assertEqual(counts['by_number_of_calls'][16],5272)


if __name__ == '__main__':
    unittest.main()
