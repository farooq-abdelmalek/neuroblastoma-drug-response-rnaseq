"""Offline tests. No Docker or human files required."""
import gzip
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import index_pilot as m


class PilotTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.path = self.folder/'example'
        self.row = 'tx\t8000\t0\t2000\t-\tchr22\t8000\t{}\t{}\t1990\t2000\t60\n'
        self.meta = dict(num_decoy_targets=1,num_processed=16000,num_mapped=14000,num_decoy_fragments=2000)
        self.rows = [dict(Name=k,NumReads=v) for k,v in zip(m.fixture()[0],(12000,750,1250,0))]

    def test_report_and_images(self):
        report = json.loads((m.META/'primary_report.json').read_text())
        pin = json.loads((m.META/'gencode_v50.json').read_text())
        for name,info in report['inputs'].items():
            self.assertEqual(pin[name],{k:info[k] for k in ('bytes','sha256')})
        self.assertEqual(report['md5sums_sha256'],pin['MD5SUMS']['sha256'])
        self.assertEqual(set(report['products']),{'tx2gene.tsv','primary.fa.gz','outside_primary.tsv'})
        for name,info in m.IMAGES.items():
            self.assertRegex(info['image'],'^quay.io/biocontainers/'+name+'@sha256:[0-9a-f]{64}$')

    @patch.object(m.os,'getuid',return_value=1000,create=True)
    @patch.object(m.os,'getgid',return_value=1000,create=True)
    def test_isolated_salmon_runtime(self,gid,uid):
        for action in ('--version','index','quant'):
            cmd = m.container_command(self.folder,'salmon',[action])
            self.assertEqual(cmd[cmd.index('--network')+1],'none')
            self.assertIn('--memory=4g',cmd)
            self.assertIn('--memory-swap=4g',cmd)
            setup = cmd[cmd.index('-ec')+1]
            self.assertIn('SALMON_NO_VERSION_CHECK=1',setup)
            self.assertIn('/usr/lib/locale/C.utf8 "$LOCPATH/en_US.UTF-8"',setup)
            self.assertLess(setup.index('locale charmap'),setup.index('"$@"'))
            self.assertEqual(cmd[-3:],['runner','salmon',action])
        cmd = m.container_command(self.folder,'mashmap',['--version'])
        self.assertNotIn('LOCPATH',cmd[cmd.index('-ec')+1])

    @patch.object(m.os,'getuid',return_value=1000,create=True)
    @patch.object(m.os,'getgid',return_value=1000,create=True)
    def test_locale_failure_stops_run(self,gid,uid):
        def fail(cmd,stdout,stderr):
            stdout.write(b'Salmon container locale check failed')
            return m.subprocess.CompletedProcess(cmd,1)
        evidence = {'steps':{}}
        with patch.object(m.subprocess,'run',side_effect=fail), patch('builtins.print'):
            with self.assertRaisesRegex(RuntimeError,'locale check failed'):
                m.run(self.folder,'salmon_version','salmon',['--version'],evidence)
        self.assertEqual(evidence['steps'],{})

    def test_chromosome(self):
        self.path.write_bytes(gzip.compress(b'>chr2\nGC\n>chr22 desc\nac\nTG\n>chrX\nA\n'))
        self.assertEqual(m.chromosome(self.path,'chr22'),b'ACTG')
        with self.assertRaises(ValueError):
            m.chromosome(self.path,'chr20')

    def test_exon_mask(self):
        gtf = ''.join(f'chr22\tx\t{k}\t{a}\t{b}\t.\t-\t.\ttranscript_id "t.1";\n'
                      for k,a,b in [('transcript',1,8),('exon',1,2),('exon',2,3),('exon',8,8)])
        self.path.write_bytes(gzip.compress(gtf.encode()))
        seq = bytearray(b'ACGTACGT')
        self.assertEqual(m.mask(seq,self.path,'chr22'),{'t.1'})
        self.assertEqual(seq,b'NNNTACGN')
        with self.assertRaises(ValueError):
            m.mask(seq[:-1],self.path,'chr22')

    def test_merge(self):
        self.path.write_text(''.join(self.row.format(a,b) for a,b in [(4000,6000),(0,2000),(1000,3000)]))
        self.assertEqual(m.regions(self.path,'chr22',8000,{'tx'}),(3,[(0,3000),(4000,6000)]))

    def test_bad_paf(self):
        for a,b,target in [(0,9000,'chr22'),(0,2000,'chr1'),(-1,1999,'chr22')]:
            self.path.write_text(self.row.format(a,b))
            with self.assertRaises(ValueError):
                m.regions(self.path,target,8000,{'tx'})

    def test_decoy_sequence(self):
        tx,seq = m.fixture()
        self.assertEqual(tx['copy1'],tx['copy2'])
        for i in range(0,len(seq),50):
            diff = [j for j in range(50) if seq[i+j]!=tx['similar1'][i+j]]
            self.assertEqual(diff,[24])

    def test_quant(self):
        self.assertEqual(m.validate_quant(self.meta,self.rows)['mapped'],14000)
        with self.assertRaises(ValueError):
            m.validate_quant(self.meta,self.rows[1:])
        with self.assertRaises(ValueError):
            m.validate_quant(dict(self.meta,num_decoy_fragments=0),self.rows)
        self.rows[-1]['NumReads']=1200
        with self.assertRaises(ValueError):
            m.validate_quant(self.meta,self.rows)

    def test_synthetic_wiring_with_mock_outputs(self):
        def fake(folder,step,tool,args,evidence):
            if step=='synthetic_map':
                record = self.row.format(0,2000).replace('chr22','test_region').replace('tx','similar1')
                (folder/'hits.paf').write_text(record)
            elif step=='synthetic_index':
                self.assertIn('--keepDuplicates',args)
                self.assertEqual((folder/'decoys.txt').read_text(),'decoy1\n')
            elif step=='synthetic_quant':
                lines = (folder/'reads.fq').read_text().splitlines()
                self.assertEqual(len(lines),64000)
                self.assertTrue(all(len(seq)==50 for seq in lines[1::4]))
                out = folder/'out'
                (out/'aux_info').mkdir(parents=True)
                (out/'aux_info/meta_info.json').write_text(json.dumps(self.meta))
                (out/'quant.sf').write_text('Name\tNumReads\n'+''.join(
                    f"{r['Name']}\t{r['NumReads']}\n" for r in self.rows))
        evidence = {}
        with patch.object(m,'run',side_effect=fake), patch('builtins.print'):
            m.synthetic(self.folder,evidence)
        self.assertEqual(evidence['synthetic']['decoy_fragments'],2000)


if __name__=='__main__':
    unittest.main()
