"""Checks on the actual frozen report plus small, deterministic overlap fixtures."""
import unittest
from pathlib import Path
import sys
import json
from unittest.mock import patch
from tempfile import TemporaryDirectory

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import audit_index as a


class AuditTests(unittest.TestCase):
    def setUp(self):
        self.data=a.g.load('salmon_index')

    def test_pinned_build(self):
        self.assertEqual(a.b.digest(a.b.pilot.META/'salmon_index.json'),a.PIN)
        a.check(self.data)

    def test_loss(self):
        self.data['targets']['reported']-=1
        with self.assertRaisesRegex(ValueError,'Target count'):
            a.check(self.data)

    def test_duplicates(self):
        self.data['duplicates']['total']+=1
        with self.assertRaisesRegex(ValueError,'Decoy count'):
            a.check(self.data)

    def test_unreconciled_probes(self):
        self.data['probe_outcomes']['genomic']['t']+=1
        with self.assertRaisesRegex(ValueError,'denominator'):
            a.check(self.data)

    def test_truncated_index(self):
        self.data['files'].pop('ctable.bin')
        with self.assertRaisesRegex(ValueError,'inventory'):
            a.check(self.data)

    def test_changed_command(self):
        self.data['steps']['index']['command'].remove('--keepDuplicates')
        with self.assertRaisesRegex(ValueError,'step'):
            a.check(self.data)

    def test_two_strands_repeats_and_boundaries(self):
        x=b'CA'*25
        y=b'AG'*25
        z=b'CC'*25
        hits=a.overlap([x,x,y,z],list('ttdu'),[x,b'G'+a.v.rc(y),z[:25],z[25:]])
        self.assertEqual(hits['exact_transcript_match'],dict(t=2,d=1))
        self.assertEqual(hits['no_exact_transcript_match'],dict(u=1))
        with self.assertRaises(ValueError):
            a.overlap([x],[],[x])

    def test_local_checks(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp).resolve()
            d=self.data
            cmd=d['steps']['load']['command']
            aux=root/cmd[cmd.index('-o')+1]/'aux_info'
            aux.mkdir(parents=True)
            (aux/'meta_info.json').write_text('{}')
            (root/'probe.fq').write_bytes(b'@r\n'+b'C'*50+b'\n+\n'+b'I'*50+b'\n')
            d.update(probes={'transcript':0,'genomic':1},probe_reads=1,
                     probe_outcomes={'transcript':{},'genomic':{'t':1}})
            def fake_reconcile(out,lengths,report):
                report['targets']=d['targets']
            with patch.object(a.b,'check_saved',return_value={k:v for k,v in d.items() if k!='recorded'}), \
                 patch.object(a.b.cap,'size',return_value=d['index_bytes']), \
                 patch.object(a.b.cap,'reconcile',side_effect=fake_reconcile), \
                 patch.object(a.v.shard,'query_lengths',return_value={}), \
                 patch.object(a.b,'digest',return_value='abc'), \
                 patch.object(a.g,'load',return_value={'products':{'primary.fa.gz':'abc','tx2gene.tsv':'abc'}}), \
                 patch.object(a.b.pilot,'fasta',return_value=[(['a'],'C'*50)]), \
                 patch.object(a.v,'outcomes',return_value=['t']) as outcomes:
                a.local(root,d,True)
                outcomes.return_value=['d']
                with self.assertRaisesRegex(ValueError,'outcomes'):
                    a.local(root,d,False)


if __name__=='__main__':
    unittest.main()
