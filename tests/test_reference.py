"""Small offline GTF/FASTA fixtures for reference preparation."""
import gzip
import contextlib
import io
import hashlib
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import prepare_reference as ref


def annotation(tid='ENST1.2', gid='ENSG1.3', kind='protein_coding'):
    attrs = f'gene_id "{gid}"; transcript_id "{tid}"; gene_type "{kind}"; transcript_type "{kind}";'
    return ''.join(f'chr1\ttest\t{key}\t{a}\t{b}\t.\t+\t.\t{attrs}\n'
                   for key,a,b in [('transcript',1,8), ('exon',1,2), ('exon',7,8)])


def entry(tid='ENST1.2', gid='ENSG1.3', seq='ACGT'):
    return f'>{tid}|{gid}|-|-|tx|g|{len(seq)}|test|\n{seq}\n'


class TestReference(unittest.TestCase):
    def setUp(self):
        output = contextlib.redirect_stdout(io.StringIO())
        output.__enter__()
        self.addCleanup(output.__exit__, None, None, None)
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.out = self.root / 'out'
        self.out.mkdir()
        self.write(ref.GENOME, '>chr1 example\nACAACCGT\n')
        self.write(ref.GTF, annotation())
        self.write(ref.TX, entry())

    def write(self,name,data):
        (self.root/name).write_bytes(gzip.compress(data.encode(),mtime=0))

    def test_primary_subset_and_non_coding(self):
        self.write(ref.GTF, annotation()+annotation('ENST2.2_PAR_Y','ENSG2.3_PAR_Y','lncRNA'))
        self.write(ref.TX, entry()+entry('ENST2.2_PAR_Y','ENSG2.3_PAR_Y')+entry('ENST3.1','ENSG3.1'))
        stats = ref.build(self.root,self.out)
        self.assertEqual(stats['primary_transcripts'],2)
        self.assertEqual(stats['primary_genes'],2)
        self.assertEqual(stats['protein_coding_genes'],1)
        self.assertEqual(stats['outside_primary_ids'],1)
        self.assertEqual(stats['redundant_sequence_records'],1)
        self.assertIn('lncRNA',(self.out/'tx2gene.tsv').read_text())
        self.assertEqual(gzip.decompress((self.out/'primary.fa.gz').read_bytes()),
                         b'>ENST1.2\nACGT\n>ENST2.2_PAR_Y\nACGT\n')

    def test_wrong_version(self):
        self.write(ref.TX,entry('ENST1.1'))
        with self.assertRaisesRegex(ValueError,'missing transcripts'):
            ref.build(self.root,self.out)

    def test_gene_mismatch(self):
        self.write(ref.TX,entry(gid='ENSG5.1'))
        with self.assertRaisesRegex(ValueError,'gene or exon'):
            ref.build(self.root,self.out)

    def test_wrong_exon_length(self):
        self.write(ref.TX,entry(seq='ACG'))
        with self.assertRaisesRegex(ValueError,'gene or exon'):
            ref.build(self.root,self.out)

    def test_gtf_ambiguity(self):
        self.write(ref.GTF,annotation()+annotation(gid='ENSG8.2'))
        with self.assertRaisesRegex(ValueError,'Duplicate transcript'):
            ref.build(self.root,self.out)

    def test_duplicate_fasta(self):
        self.write(ref.TX,entry()*2)
        with self.assertRaisesRegex(ValueError,'Duplicate FASTA'):
            ref.build(self.root,self.out)

    def test_genome_mismatch(self):
        self.write(ref.GENOME,'>chr2\nACGTACGT\n')
        with self.assertRaisesRegex(ValueError,'coordinates'):
            ref.build(self.root,self.out)

    def test_incomplete_or_duplicate_manifest(self):
        listing = ''.join('a'*32 + '  ./' + name + '\n' for name in ref.LIMITS)
        self.assertEqual(len(ref.checksums(listing)),3)
        for text in (listing*2,'bad',listing.splitlines()[0]):
            with self.assertRaises(ValueError):
                ref.checksums(text)

    def test_local_checksums(self):
        (self.root/'MD5SUMS').write_text(''.join(hashlib.md5((self.root/name).read_bytes()).hexdigest()
                                                + '  '+name+'\n' for name in ref.LIMITS))
        with patch.object(ref.core,'curl_transfer',side_effect=AssertionError):
            self.assertEqual(len(ref.acquire(self.root)),3)
            self.write(ref.GTF,'modified')
            with self.assertRaisesRegex(ValueError,'existing reference'):
                ref.acquire(self.root)

    def test_reserve(self):
        with patch.object(ref.shutil,'disk_usage',return_value=type("Usage",(),{"free":35*ref.GIB})()):
            with self.assertRaisesRegex(ValueError,'reserve'):
                ref.preflight(self.root,Path(self.root.anchor))


if __name__ == '__main__':
    unittest.main()
