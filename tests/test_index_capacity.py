"""Verify pilot evidence, resource caps and transcript reconciliation without Docker."""
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch, MagicMock
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import index_capacity as c


class CapacityTests(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder=Path(tmp.name)
        self.report=dict(steps={},probe_reads=8,decoys=1)
        (self.folder/'aux_info').mkdir()
        (self.folder/'aux_info/meta_info.json').write_text(json.dumps(
            dict(num_mapped=7,num_processed=8,num_decoy_targets=1)))

    def test_paired_counts(self):
        d=c.results.load('chr22_challenge')
        rows=c.results.verify(d)
        self.assertEqual(rows['transcript','clean','distinct'],(16325,[16325]*4))
        self.assertEqual(c.results.transitions(d,'transcript','one_sub','baseline','union'),(5,0))
        self.assertEqual(c.results.transitions(d,'outside','clean','minimap','union'),(249,1))
        d['paired_counts']['outside/clean/distinct']['tttt']+=1
        with self.assertRaises(ValueError):
            c.results.verify(d)

    def test_lost_target(self):
        (self.folder/'quant.sf').write_text('Name\nkept\n')
        c.reconcile(self.folder,{'kept':400,'short':22},self.report)
        self.assertEqual(self.report['targets']['first_missing'],[['short',22]])
        with self.assertRaises(ValueError):
            c.reconcile(self.folder,{'kept':400,'missing':23},self.report)

    def test_repeated_and_unknown(self):
        for names in ('kept\nkept','other'):
            (self.folder/'quant.sf').write_text('Name\n'+names+'\n')
            with self.assertRaises(ValueError):
                c.reconcile(self.folder,{'kept':400},self.report)

    @patch.object(c.os,'getuid',return_value=1000,create=True)
    @patch.object(c.os,'getgid',return_value=1000,create=True)
    def test_limits(self,*_):
        cmd=c.create_command(self.folder,['index'])
        for flag in ('--cpus=4','--memory=8g','--memory-swap=8g','--pull=never'):
            self.assertIn(flag,cmd)
        self.assertEqual(cmd[cmd.index('--network')+1],'none')
        self.assertIn(c.pilot.IMAGES['salmon']['image'],cmd)

    @patch.object(c,'space',return_value=50*c.GIB)
    @patch.object(c,'create_command',return_value=['docker','create'])
    @patch.object(c.subprocess,'run')
    @patch.object(c.subprocess,'Popen')
    @patch.object(c.subprocess,'check_output')
    def test_failure_retains_oom_evidence_and_removes_only_own_container(self,output,popen,run,*_):
        output.side_effect=['a'*64,json.dumps(dict(ExitCode=137,OOMKilled=True,Status='exited'))]
        popen.return_value=MagicMock(returncode=137)
        with self.assertRaisesRegex(RuntimeError,'stopped'):
            c.bounded(self.folder,'index',['index'],self.report,float('inf'))
        self.assertTrue(self.report['steps']['index']['oom_killed'])
        self.assertEqual(run.call_args.args[0],['docker','rm','-f','a'*64])

    @patch.object(c,'space',return_value=31*c.GIB)
    @patch.object(c.subprocess,'check_output')
    def test_low_disk_blocks_launch(self,output,_):
        with self.assertRaises(ValueError):
            c.bounded(self.folder,'index',['index'],self.report,float('inf'))
        output.assert_not_called()


if __name__=='__main__':
    unittest.main()
