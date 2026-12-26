"""Prepare the first large chromosome of the candidate compact reference."""
from pathlib import Path
import subprocess
import time

import scale_chr22 as s
import scale_results
from prepare_reference import GENOME, GTF, core, preflight, require

CHROM='chr1'
LENGTH=248956422
RAM=6


def masked_input():
    bases=s.pilot.chromosome(s.pilot.REF/GENOME,CHROM)
    require(len(bases)==LENGTH,'Unexpected chromosome 1 length')
    before=bases.count(b'N')
    ids=s.pilot.mask(bases,s.pilot.REF/GTF,CHROM)
    masked=bases.count(b'N')-before
    require(0<masked<LENGTH-before and ids,'Invalid chromosome mask')
    digest=s.v.audit.fasta_digest([(CHROM,bases)])
    return bases,dict(masked_sha256=digest,masked_exon_bases=masked,models=len(ids))


def summarize(report,prior):
    require(report['queries_checked']==prior['queries_checked'] and
            report['excluded_shorter_than_50']==prior['excluded_shorter_than_50'] and
            len(report['batches'])==len(prior['batches'])==10,'Incomplete chromosome 1 search')
    peak=0
    elapsed=0
    for i in range(1,11):
        name=f'chr1_all_{i:03d}'
        prev=prior['steps'][f'chr22_all_{i:03d}']
        step=report['steps'][name]
        require(name in report['batches'] and step['version']==prev['version']
                and step['input_queries']==prev['input_queries']
                and 0<step['peak_bytes']<=RAM*s.GIB and step['seconds']>0,
                'Unexpected batch or resources')
        peak=max(peak,step['peak_bytes'])
        elapsed+=step['seconds']
    return dict(mapper_seconds=round(elapsed,2),peak_container_bytes=peak)


def main():
    import fcntl
    base=s.pilot.REF/'compact_decoy_v2'
    require(base.resolve()==base and base.is_dir(),'Missing reference workspace')
    prior=scale_results.load('chr22_scale')
    scale_results.audit(prior)
    with (base/'prepare.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        preflight(base,Path('/mnt/c'))
        s.pilot.verify_reference(s.pilot.REF)
        subprocess.run(['docker','image','inspect',s.mm.IMAGE],stdout=subprocess.DEVNULL,check=True)
        dest=core.ROOT.parent/'work/chr1_candidates'
        dest.mkdir(exist_ok=True,parents=True)
        require(dest.resolve()==dest,'Unexpected evidence directory')
        path=dest/f'chr1-{time.time_ns()}.json'
        report=dict(status='stopped',started=core.utc(),chromosome=CHROM,length=LENGTH,
                    steps={},batches={},regions={},minimap2=s.mm.IMAGE,args=s.mm.ARGS,
                    filters=s.FILTERS,memory_gib=RAM,seed_length=s.pilot.K,
                    reference_sha256=core.hash_file(s.pilot.META/'primary_report.json','sha256'),
                    revision=subprocess.check_output(['git','rev-parse','HEAD'],cwd=core.ROOT,text=True).strip())
        try:
            print('Masking annotated exons on chromosome 1',flush=True)
            bases,key=masked_input()
            report['mask']=key
            print(f'Processing 10 batches sequentially, up to 4 CPUs and {RAM} GiB per container',flush=True)
            spans=s.screen(base,dict(key=key),bases,report,chrom=CHROM,memory_gib=RAM,
                           version=prior['steps']['chr22_repeat']['version'])
            if spans is None:
                report['status']='paused'
                print('PAUSED: run the same command to reuse completed batches.')
                return
            report['summary']=summarize(report,prior)
            for name,intervals in spans.items():
                records=((f'decoy_{CHROM}_{a}_{b}',bases[a:b]) for a,b in intervals)
                report['regions'][name]['fasta_sha256']=s.v.audit.fasta_digest(records)
            print(report['summary'])
            report['status']='chr1_candidates_only'
            print('PASS: chromosome 1 candidates saved. No production index or study reads.')
        except Exception as exc:
            report['error']=str(exc)
            raise
        finally:
            report['finished']=core.utc()
            core.atomic_json(path,report)
            print(f'Report: {path}',flush=True)


if __name__=='__main__':
    main()
