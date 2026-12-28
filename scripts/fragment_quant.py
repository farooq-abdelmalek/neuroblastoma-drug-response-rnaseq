"""Phase 10B/C. Requantify under one alternative fragment mean per invocation."""
import argparse
import csv
import json
from pathlib import Path
import signal
import subprocess

import benchmark_threads as timing
import review_quant as primary
from quant_pilot import require

batch = primary.batch
q = primary.q
MEANS = (140, 190)
TIMING = primary.ARCHIVE.with_name('threads.json')
PIN = '923e09da304ab64fe67d2798cb6e00499f091c1730986fa2c0b5ea0715d60dc4'


def timing_review():
    require(q.b.digest(TIMING) == PIN, 'Changed timing evidence')
    data = json.loads(TIMING.read_text())
    trials = data['trials']
    require(data['status'] == 'timing_only' and data['prefix_reads'] == timing.N
            and data['source'] == dict(q.recipe(), revision='0995e59af7e8bce073360bbd42bf36b3db421c1b')
            and data['summary'] == timing.summarize(trials), 'Invalid benchmark source or summary')
    for t in trials:
        require(t['command'] == ['salmon', *timing.command(t['cpu_quota'])]
                and t['exit_code'] == 0 and not t['oom_killed'] and 'stop' not in t
                and t['mapping'] == trials[0]['mapping']
                and t['estimates']['targets'] == 646577, 'Benchmark mismatch')
    return data['summary']


def destination(mean):
    require(mean in MEANS, 'Expected a planned alternative prior')
    return batch.RESULTS / f'quant_fld{mean}'


def recipe(run, mean):
    require(run in batch.RUNS and mean in MEANS, 'Unexpected run or mean')
    data = q.recipe(run)
    original = primary.load()['reports'][run]['recipe']
    require(dict(data, revision=original['revision']) == original, 'Changed Phase 7 inputs or settings')
    args = data['args']
    args[args.index('--fldMean')+1] = str(mean)
    return data


def check_options(options, mean):
    for key, value in [('fldMean', mean), ('fldSD',20)]:
        actual = options.get(key)
        if isinstance(actual,list) and len(actual)==1:
            actual = actual[0]
        require(actual is not None and float(actual)==value, f'Unexpected Salmon {key}')


def verify(folder, data, mean, saved):
    report = batch.checked(folder,data)
    batch.require_consistent(report)
    check_options(json.loads((folder/'out/cmd_info.json').read_text()),mean)
    report['status'] = 'fragment_verified_pending_review'
    if saved:
        require(json.loads((folder/'summary.json').read_text()) == report,'Changed checkpoint')
    return report


def inventory(base, mean):
    require(base == destination(mean) and base.resolve()==base, 'Unexpected output path')
    base.mkdir(parents=True,exist_ok=True)
    require({p.name for p in base.iterdir()} <= set(batch.RUNS), 'Unexpected output in '+str(base))
    reports = {}
    for run in batch.RUNS:
        folder = base/run
        require(not folder.is_symlink(),'Redirected checkpoint')
        if folder.exists():
            reports[run] = verify(folder,recipe(run,mean),mean,True)
            batch.describe(reports[run])
    return reports


def pending(reports, limit):
    require(set(reports)<=set(batch.RUNS) and 1<=limit<=16, 'Invalid job selection')
    return [run for run in batch.RUNS if run not in reports][:limit]


def prepare(session, mean, limit):
    print('Timing evidence verified. Prefix speedup:',round(timing_review()['speedup_4_over_8'],3))
    primary.check(primary.load())
    base = destination(mean)
    reports = inventory(base,mean)
    jobs = pending(reports,limit)
    if jobs:
        q.verify_inputs(recipe(jobs[0],mean))
        subprocess.run(['docker','image','inspect',q.b.pilot.IMAGES['salmon']['image']],
                       check=True,stdout=subprocess.DEVNULL)
    print(f'{mean} bp: {len(reports)}/16 verified. Scheduling {len(jobs)} sequential tasks.')
    (session/'jobs.txt').write_text(','.join(jobs))
    batch.write_json(session/'plan.json',dict(mean=mean,existing=sorted(reports),jobs=jobs,
                                             revision=q.recipe()['revision']))


def task(run, mean):
    data = recipe(run,mean)
    base = destination(mean)
    dest = base/run
    require(base.resolve()==base and base.is_dir() and not dest.exists() and not dest.is_symlink(),
            'Missing output folder or checkpoint already present')
    q.verify_inputs(data)
    local = Path.cwd()/run
    require(local.parent.stat().st_dev==base.stat().st_dev,'Need one WSL filesystem')
    signal.signal(signal.SIGTERM,batch.raise_stop)
    q.run(local,data,budget=batch.BUDGET)
    report = verify(local,data,mean,False)
    batch.write_json(local/'summary.json',report)
    local.rename(dest)
    batch.describe(report)
    batch.write_json(Path('receipt.json'),report)


def check_trace(rows,jobs):
    require(len(rows)==len(jobs) and {r['name'] for r in rows}=={'FRAGMENT ('+j+')' for j in jobs}
            and all(r['status']=='COMPLETED' and r['exit']=='0' for r in rows),
            'Missing or failed Nextflow task')


def finish(session,mean):
    plan = json.loads((session/'plan.json').read_text())
    require(mean==plan['mean'] and q.recipe()['revision']==plan['revision'],'Changed session')
    if plan['jobs']:
        with (session/'trace.tsv').open() as f:
            check_trace(list(csv.DictReader(f,delimiter='\t')),plan['jobs'])
    reports = inventory(destination(mean),mean)
    require(sorted(reports)==sorted(plan['existing']+plan['jobs']),'Wrong checkpoint set')
    reads = sum(r['mapping']['processed'] for r in reports.values())
    require(len({r['files']['quant.sf'] for r in reports.values()})==len(reports),
            'Duplicated output')
    complete = len(reports)==16
    require(not complete or reads==340194313,'Changed read total')
    original = primary.load()['reports']
    delta = {run:r['mapping']['mapped']-original[run]['mapping']['mapped']
             for run,r in reports.items()}
    seconds = sum(r['steps']['quant']['seconds'] for r in reports.values())
    batch.write_json(session/'summary.json',dict(status='quantified_pending_review' if complete else 'paused',
        plan=plan,primary_sha256=primary.PIN,timing_sha256=PIN,reads=reads,seconds=seconds,
        mapped_delta_vs_primary=delta,reports=reports))
    print(f"{'PASS' if complete else 'PAUSED'}: {mean} bp, {len(reports)}/16 verified, "
          f"{reads:,} reads, {seconds/60:.1f} cumulative Salmon minutes. No gene tests.")
    print('Largest absolute difference in mapped reads vs 150 bp:',max(map(abs,delta.values())))


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=['prepare','task','finish'])
    parser.add_argument('mean',type=int,choices=MEANS)
    parser.add_argument('arg')
    parser.add_argument('--limit',type=int,default=16,choices=range(1,17))
    args = parser.parse_args()
    if args.stage=='prepare':
        prepare(Path(args.arg),args.mean,args.limit)
    elif args.stage=='task':
        task(args.arg,args.mean)
    else:
        finish(Path(args.arg),args.mean)
