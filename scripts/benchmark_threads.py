"""Time a fixed FASTQ prefix at 4 and 8 threads. No production quantifications."""
import gzip
from itertools import islice
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import review_quant as primary
from quant_pilot import require, GIB

q = primary.q
ORDER = (4, 8, 8, 4)
N = 2_000_000


def prefix(source, target, n):
    # Source integrity and the four-line layout are checked before sampling.
    with gzip.open(source, 'rb') as src, target.open('xb') as raw, \
            gzip.GzipFile(filename='', fileobj=raw, mode='wb', compresslevel=1, mtime=0) as out:
        for i in range(0, n, 8192):
            lines = 4*min(n-i, 8192)
            block = list(islice(src, lines))
            require(len(block) == lines and block[-1].endswith(b'\n'), 'Short FASTQ prefix')
            out.writelines(block)


def command(threads):
    require(threads in ORDER, 'Unsupported thread count')
    args = q.ARGS.copy()
    args[args.index('-p')+1] = str(threads)
    args[args.index('--fldMean')+1] = '140'
    return args


def summarize(trials):
    require(tuple(t['cpu_quota'] for t in trials) == ORDER, 'Incomplete trial order')
    for t in trials:
        require(t['seconds'] > 0 and (t['cpu_usec'] or 0) > 0 and
                0 < (t['peak_bytes'] or 0) <= 8*GIB, 'Missing resource evidence')
        require(t['mapping']['processed'] == N and t['mapping']['inferred'] == 'U',
                'Different read count or library type')
    times = [t['seconds'] for t in trials]
    mapped = [t['mapping']['mapped'] for t in trials]
    return dict(speedup_4_over_8=(times[0]+times[3])/(times[1]+times[2]),
                paired_ratios=[times[0]/times[1], times[3]/times[2]],
                mean_cpus_by_trial=[t['cpu_usec']/1e6/t['seconds'] for t in trials],
                peak_gib=max(t['peak_bytes'] for t in trials)/GIB,
                mapped_count_range=[min(mapped),max(mapped)])


def benchmark():
    import fcntl
    work = q.ROOT.parent/'work/quant_pilot'
    require(work.is_dir() and work.resolve() == work, 'Expected Phase 7 work folder')
    with (work/'quant.lock').open('a') as lock, tempfile.TemporaryDirectory(dir=work) as tmp:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        cpu = len(os.sched_getaffinity(0))
        engine = int(subprocess.check_output(['docker','info','--format','{{.NCPU}}'],
                                              text=True, timeout=30))
        require(min(cpu,engine)>=8, 'Fewer than eight CPUs visible to WSL or Docker')
        recipe = q.recipe()
        original = primary.load()['reports'][q.RUN]['recipe']
        require(dict(recipe, revision=original['revision']) == original, 'Changed Phase 7 recipe')
        q.verify_inputs(recipe)
        sample = Path(tmp)/q.READS.name
        prefix(q.READS, sample, N)
        digest = q.b.digest(sample)
        mounts = (q.MOUNTS[0], (sample, q.MOUNTS[1][1]))
        index = q.audit.g.load('salmon_index')['targets']
        sizes = q.b.v.shard.query_lengths(q.MAP)
        require(len(sizes) == index['expected'], 'Wrong map size')
        result = dict(status='timing_only', source=recipe, prefix_reads=N, prefix_sha256=digest,
                      wsl_cpus=cpu, docker_cpus=engine, started=q.core.utc(), trials=[])
        for i, threads in enumerate(ORDER,1):
            with tempfile.TemporaryDirectory(dir=tmp) as folder:
                root = Path(folder)
                require(q.b.digest(sample) == digest, 'FASTQ subset changed')
                report = dict(steps={})
                print(f'Trial {i}/4', flush=True)
                q.cap.bounded(root, 'quant', command(threads), report, time.monotonic()+360,
                              readonly=mounts, scratch=q.CAP, benchmark_threads=threads)
                t = report['steps']['quant']
                out = root/'out'
                meta,lib = (json.loads((out/k).read_text()) for k in q.FILES[1:3])
                t['mapping'] = q.metrics(meta,lib,N,index['indexed_decoys'])
                t['estimates'] = q.estimates(out/'quant.sf',sizes)
                primary.batch.check_counts(dict(t,format=lib,recipe={'args':t['command'][1:]}))
                result['trials'].append(t)
        result['summary'] = summarize(result['trials'])
        result['finished'] = q.core.utc()
        return result


if __name__ == '__main__':
    dest = Path(sys.argv[1])
    require(dest.parent.is_dir() and not dest.exists(), 'Choose a new report file')
    result = benchmark()
    with dest.open('x') as out:
        out.write(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps(result['summary'], indent=2))
    print('PASS: timing only. No full libraries quantified. Report:', dest)
