"""Verify the two frozen Salmon exports and, optionally, the files on the study laptop."""
import argparse
from datetime import datetime
import json
import math
import re
import fragment_quant as f
from fragment_quant import batch, primary, q, require

REV = '9b7609f715d977f94490387ee0c00aebf7a15a41'
PINS = {140:'b4cc3c022327433c6d2c145da6fc34de8fc2f39af9ed0b53b895bd87b99926d6',
        190:'de6bc1494c2ea6688f530abc8328f91db115439cb2d1e298f2eb37b45b9d575d'}


def load(mean):
    path = primary.ARCHIVE.with_name(f'fld{mean}.json')
    require(q.b.digest(path)==PINS[mean], 'Changed fragment export')
    return json.loads(path.read_text())


def check(data, mean, original, local=False):
    reports = data['reports']
    require(data['status']=='quantified_pending_review' and set(reports)==set(batch.RUNS)
            and data['plan']==dict(mean=mean,existing=[],jobs=list(batch.RUNS),revision=REV)
            and data['primary_sha256']==primary.PIN and data['timing_sha256']==f.PIN,
            'Wrong cohort or source')
    changes, deltas, gaps = [], {}, {}
    total = seconds = mapped = 0
    for run in batch.RUNS:
        r = reports[run]
        recipe = dict(f.recipe(run,mean),revision=REV)
        step = r['steps']['quant']
        require(r['recipe']==recipe and r['status']=='fragment_verified_pending_review'
                and step['command']==['salmon',*recipe['args']] and step['exit_code']==0
                and not step['oom_killed'] and 'stop' not in step and 0<step['peak_bytes']<=8*q.GIB
                and 0<step['seconds']<=batch.BUDGET and 0<step['max_observed_scratch']<q.CAP,
                'Invalid Salmon execution '+run)
        require(set(r['files'])==set(q.FILES) and all(re.fullmatch('[a-f0-9]{64}',v)
                for v in r['files'].values()),'Invalid file hashes')
        m = q.metrics(dict(r['metadata'],num_libraries=1),r['format'],recipe['reads'],90085)
        require(m==r['mapping'],'Incorrect mapping fields')
        batch.check_counts(r)
        batch.require_consistent(r)
        base = original[run]
        deltas[run] = m['mapped']-base['mapping']['mapped']
        require(m==base['mapping'],'This frozen comparison requires identical mapping metrics')
        changes.append(r['estimates']['positive_estimates']-base['estimates']['positive_estimates'])
        total += m['processed']
        mapped += m['mapped']
        seconds += step['seconds']
        elapsed = (datetime.fromisoformat(r['finished'])-datetime.fromisoformat(r['started'])).total_seconds()
        gaps[run] = elapsed-step['seconds']
        if local:
            folder = f.destination(mean)/run
            require(f.verify(folder,recipe,mean,True)==r,'Changed local quantification '+run)
            print(f'{mean} bp {run} verified',flush=True)
    require(total==data['reads']==340194313 and mapped==316130867
            and deltas==data['mapped_delta_vs_primary'] and math.isclose(seconds,data['seconds'],abs_tol=.001),
            'Wrong batch totals')
    return dict(mapped=mapped,minutes=round(seconds/60,1),positive_delta=[min(changes),max(changes)],
                largest_gap_run=max(gaps,key=gaps.get),largest_gap_seconds=round(max(gaps.values()),1))


def audit(local=False):
    f.timing_review()
    base = primary.load()
    require(primary.table(primary.check(base))==primary.TABLE.read_text(),'Changed design')
    if local:
        require(q.MAP.resolve()==q.MAP and q.b.digest(q.MAP)==base['reports'][q.RUN]['recipe']['map_sha256'],
                'Changed transcript map')
    hashes = [r['files']['quant.sf'] for r in base['reports'].values()]
    result = {}
    for mean in PINS:
        data = load(mean)
        result[str(mean)] = check(data,mean,base['reports'],local)
        hashes.extend(r['files']['quant.sf'] for r in data['reports'].values())
        print(mean,result[str(mean)],flush=True)
    require(len(set(hashes))==48,'Unexpected repeated quant.sf across frozen runs')
    print('PASS: 32 alternate reports reconciled against 16 primary runs')
    return result


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--local',action='store_true')
    audit(parser.parse_args().local)
