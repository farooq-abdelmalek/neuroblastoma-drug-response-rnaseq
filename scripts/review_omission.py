"""Reproduce the Phase 10A audit from the pinned export and archive compact tables."""
import argparse
import csv
import json
import lzma
import math
import tempfile
import zipfile
from pathlib import Path
import check_omission as o
from check_omission import require

PIN = '12f76790737d1c528d5233da3f891b5010544dae7deffcbb7d86b978379f847b'
DEST = o.ROOT / 'metadata/omission'


def compare(a, b):
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(compare(a[k], b[k]) for k in a)
    return math.isclose(a, b, abs_tol=1e-12, rel_tol=1e-12) if isinstance(a, float) else a == b


def check(path, archive):
    require(o.d.qc.digest(path) == PIN, 'Wrong Phase 10A export')
    with tempfile.TemporaryDirectory() as temp, zipfile.ZipFile(path) as z:
        root = Path(temp)
        receipt = json.loads(z.read('summary.json'))
        names = receipt['sha256']
        require(sorted(z.namelist()) == sorted([*names, 'summary.json']), 'Unexpected files')
        for k, expected in names.items():
            f = root/k
            require(f.resolve().is_relative_to(root.resolve()), 'Invalid path')
            f.parent.mkdir(exist_ok=True)
            f.write_bytes(z.read(k))
            require(o.d.qc.digest(f) == expected, 'Changed file ' + k)
        inputs = receipt['inputs']
        require(inputs['phase9_zip'] == o.review.PIN and inputs['phase9_audit'] == o.review.AUDIT
                and all(o.d.qc.digest(o.ROOT/k) == v for k,v in inputs['files'].items()),
                'Changed workflow or baseline')
        o.finish(root)
        rebuilt = json.loads((root/'summary.json').read_text())
        require(compare(receipt, rebuilt), 'Regenerated tables or statistics differ')
        with (root/'interaction_stability.tsv').open(encoding='utf8') as stream:
            hits = {r['gene_id']:0 for r in csv.DictReader(stream, delimiter='\t')
                    if r['phase9_interaction']=='TRUE'}
        for run in o.RUNS:
            with (root/run/'interaction.tsv').open(encoding='utf8') as stream:
                for r in csv.DictReader(stream, delimiter='\t'):
                    if r['gene_id'] in hits and r['discovery']=='TRUE':
                        hits[r['gene_id']] += 1
        histogram = [list(hits.values()).count(i) for i in range(17)]
        print('Original discoveries by number of repeated discovery calls (0 to 16)',histogram)
        output = {'summary.json': z.read('summary.json'),
                  'retention.json': (json.dumps(dict(export_sha256=PIN, by_number_of_calls=histogram),
                                                indent=2)+'\n').encode()}
        for k in o.KEYS:
            output[k+'.tsv.xz'] = lzma.compress(z.read(k+'_stability.tsv'))
        if archive:
            DEST.mkdir(exist_ok=True)
        for k,v in output.items():
            if archive:
                (DEST/k).write_bytes(v)
            require((DEST/k).read_bytes() == v, 'Archive differs for '+k)
        print('PASS: full fit, 16 omissions and archived evidence')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('export', type=Path)
    parser.add_argument('--archive', action='store_true')
    args = parser.parse_args()
    check(args.export, args.archive)
