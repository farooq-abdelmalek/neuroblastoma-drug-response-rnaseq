"""Cross-check the archived exact-match scan against the Salmon build report."""
import json

import audit_index as audit
from prepare_reference import require

META = audit.b.pilot.META
LOG = META / 'salmon_overlap.txt'
PIN = 'fef3b7b9b7771980063cd902bc17038038d22768c6c984df588a70efad9b3bd8'
GROUPS = ('exact_transcript_match', 'no_exact_transcript_match')
END = 'PASS: reference-only overlap audit. No study reads processed.'


def reconcile(text, totals):
    lines = text.splitlines()
    tables = [line for line in lines if line.startswith('{')]
    require(len(tables) == 1 and lines[-1] == END and
            'PASS: all 12 index files, transcript IDs and saved probe outcomes verified' in lines,
            'Incomplete or ambiguous overlap log')
    table = json.loads(tables[0])
    require(set(table) == set(GROUPS), 'Unexpected match categories')
    for row in table.values():
        require(isinstance(row, dict) and set(row) <= set('tdu') and
                all(type(n) is int and n >= 0 for n in row.values()), 'Invalid outcome counts')
    rows = [{key: table[group].get(key, 0) for key in 'tdu'} for group in GROUPS]
    require(all(sum(row[k] for row in rows) == totals[k] for k in 'tdu'),
            'Overlap outcomes differ from the build')
    return rows


def verified():
    require(audit.b.digest(LOG) == PIN and audit.b.digest(META / 'salmon_index.json') == audit.PIN,
            'Archived evidence changed')
    data = audit.g.load('salmon_index')
    audit.check(data)
    return reconcile(LOG.read_text(encoding='utf-8'), data['probe_outcomes']['genomic'])


if __name__ == '__main__':
    rows = verified()
    print('Exact 50-base match       Transcript     Decoy   Unmapped    Total')
    for label, row in zip(('Yes', 'No'), rows):
        print(f"{label:23} {row['t']:12,} {row['d']:9,} {row['u']:10,} {sum(row.values()):8,}")
    print('PASS: archived genomic probe counts reconciled. No study reads processed.')
