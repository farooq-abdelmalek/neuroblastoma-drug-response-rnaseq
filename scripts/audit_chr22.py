#!/usr/bin/env python3
"""Read-only exact sequence overlap audit of the first paused chr22 batch."""
import hashlib
import json
import time

import decoy_shard as shard
from index_pilot import META, REF, K, chromosome, mask, verify_reference
from prepare_reference import GENOME, GTF, require

COMPLEMENT = bytes.maketrans(b'ACGT', b'TGCA')


def fasta_digest(records):
    """Match the 80-column FASTA serialization used by the mapper."""
    h = hashlib.sha256()
    for name, sequence in records:
        h.update(b'>' + name.encode('ascii') + b'\n')
        for i in range(0, len(sequence), 80):
            h.update(sequence[i:i+80] + b'\n')
    return h.hexdigest()


def regions(bases, spans):
    previous = -1
    for start, end in spans:
        require(previous < start < end <= len(bases), 'Invalid merged interval')
        previous = end
        for match in shard.ACGT.finditer(bases, start, end):
            if match.end()-match.start() >= K:
                yield bytes(match[0])


def overlap(parts, queries, k):
    """Count each transcript once if either strand matches any candidate word."""
    words = {s[i:i+k] for s in parts for i in range(len(s)-k+1)}
    require(words, 'No usable candidate windows')
    def has_match(s):
        return any(s[i:i+k] in words for i in range(len(s)-k+1))
    found = sum(has_match(s) or has_match(s.translate(COMPLEMENT)[::-1]) for _,s in queries)
    return dict(length=k, distinct_forward_words=len(words), transcripts_with_match=found,
                transcripts_without_match=len(queries)-found)


def check_entry(entry, report):
    payload = {k:v for k,v in entry.items() if k != 'sha256'}
    require(entry['sha256'] == shard.checksum(payload) ==
            report['checkpoints']['chr22_001']['sha256'], 'Checkpoint checksum mismatch')
    key = entry['key']
    require(key['batch'] == 1 and key['recipe'] == report['recipe'] == shard.RECIPE
            and key['reference'] == report['reference']
            and entry['run'] == report['steps']['chr22_001']
            and entry['revision'] == report['revision'], 'Checkpoint identity mismatch')


def verified_inputs():
    report = json.loads((META/'chr22_batch01.json').read_text())
    path = REF/'compact_decoy_v2/chr22_checkpoints/chr22_001.json'
    entry = json.loads(path.read_text())
    check_entry(entry, report)
    verify_reference(REF)
    lengths = shard.query_lengths(REF/'primary/tx2gene.tsv')
    first = next(shard.query_batches(shard.SOURCE, lengths, shard.RECIPE['batch_size']))
    queries = [(name,seq.encode('ascii')) for name,seq in first]
    del lengths, first
    require(len(queries) == report['verified_queries'] and
            fasta_digest(queries) == entry['key']['query_sha256'], 'Batch FASTA differs')
    bases = chromosome(REF/GENOME, 'chr22')
    mask(bases, REF/GTF, 'chr22')
    require(fasta_digest([('chr22',bases)]) == entry['key']['masked_sha256'], 'Mask differs')
    return entry, queries, bases


def main():
    start = time.monotonic()
    entry, queries, bases = verified_inputs()
    parts = list(regions(bases,entry['spans']))
    result = dict(checkpoint=entry['sha256'], transcripts=len(queries),
                  merged_spans=len(entry['spans']), span_bases=sum(b-a for a,b in entry['spans']),
                  usable_parts=len(parts), usable_bases=sum(map(len,parts)), overlap=[])
    del bases
    for k in (K,50):
        print(f'Checking exact {k}-base matches on both strands',flush=True)
        result['overlap'].append(overlap(parts,queries,k))
    result['seconds'] = round(time.monotonic()-start,2)
    print(json.dumps(result,indent=2))
    print('PASS: overlap audit only. No sample reads, remapping or index build.')


if __name__ == '__main__':
    main()
