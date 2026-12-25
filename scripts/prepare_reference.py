#!/usr/bin/env python3
"""Phase 6A: verify release 50 sources and build a primary-assembly transcript set."""
import argparse
import collections
import gzip
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

import acquire_fastq as core

BASE = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_50/"
GTF = "gencode.v50.primary_assembly.annotation.gtf.gz"
TX = "gencode.v50.transcripts.fa.gz"
GENOME = "GRCh38.primary_assembly.genome.fa.gz"
GIB = 1024**3
LIMITS = {GTF: GIB // 2, TX: GIB, GENOME: 3 * GIB // 2}
FIELDS = re.compile(r'\b(gene_id|transcript_id|gene_type|transcript_type) "([^"]+)"')
require = core.require


def checksums(text):
    hashes = {}
    for line in text.splitlines():
        match = re.fullmatch(r'([a-fA-F0-9]{32})\s+\*?(?:\./)?(\S+)', line.strip())
        if match and match[2] in LIMITS:
            require(match[2] not in hashes, "Repeated MD5 entry")
            hashes[match[2]] = match[1].lower()
    require(set(hashes) == set(LIMITS), "Release MD5SUMS missing or ambiguous. Stop for inspection.")
    return hashes


def preflight(root, host):
    require(host.is_mount(), "Expected C: mounted at /mnt/c")
    for volume in (root, host):
        free = shutil.disk_usage(volume).free
        print(f"{volume}: {free/GIB:.2f} GiB free", flush=True)
        require(free >= 36*GIB, "Need 30 GiB free reserve plus 6 GiB reference allowance")


def acquire(root):
    listing = root / 'MD5SUMS'
    if not listing.exists():
        print("Checking GENCODE v50 MD5SUMS before downloading references", flush=True)
        result = subprocess.run(["curl", "-fsSL", "--proto", "=https", "--max-filesize", "2097152",
                                 "--connect-timeout", "20", "--max-time", "90", BASE+"MD5SUMS"],
                                check=True, stdout=subprocess.PIPE)
        checksums(result.stdout.decode())
        with listing.open("xb") as file:
            file.write(result.stdout)
    expected = checksums(listing.read_text())
    evidence = {}
    for name, limit in LIMITS.items():
        dest = root / name
        part = root / (name + ".part")
        require(not dest.is_symlink() and not part.is_symlink(), "Refusing redirected reference")
        require(not (dest.exists() and part.exists()), f"{name}: conflicting partial")
        print(f"Checking {name}", flush=True)
        if not dest.exists():
            if not part.exists() or core.hash_file(part, 'md5') != expected[name]:
                core.curl_transfer(BASE+name, part, limit)
            require(0 < part.stat().st_size <= limit and core.hash_file(part, 'md5') == expected[name],
                    f"{name}: size or published MD5 mismatch, partial retained")
            part.rename(dest)
        require(0 < dest.stat().st_size <= limit and core.hash_file(dest, 'md5') == expected[name],
                f"{name}: existing reference differs from release manifest")
        evidence[name] = dict(url=BASE+name, md5=expected[name], sha256=core.hash_file(dest,'sha256'),
                              bytes=dest.stat().st_size)
        print(f"MD5 PASS: {name}", flush=True)
    return evidence


def genome_lengths(path):
    sizes = {}
    chrom = None
    with gzip.open(path, "rt", encoding="ascii") as genome:
        for line in genome:
            if line.startswith(">"):
                chrom = line[1:].split()[0]
                require(chrom not in sizes, "Repeated genome sequence")
                sizes[chrom] = 0
            else:
                require(chrom is not None, "Missing genome header")
                sizes[chrom] += len(line.strip())
    require(sizes and min(sizes.values()) > 0, "Empty genome sequence")
    return sizes


def annotation(path, sizes):
    tx, genes = {}, {}
    lengths = collections.Counter()
    with gzip.open(path, 'rt', encoding="utf8") as gtf:
        for line in gtf:
            if line.startswith('#'):
                continue
            fields = line.rstrip().split('\t')
            require(len(fields) == 9, "Malformed GTF")
            chrom, _, feature, start, end, _, strand, _, attrs = fields
            if feature not in ('transcript', 'exon'):
                continue
            start, end = int(start), int(end)
            require(1 <= start <= end <= sizes.get(chrom, 0), f"Invalid {chrom} coordinates")
            pairs = FIELDS.findall(attrs)
            tags = dict(pairs)
            require(len(tags) == len(pairs) == 4, "Missing or duplicate GTF attributes")
            gene, tid = tags['gene_id'], tags['transcript_id']
            if feature == 'transcript':
                require(re.fullmatch(r'ENST\d+\.\d+(?:_PAR_Y)?',tid)
                        and re.fullmatch(r'ENSG\d+\.\d+(?:_PAR_Y)?',gene), f"Unexpected IDs {tid} {gene}")
                require(tid not in tx, f"Duplicate transcript {tid}")
                require(genes.setdefault(gene, tags['gene_type']) == tags['gene_type'],
                        f"{gene}: inconsistent gene type")
                tx[tid] = (gene, tags['gene_type'], tags['transcript_type'], chrom, strand, start, end)
            else:
                require(tid in tx and tx[tid][:5] == (gene, tags['gene_type'], tags['transcript_type'], chrom, strand)
                        and tx[tid][5] <= start <= end <= tx[tid][6], f"{tid}: inconsistent exon")
                lengths[tid] += end-start+1
    require(tx and lengths.keys() == tx.keys(), "Missing transcript or exon models")
    return tx, lengths, genes


def fasta(path):
    header = None
    parts = []
    with gzip.open(path, 'rt', encoding="ascii") as stream:
        for line in stream:
            if line.startswith('>'):
                if header is not None:
                    yield header, ''.join(parts)
                header, parts = line[1:].strip().split('|'), []
            else:
                require(header is not None, "Missing FASTA header")
                parts.append(line.strip().upper())
    if header is not None:
        yield header, ''.join(parts)


def build(root, out):
    print("Checking genome contigs and primary GTF exon lengths", flush=True)
    sizes = genome_lengths(root / GENOME)
    tx, lengths, genes = annotation(root / GTF, sizes)
    seen, sequences = set(), set()
    excluded = kept = bases = short = 0
    print(f"Matching {len(tx):,} primary transcript models to FASTA", flush=True)
    with (out / 'primary.fa.gz').open('xb') as raw, \
         gzip.GzipFile(filename='', fileobj=raw, mode='wb', mtime=0, compresslevel=5) as fa, \
         (out / 'tx2gene.tsv').open('x', encoding='utf8', newline='') as mapping, \
         (out / 'outside_primary.tsv').open('x', encoding='utf8', newline='') as skipped:
        mapping.write("transcript_id\tgene_id\tgene_type\ttranscript_type\tlength\n")
        skipped.write("transcript_id\tgene_id\n")
        for header, seq in fasta(root / TX):
            require(len(header) >= 7 and len(seq) > 0 and len(seq) == int(header[6]), "FASTA length mismatch")
            tid, gid = header[:2]
            require(tid not in seen, f"Duplicate FASTA ID {tid}")
            seen.add(tid)
            if tid not in tx:
                excluded += 1
                skipped.write(f"{tid}\t{gid}\n")
                continue
            gene, gt, tt = tx[tid][:3]
            require(gid == gene and len(seq) == lengths[tid], f"{tid}: GTF/FASTA gene or exon length mismatch")
            require(re.fullmatch('[ACGTN]+',seq), f"{tid}: unexpected sequence alphabet")
            kept += 1
            bases += len(seq)
            short += len(seq) < 31
            sequences.add(hashlib.sha256(seq.encode()).digest())
            fa.write(f">{tid}\n{seq}\n".encode('ascii'))
            mapping.write(f"{tid}\t{gene}\t{gt}\t{tt}\t{len(seq)}\n")
            if kept % 50000 == 0:
                require(raw.tell() < 2*GIB and mapping.tell()+skipped.tell() < GIB, "Output cap exceeded")
    missing = tx.keys() - seen
    require(not missing, f"{len(missing)} missing transcripts, e.g. {sorted(missing)[:3]}")
    require(sum(p.stat().st_size for p in out.iterdir()) <= 3*GIB, "Reference products exceeded 3 GiB")
    return dict(genome_contigs=len(sizes), primary_transcripts=kept, primary_genes=len(genes),
                protein_coding_genes=sum(v=='protein_coding' for v in genes.values()),
                outside_primary_ids=excluded, primary_bases=bases,
                redundant_sequence_records=kept-len(sequences), shorter_than_31=short)


def main():
    import fcntl  # The execution host is Ubuntu WSL2.
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare",action="store_true",required=True)
    parser.parse_args()
    root = core.ROOT.parent / 'references/gencode_v50'
    root.mkdir(exist_ok=True, parents=True)
    require(root.resolve() == root, "Unexpected reference path")
    host = Path('/mnt/c')
    with (root / 'prepare.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        preflight(root, host)
        evidence = acquire(root)
        dest = root / 'primary'
        if dest.exists():
            report = json.loads((dest/'report.json').read_text())
            require(evidence == report['inputs'] and report['md5sums_sha256'] ==
                    core.hash_file(root/'MD5SUMS','sha256'), "Source change")
            for name in ('primary.fa.gz','tx2gene.tsv','outside_primary.tsv'):
                require(core.hash_file(dest/name,'sha256') == report['products'][name], "Product change")
        else:
            with tempfile.TemporaryDirectory(dir=root) as tmp:
                stage = Path(tmp)
                metrics = build(root, stage)
                report = dict(release=50, assembly='GRCh38.p14', finished_utc=core.utc(),
                              inputs=evidence, metrics=metrics, md5sums_sha256=core.hash_file(root/'MD5SUMS','sha256'),
                              products={p.name:core.hash_file(p,'sha256') for p in stage.iterdir()})
                core.atomic_json(stage/'report.json',report)
                stage.rename(dest)
        print(json.dumps(report,indent=2))
        print("PASS: reference inputs and primary transcript set verified. Indexing has not started.")


if __name__ == '__main__':
    try:
        main()
    except (OSError,ValueError,RuntimeError,EOFError,subprocess.CalledProcessError) as exc:
        raise SystemExit(f"Reference preparation stopped: {exc}")
