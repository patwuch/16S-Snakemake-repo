#!/usr/bin/env python3
"""Pool a fixed-size random subsample of each sample's ONT reads for clustering.

Each sample gives at most --per-sample reads (reservoir sampling, seeded per
sample), so deep samples cannot dominate which clusters are found. Reads are
renamed <sample>.<n> and written sorted by mean per-base error probability,
best first: vsearch --usersort then picks the cleanest reads as centroids, and
ont_consensus.py takes each cluster's best reads first.

Writes the pool twice: FASTQ (for consensus polishing) and FASTA (for vsearch).

Usage:
  ont_pool_reads.py --per-sample 10000 --seed 11 \
      --out-fastq pooled.fastq.gz --out-fasta pooled.fasta \
      SAMPLE=path/to/trimmed.fastq.gz [SAMPLE=...]
"""
import argparse
import gzip
import random
import sys


def read_fastq(path):
    with gzip.open(path, "rt") if path.endswith(".gz") else open(path) as fh:
        while True:
            header = fh.readline()
            if not header:
                return
            seq = fh.readline().rstrip("\n")
            fh.readline()
            qual = fh.readline().rstrip("\n")
            if not header.startswith("@") or len(seq) != len(qual):
                sys.exit(f"[ont_pool_reads] malformed FASTQ record in {path}: {header.strip()}")
            yield seq, qual


# Phred+33 -> error probability, precomputed for every printable quality char.
ERR = {chr(q + 33): 10 ** (-q / 10) for q in range(94)}


def mean_error(qual):
    return sum(ERR[c] for c in qual) / len(qual)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-sample", type=int, required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--out-fastq", required=True)
    ap.add_argument("--out-fasta", required=True)
    ap.add_argument("inputs", nargs="+", metavar="SAMPLE=PATH")
    args = ap.parse_args()

    pool = []
    for item in args.inputs:
        sample, _, path = item.partition("=")
        if not path:
            sys.exit(f"[ont_pool_reads] expected SAMPLE=PATH, got {item!r}")
        # A string seed is hashed deterministically (not via PYTHONHASHSEED).
        rng = random.Random(f"{args.seed}:{sample}")
        kept, seen = [], 0
        for rec in read_fastq(path):
            seen += 1
            if len(kept) < args.per_sample:
                kept.append(rec)
            else:
                j = rng.randrange(seen)
                if j < args.per_sample:
                    kept[j] = rec
        print(f"{sample}\t{seen}\t{len(kept)}", file=sys.stderr)
        pool.extend((mean_error(q), f"{sample}.{n}", s, q) for n, (s, q) in enumerate(kept, 1))

    pool.sort(key=lambda r: (r[0], r[1]))
    with gzip.open(args.out_fastq, "wt") as fq, open(args.out_fasta, "w") as fa:
        for _, name, seq, qual in pool:
            fq.write(f"@{name}\n{seq}\n+\n{qual}\n")
            fa.write(f">{name}\n{seq}\n")
    print(f"pooled\t{len(pool)}", file=sys.stderr)


if __name__ == "__main__":
    main()
