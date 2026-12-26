#!/usr/bin/env python3
"""Build one polished consensus sequence per read cluster.

For every cluster with at least --min-size members: take its --max-reads best
reads (the pool is sorted best-first), build a draft with spoa (semi-global),
then polish all drafts together with --rounds rounds of minimap2 + racon,
using the same reads. Output headers are <cluster>;size=<members>, which
vsearch reads as abundances for chimera detection and reclustering.

Usage:
  ont_consensus.py --reads pooled.fastq.gz --membership cluster_membership.tsv \
      --min-size 20 --max-reads 200 --rounds 2 --threads 4 \
      --workdir tmpdir --out consensus.fasta
"""
import argparse
import gzip
import subprocess
import sys
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def run(cmd, stdout=None):
    subprocess.run(cmd, check=True, stdout=stdout)


def read_fasta(path):
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(seq)
                name, seq = line[1:].split()[0], []
            else:
                seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def write_fasta(records, path):
    with open(path, "w") as fh:
        for name, seq in records:
            fh.write(f">{name}\n{seq}\n")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reads", required=True)
    ap.add_argument("--membership", required=True)
    ap.add_argument("--min-size", type=int, required=True)
    ap.add_argument("--max-reads", type=int, required=True)
    ap.add_argument("--rounds", type=int, required=True)
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--workdir", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    work = Path(args.workdir)
    (work / "clusters").mkdir(parents=True, exist_ok=True)

    cluster_of = {}
    with open(args.membership) as fh:
        for line in fh:
            read, cluster = line.rstrip("\n").split("\t")
            cluster_of[read] = cluster
    sizes = Counter(cluster_of.values())
    kept = {c for c, n in sizes.items() if n >= args.min_size}
    print(f"clusters\t{len(sizes)}\nclusters_kept\t{len(kept)}\t(min size {args.min_size})\n"
          f"reads_in_kept_clusters\t{sum(sizes[c] for c in kept)}\tof\t{len(cluster_of)}",
          file=sys.stderr)
    if not kept:
        sys.exit("[ont_consensus] no cluster reaches the minimum size")

    # Stream the best-first pool, keeping each kept cluster's first max_reads reads.
    picked = {c: [] for c in kept}
    polish_fq = work / "polish_reads.fastq"
    with gzip.open(args.reads, "rt") as fh, open(polish_fq, "w") as out:
        while True:
            header = fh.readline()
            if not header:
                break
            seq, plus, qual = fh.readline(), fh.readline(), fh.readline()
            name = header[1:].split()[0]
            c = cluster_of.get(name)
            if c in picked and len(picked[c]) < args.max_reads:
                picked[c].append((name, seq.rstrip("\n")))
                out.write(header + seq + plus + qual)

    # Stable cluster names: c<rank by size>, so reruns name clusters the same way.
    order = sorted(kept, key=lambda c: (-sizes[c], c))
    names = {c: f"c{i};size={sizes[c]}" for i, c in enumerate(order, 1)}

    def draft(c):
        fa = work / "clusters" / f"{names[c].split(';')[0]}.fasta"
        write_fasta(picked[c], fa)
        res = subprocess.run(["spoa", "-l", "2", "-r", "0", str(fa)],
                             check=True, capture_output=True, text=True)
        seq = "".join(l for l in res.stdout.splitlines() if not l.startswith(">"))
        return names[c], seq

    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        drafts = list(pool.map(draft, order))
    current = work / "round0.fasta"
    write_fasta(drafts, current)

    for r in range(1, args.rounds + 1):
        paf = work / f"round{r}.paf"
        with open(paf, "w") as fh:
            run(["minimap2", "-x", "map-ont", "-t", str(args.threads),
                 str(current), str(polish_fq)], stdout=fh)
        polished = work / f"round{r}.raw.fasta"
        with open(polished, "w") as fh:
            # -u keeps a draft unchanged if no read aligns to it.
            run(["racon", "-u", "-t", str(args.threads),
                 str(polish_fq), str(paf), str(current)], stdout=fh)
        current = work / f"round{r}.fasta"
        write_fasta(read_fasta(polished), current)   # drops racon's LN/RC/XC tags

    write_fasta(read_fasta(current), args.out)


if __name__ == "__main__":
    main()
