#!/usr/bin/env python3
"""Assign each read to one OTU from minimap2 PAF on stdin (run with -c).

A read is counted for the OTU of its best primary alignment (most matching
bases) if that alignment reaches --min-id (matches / alignment block length)
and covers at least --min-cov of the read. Reads without an alignment are
absent from the PAF; they are only counted in the stats file.

Writes:
  --counts  feature<TAB>count
  --summary reads_aligned<TAB>n, reads_assigned<TAB>n
"""
import argparse
import sys
from collections import Counter


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-id", type=float, required=True)
    ap.add_argument("--min-cov", type=float, required=True)
    ap.add_argument("--counts", required=True)
    ap.add_argument("--summary", required=True)
    args = ap.parse_args()

    best = {}   # read -> (matches, otu, identity, coverage)
    for line in sys.stdin:
        f = line.rstrip("\n").split("\t")
        if "tp:A:P" not in f[12:]:
            continue
        qlen, qstart, qend = int(f[1]), int(f[2]), int(f[3])
        matches, block = int(f[9]), int(f[10])
        hit = (matches, f[5], matches / block, (qend - qstart) / qlen)
        if f[0] not in best or hit[0] > best[f[0]][0]:
            best[f[0]] = hit

    counts = Counter(otu for _, otu, ident, cov in best.values()
                     if ident >= args.min_id and cov >= args.min_cov)
    with open(args.counts, "w") as fh:
        for otu, n in sorted(counts.items()):
            fh.write(f"{otu}\t{n}\n")
    with open(args.summary, "w") as fh:
        fh.write(f"reads_aligned\t{len(best)}\nreads_assigned\t{sum(counts.values())}\n")


if __name__ == "__main__":
    main()
