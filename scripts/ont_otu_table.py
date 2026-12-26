#!/usr/bin/env python3
"""Combine per-sample OTU counts into the files ont_import_otus imports.

Writes:
  --out-table  OTU x sample counts, biom TSV layout ("#OTU ID" header);
               OTUs no sample was assigned are dropped
  --out-seqs   the OTU sequences that remain in the table
  --out-stats  per-sample read tracking in QIIME metadata form, imported as
               dada2-stats.qza: merged -> filtered -> trimmed -> mapped
"""
import argparse
import csv
from pathlib import Path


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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--otus", required=True)
    ap.add_argument("--counts-dir", required=True)
    ap.add_argument("--stats-dir", required=True)
    ap.add_argument("--samples", nargs="+", required=True)
    ap.add_argument("--out-table", required=True)
    ap.add_argument("--out-seqs", required=True)
    ap.add_argument("--out-stats", required=True)
    args = ap.parse_args()

    counts = {}
    for s in args.samples:
        with open(Path(args.counts_dir) / f"{s}.tsv") as fh:
            counts[s] = {otu: int(n) for otu, n in csv.reader(fh, delimiter="\t")}
    otus = dict(read_fasta(args.otus))
    used = [o for o in otus if any(o in counts[s] for s in args.samples)]

    with open(args.out_table, "w") as fh:
        fh.write("#OTU ID\t" + "\t".join(args.samples) + "\n")
        for o in used:
            fh.write(o + "\t" + "\t".join(str(counts[s].get(o, 0)) for s in args.samples) + "\n")
    with open(args.out_seqs, "w") as fh:
        for o in used:
            fh.write(f">{o}\n{otus[o]}\n")

    cols = ["merged", "filtered", "trimmed", "aligned", "mapped"]
    with open(args.out_stats, "w") as fh:
        fh.write("sample-id\t" + "\t".join(cols) + "\tpercentage of input mapped\n")
        fh.write("#q2:types\t" + "\t".join(["numeric"] * (len(cols) + 1)) + "\n")
        for s in args.samples:
            d = Path(args.stats_dir)
            with open(d / f"{s}.seqkit.tsv") as f:
                rows = list(csv.DictReader(f, delimiter="\t"))
            n = {step: int(r["num_seqs"]) for step, r in zip(cols[:3], rows)}
            with open(d / f"{s}.hits.tsv") as f:
                h = dict(line.rstrip("\n").split("\t") for line in f)
            n["aligned"], n["mapped"] = int(h["reads_aligned"]), int(h["reads_assigned"])
            pct = 100 * n["mapped"] / n["merged"] if n["merged"] else 0.0
            fh.write(s + "\t" + "\t".join(str(n[c]) for c in cols) + f"\t{pct:.2f}\n")


if __name__ == "__main__":
    main()
