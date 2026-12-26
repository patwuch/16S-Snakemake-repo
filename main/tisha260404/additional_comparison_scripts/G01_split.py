#!/usr/bin/env python3
"""Write one metadata table per comparison for the grouped reports (tisha260404, tisha260707).

A comparison is "name|column|LEVEL1,LEVEL2|subset", where subset is empty or COL=VALUE.
Each output keeps the samples in the two levels (and the subset), with the compared
column copied to Group, the reference level first:

  <out>/<name>/metadata.tsv   sampleid, Group, Treatment, Cage, TumourGroup, TumourVolume

Host python3, standard library only:
    python3 G01_split.py --meta metadata_groups.tsv --out DIR --comparison SPEC [--comparison SPEC ...]
"""
import argparse
import csv
import os


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--meta", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--comparison", action="append", required=True)
    a = ap.parse_args()
    with open(a.meta) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    for spec in a.comparison:
        name, col, levels, subset = spec.split("|")
        levels = levels.split(",")
        keep = [r for r in rows if r[col] in levels]
        if subset:
            scol, sval = subset.split("=", 1)
            keep = [r for r in keep if r[scol] == sval]
        counts = {lv: sum(r[col] == lv for r in keep) for lv in levels}
        if min(counts.values()) < 2:
            raise SystemExit(f"{name}: fewer than two samples in a level: {counts}")
        keep.sort(key=lambda r: (levels.index(r[col]), r["sampleid"]))
        d = os.path.join(a.out, name)
        os.makedirs(d, exist_ok=True)
        cols = ["sampleid", "Group", "Treatment", "Cage", "TumourGroup", "TumourVolume"]
        with open(os.path.join(d, "metadata.tsv"), "w", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            w.writerow(cols)
            for r in keep:
                w.writerow([r["sampleid"], r[col]] + [r[c] for c in cols[2:]])
        print(f"  {name}: {col} {' vs '.join(f'{lv} ({counts[lv]})' for lv in levels)}"
              + (f", {subset} only" if subset else ""))


if __name__ == "__main__":
    main()
