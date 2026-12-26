#!/usr/bin/env python3
"""Taxa missing from a whole group, for one two-group comparison (grouped reports,
shared by tisha260404 and tisha260707). Descriptive, not tested.

A Greengenes2 species-level taxon is listed when it is found in no sample of one group
and in at least half the samples of the other (at least two). Its share is the mean
percentage of reads in the samples that carry it.

    python3 G05_structural_zeros.py --in INPUT_DIR --meta COMPARISON_METADATA --levels A,B --out TSV
INPUT_DIR holds counts_Greengenes2.tsv and feature_key.tsv from 1_prep_maaslin3.R.
(in containers/qiime2-2025.10-amplicon-core.sif)
"""
import argparse
import math
import os

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--levels", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    levels = a.levels.split(",")
    meta = pd.read_csv(a.meta, sep="\t", index_col=0)
    counts = pd.read_csv(os.path.join(a.inp, "counts_Greengenes2.tsv"), sep="\t", index_col=0).loc[meta.index]
    key = pd.read_csv(os.path.join(a.inp, "feature_key.tsv"), sep="\t", index_col=0, quoting=3)["taxon"]
    share = counts.div(counts.sum(axis=1), axis=0) * 100
    rows = []
    for present, absent in (levels, levels[::-1]):
        sp, sa = meta.index[meta.Group == present], meta.index[meta.Group == absent]
        need = max(2, math.ceil(len(sp) / 2))
        for f in counts.columns:
            carriers = (counts.loc[sp, f] > 0).sum()
            if (counts.loc[sa, f] > 0).sum() == 0 and carriers >= need:
                rows.append({"taxon": key[f], "present_in": present, "absent_from": absent,
                             "carriers": int(carriers), "of": len(sp),
                             "mean_share_pct_in_carriers": share.loc[sp, f][counts.loc[sp, f] > 0].mean()})
    out = pd.DataFrame(rows, columns=["taxon", "present_in", "absent_from", "carriers", "of", "mean_share_pct_in_carriers"])
    out = out.sort_values(["present_in", "carriers", "mean_share_pct_in_carriers"], ascending=[True, False, False])
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    out.to_csv(a.out, sep="\t", index=False)
    print(f"  {len(out)} taxa missing from a whole group: "
          + ", ".join(f"{(out.present_in == lv).sum()} only in {lv}" for lv in levels))


if __name__ == "__main__":
    main()
