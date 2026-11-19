#!/usr/bin/env python3
"""MaAsLin3 inputs for PICRUSt2's predictions, in the layout 1_maaslin3.R reads.

For each level (MetaCyc pathways, KO, EC): PICRUSt2's unstratified predictions,
unrounded, as samples x features with syntactic ids, and a key from id to
"<PICRUSt2 id>: <description>" (add_descriptions.py output). The metadata is the
taxa fit's (1_prep_maaslin3.R), so log10_reads stays the sample's ASV depth.

  <out>/<level>/counts.tsv   <out>/<level>/feature_key.tsv   <out>/<level>/metadata.tsv

Inside the qiime2 container:
    python3 6_prep_picrust2.py --picrust2 DIR --meta MAASLIN3_METADATA --out DIR
"""
import argparse
import os
import shutil

import pandas as pd

LEVELS = {
    "MetaCyc": ("pipeline/pathways_out/path_abun_unstrat.tsv.gz", "described/pathway_abun_unstrat_described.tsv.gz"),
    "KO": ("pipeline/KO_metagenome_out/pred_metagenome_unstrat.tsv.gz", "described/KO_metagenome_unstrat_described.tsv.gz"),
    "EC": ("pipeline/EC_metagenome_out/pred_metagenome_unstrat.tsv.gz", "described/EC_metagenome_unstrat_described.tsv.gz"),
}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--picrust2", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    samples = pd.read_csv(a.meta, sep="\t", index_col=0).index
    for lv, (pred, desc) in LEVELS.items():
        ab = pd.read_csv(os.path.join(a.picrust2, pred), sep="\t", index_col=0)
        missing = set(samples) - set(ab.columns)
        if missing:
            raise SystemExit(f"{lv}: samples missing from PICRUSt2 output: {sorted(missing)}")
        ab = ab[samples]
        d = pd.read_csv(os.path.join(a.picrust2, desc), sep="\t", index_col=0, usecols=[0, 1])
        d = d.iloc[:, 0].reindex(ab.index).fillna("")
        ids = [f"P{i:05d}" for i in range(len(ab))]
        out = os.path.join(a.out, lv)
        os.makedirs(out, exist_ok=True)
        tab = ab.T
        tab.columns = ids
        tab.index.name = "sample"
        tab.to_csv(os.path.join(out, "counts.tsv"), sep="\t")
        labels = [f"{fid}: {txt}".replace("\t", " ") for fid, txt in zip(ab.index, d.values)]
        pd.DataFrame({"feature": ids, "taxon": labels}).to_csv(os.path.join(out, "feature_key.tsv"), sep="\t", index=False)
        shutil.copyfile(a.meta, os.path.join(out, "metadata.tsv"))
        print(f"  {lv}: {len(ids)} features x {len(samples)} samples")


if __name__ == "__main__":
    main()
