#!/usr/bin/env python3
"""Presence/absence tests for the report's structural-zero taxa.

A structural zero is a taxon with zero counts in every sample of a group. The
taxa are those MaAsLin3 is given (seen in >= 4 mice, run_maaslin3_rows.R), split
by presence in its rows table: seen in every group, or absent from at least one
(taxon_lists()). Until 2026-11-17 the split came from ANCOM-BC2's own lists,
which it matches. Such a taxon has no abundance change to estimate between that
group and any group where it occurs. For every contrast in
the report's DA table and every structural-zero taxon absent from one side of
it and seen on the other, an exact test of presence counts.

  * independent groups: Fisher's exact test, two-sided;
  * the same animals on both sides (PAIR_BY set): exact McNemar test on the
    animals present on one side only.

q is Benjamini-Hochberg over every (taxon, contrast) test in the report, one
family. Each row also gives the taxon's share of reads in the mice that carry it
(median, min, max, in percent of that mouse's unrarefied reads), which the test
does not use. Presence is recomputed from the counts and checked against the
MaAsLin3 rows table. The report shows the descriptive columns only; the
tests are no longer quoted (2026-10-01).

Writes tables/<STEM>_structural_zeros.tsv, one row per test, and prints one
summary line per contrast, which check_report.py compares with the report. Also
writes the two descriptive tables in descriptives(), which the report quotes.

Usage, inside the qiime2 container:
    python3 structural_zeros.py
"""
import os

import biom
import numpy as np
import pandas as pd
from scipy.stats import binom, fisher_exact
from statsmodels.stats.multitest import multipletests


THIS_DIR = os.path.dirname(os.path.abspath(__file__))
STUDY_DIR = os.path.dirname(THIS_DIR)

# ---- Study configuration ----
OUT_DIR = os.path.join(STUDY_DIR, "comparison-Diet-x-Radiation-factorial")
META = os.path.join(OUT_DIR, "metadata_factorial.tsv")
META_FILTER = None
STEM = "presence_factorial_Greengenes2"   # was ANCOMBC2_factorial_Greengenes2 (outputs kept)
MAASLIN3_ROWS = "maaslin3/MaAsLin3_factorial_Greengenes2_min4_median_rows.tsv"
PAIR_BY = None              # metadata column naming the animal, when contrasts are paired
# (question, label, first-named group, second group), as the DA table words them
CONTRASTS = [
    ("Does the diet change the microbiome in unirradiated mice?", "SCFAs vs Control", "SCFAs", "Control"),
    ("Does the diet change the microbiome in irradiated mice?", "SCFAs+IR vs IR", "SCFAs+IR", "IR"),
    ("Does radiation change the microbiome within each diet?", "IR vs Control", "IR", "Control"),
    ("Does radiation change the microbiome within each diet?", "SCFAs+IR vs SCFAs", "SCFAs+IR", "SCFAs"),
]
# ----

TAB_DIR = os.path.join(OUT_DIR, "tables")
LEVEL = 7   # species: collapse() keeps the first LEVEL taxonomy ranks


def collapse(table, tax):
    """Sum ASV counts onto their first LEVEL taxonomy ranks, as collapse_to_level() does."""
    def path(t):
        if not isinstance(t, str):
            return None
        parts = [p.strip() for p in t.split(";") if p.strip()]
        return ";".join(parts[:LEVEL]) if parts else None
    paths = tax.reindex(table.index).map(path)
    return table[paths.notna()].groupby(paths[paths.notna()]).sum()


def mcnemar_exact(b, c):
    """Two-sided exact McNemar p from the two discordant counts."""
    n = b + c
    return 1.0 if n == 0 else min(1.0, 2 * binom.cdf(min(b, c), n, 0.5))


def abundance():
    """Metadata and each collapsed taxon's percent of every mouse's reads."""
    meta = pd.read_csv(META, sep="\t", index_col=0, keep_default_na=False, na_values=[""])
    if META_FILTER:
        meta = meta[meta[META_FILTER[0]] == META_FILTER[1]]
    counts = biom.load_table(os.path.join(STUDY_DIR, "tables", "study-seqs.biom")).to_dataframe(dense=True)[meta.index]
    tax = pd.read_csv(os.path.join(STUDY_DIR, "tables", "exported-taxonomy", "Greengenes2_taxonomy.tsv"),
                      sep="\t", index_col=0)["Taxon"]
    return meta, collapse(counts, tax) / counts.sum() * 100


def presence():
    meta, pct = abundance()
    return meta, pct > 0


def pct_str(v):
    """Percent of reads to two significant figures, trailing zero kept: 0.0062, 0.050, 3.0, 12."""
    return f"{v:#.2g}".rstrip(".") if v < 100 else f"{v:.0f}"


def share(vals):
    """'median% (min–max%)' over the carriers; the median alone for one carrier."""
    med = f"{pct_str(np.median(vals))}%"
    return med if len(vals) == 1 else f"{med} ({pct_str(min(vals))}–{pct_str(max(vals))}%)"


def taxon_lists():
    """(seen in every group, absent from a group): the taxa MaAsLin3 is given, with
    mice carrying each per group (columns "<Group> (n=8)")."""
    r = pd.read_csv(os.path.join(TAB_DIR, MAASLIN3_ROWS), sep="\t", keep_default_na=False)
    r = r[(r.model == "abundance") & (r.row == r.row.iloc[0])]
    cells = {"Control": "n_Control_None", "IR": "n_Control_IR", "SCFAs": "n_SCFAs_None", "SCFAs+IR": "n_SCFAs_IR"}
    d = pd.DataFrame({"taxon": r.taxon.values, **{f"{g} (n=8)": r[c].values for g, c in cells.items()}})
    d["n_samples"] = d[[f"{g} (n=8)" for g in cells]].sum(axis=1)
    absent = (d[[f"{g} (n=8)" for g in cells]] == 0).any(axis=1)
    return d[~absent].reset_index(drop=True), d[absent].reset_index(drop=True)


def tests():
    meta, pct = abundance()
    pres = pct > 0
    un = taxon_lists()[1]
    cols = {c.split(" (n=")[0]: c for c in un.columns if "(n=" in c}
    for g, c in cols.items():
        got = pres.loc[un.taxon, meta.index[meta.Group == g]].sum(axis=1).values
        if not np.array_equal(got, un[c].values):
            raise SystemExit(f"presence in {g} disagrees with the MaAsLin3 rows table")
    out = []
    for q, label, a, b in CONTRASTS:
        sa, sb = meta.index[meta.Group == a], meta.index[meta.Group == b]
        for t in un.taxon:
            ka, kb = int(pres.loc[t, sa].sum()), int(pres.loc[t, sb].sum())
            if (ka == 0) == (kb == 0):
                continue   # absent from both or present in both: not a structural-zero contrast
            if PAIR_BY:
                ma = pres.loc[t, sa].groupby(meta.loc[sa, PAIR_BY].values).any()
                mb = pres.loc[t, sb].groupby(meta.loc[sb, PAIR_BY].values).any()
                ma, mb = ma.align(mb, join="inner")
                p = mcnemar_exact(int((ma & ~mb).sum()), int((~ma & mb).sum()))
                test = "McNemar exact"
            else:
                p = fisher_exact([[ka, len(sa) - ka], [kb, len(sb) - kb]])[1]
                test = "Fisher exact"
            out.append(dict(question=q, contrast=label, taxon=t, absent_from=a if ka == 0 else b,
                            present_in=b if ka == 0 else a, n_present=max(ka, kb),
                            n_group=len(sb) if ka == 0 else len(sa), test=test, p=p,
                            **carriers(pct.loc[t, sb if ka == 0 else sa])))
    df = pd.DataFrame(out)
    df["q"] = multipletests(df.p, method="fdr_bh")[1] if len(df) else []
    return df


def carriers(row):
    v = row[row > 0].values
    return dict(carrier_median_pct=np.median(v), carrier_min_pct=v.min(), carrier_max_pct=v.max(),
                carrier_share=share(v))


def one_read_pct():
    """The largest share one read can be of any mouse's reads (the shallowest mouse)."""
    meta, _ = abundance()
    counts = biom.load_table(os.path.join(STUDY_DIR, "tables", "study-seqs.biom")).to_dataframe(dense=True)[meta.index]
    return 100 / counts.sum().min()


def summary(df):
    rows = []
    for q, label, a, b in CONTRASTS:
        d = df[df.contrast == label]
        rows.append(dict(question=q, label=label, first=a, second=b, n=len(d),
                         absent_first=int((d.absent_from == a).sum()), absent_second=int((d.absent_from == b).sum()),
                         min_p=d.p.min() if len(d) else None, min_q=d.q.min() if len(d) else None,
                         n_sig=int((d.q < 0.05).sum()), n_half=int((d.n_present * 2 >= d.n_group).sum()),
                         med_lo=d.carrier_median_pct.min() if len(d) else None,
                         med_hi=d.carrier_median_pct.max() if len(d) else None))
    return rows


def descriptives():
    """The two counts the report quotes about structural zeros, no tests:
    <STEM>_presence_by_cell.tsv, the mean number of DA taxa (tested + untestable)
    each mouse carries, by cell; <STEM>_untestable_shares.tsv, each mouse's
    share of reads in the untestable taxa and its largest one."""
    meta, pct = abundance()
    tested, un = (d.taxon for d in taxon_lists())
    present = (pct.loc[pd.concat([tested, un])] > 0).sum()
    meta = meta.sort_values("PrimaryOrder", kind="stable")   # rows in the report's group order
    by = present[meta.index].groupby([meta.Group, meta.Diet, meta.Radiation], sort=False)
    pd.DataFrame({"taxa_present": by.mean(), "n": by.size()}).reset_index()[
        ["Diet", "Radiation", "taxa_present", "n"]].to_csv(
        os.path.join(TAB_DIR, f"{STEM}_presence_by_cell.tsv"), sep="\t", index=False, float_format="%.15g")
    share, top = pct.loc[un].sum(), pct.loc[un].idxmax()
    pd.DataFrame({"sampleid": share.index, "Group": meta.loc[share.index, "Group"].values,
                  "untestable_pct": share.values, "top_taxon": top.values,
                  "top_taxon_pct": [pct.loc[t, m] for t, m in zip(top, share.index)]}
                 ).to_csv(os.path.join(TAB_DIR, f"{STEM}_untestable_shares.tsv"), sep="\t", index=False)


def main():
    descriptives()
    df = tests()
    df.to_csv(os.path.join(TAB_DIR, f"{STEM}_structural_zeros.tsv"), sep="\t", index=False)
    print(f"{len(df)} tests; q < 0.05: {(df.q < 0.05).sum()}; smallest p {df.p.min():.3g}, smallest q {df.q.min():.3g}")
    print(f"carriers' median share of reads: {df.carrier_median_pct.min():.2g}% to {df.carrier_median_pct.max():.2g}% "
          f"(median {df.carrier_median_pct.median():.2g}%); one read is at most {one_read_pct():.2g}% of a mouse's reads")
    for r in summary(df):
        print(f"  {r['label']:<24} {r['n']:>2} taxa (absent from {r['first']} {r['absent_first']}, from {r['second']} "
              f"{r['absent_second']}); present in >= half the other group: {r['n_half']}; "
              f"min p {r['min_p'] if r['min_p'] is None else format(r['min_p'], '.2g')}, "
              f"min q {r['min_q'] if r['min_q'] is None else format(r['min_q'], '.2g')}, q<0.05: {r['n_sig']}")


if __name__ == "__main__":
    main()
