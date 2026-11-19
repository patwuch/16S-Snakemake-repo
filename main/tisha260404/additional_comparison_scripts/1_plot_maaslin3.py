#!/usr/bin/env python3
"""MaAsLin3 figures for the tumour-volume report, from 1_maaslin3.R's rows table.

  MaAsLin3_tumour_volume_forest{,_gplus}   volume coefficient +- 95% CI, abundance and
                                           prevalence side by side, the --top smallest p
                                           of each; _gplus keeps taxa named no further
                                           than genus (a filter of the species fit)
  MaAsLin3_tumour_volume_scatter           share of reads against volume for the four
                                           smallest abundance p, carriers only

Inside the qiime2 container:
    python3 1_plot_maaslin3.py --in DIR --out DIR [--tag volume] [--top 20]
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from tumour_style import ARM, VOLUME_LABEL, INK, MUTED, genus_or_above, label, save  # noqa: E402

TERM = "log10_volume"
PASS, NEAR, FAIL = "#1f6f8b", "#9a6700", "#9aa5ad"
# A logistic fit near separation has a huge standard error; those rows would set
# the axis for the whole panel, so they are left out of the forest (counted in
# the sidecar .tsv).
MAX_SE = 5
VOL_TICKS = [75, 100, 150, 200, 300, 400]


def forest(rows, genus_only, top, out, tag):
    dropped = {}
    models = [("abundance", "Share of reads (abundance)"), ("prevalence", "Presence (prevalence)")]
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 0.9 + 0.26 * top), layout="constrained")
    for ax, (model, title) in zip(axes, models):
        d = rows[(rows.model == model) & rows.p.notna()]
        if genus_only:
            d = d[[genus_or_above(t) for t in d.taxon]]
        dropped[model] = int((d.stderr > MAX_SE).sum())
        d = d[d.stderr <= MAX_SE].nsmallest(top, "p").iloc[::-1]
        y = np.arange(len(d))
        col = [PASS if q < 0.05 else NEAR if q < 0.25 else FAIL for q in d.q]
        ax.errorbar(d.coef, y, xerr=1.96 * d.stderr, fmt="none", ecolor=col, elinewidth=1.4, capsize=0)
        ax.scatter(d.coef, y, color=col, s=26, zorder=3)
        ax.axvline(0, color=MUTED, lw=0.8)
        ax.set_yticks(y, [f"{label(t)}  (q {q:.2f})" for t, q in zip(d.taxon, d.q)], fontsize=8)
        for tl in ax.get_yticklabels():
            tl.set_fontstyle("italic")
        ax.set_title(title, fontsize=10.5, color=INK, loc="left")
        ax.set_xlabel("per SD of log10 volume (95% CI)", fontsize=8.5, color=MUTED)
        ax.tick_params(axis="x", labelsize=8, colors=MUTED)
        ax.tick_params(axis="y", length=0)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
    name = f"MaAsLin3_tumour_{tag}_forest{'_gplus' if genus_only else ''}"
    save(fig, out, name)
    pd.DataFrame([{f"{m}_se_over_{MAX_SE}": n for m, n in dropped.items()}]).to_csv(
        os.path.join(out, f"{name}.tsv"), sep="\t", index=False)
    print(f"    left out for SE > {MAX_SE}: {dropped}")


def scatter(rows, in_dir, out, tag):
    counts = pd.read_csv(os.path.join(in_dir, "counts_Greengenes2.tsv"), sep="\t", index_col=0)
    meta = pd.read_csv(os.path.join(in_dir, "metadata.tsv"), sep="\t", index_col=0).loc[counts.index]
    pct = 100 * counts.div(counts.sum(axis=1), axis=0)
    vol = 10 ** meta.log10_volume
    best = rows[(rows.model == "abundance") & rows.p.notna()].nsmallest(4, "p")
    fig, axes = plt.subplots(1, len(best), figsize=(3.3 * len(best), 3.3), squeeze=False, layout="constrained")
    for ax, (_, r) in zip(axes[0], best.iterrows()):
        v = pct[r.feature]
        for arm, st in ARM.items():
            s = (meta.Treatment == arm) & (v > 0)
            ax.scatter(vol[s], v[s], marker=st["marker"], color=st["color"], s=44,
                       edgecolors="white", linewidths=0.6, label=arm, zorder=3)
            z = (meta.Treatment == arm) & (v == 0)
            ax.scatter(vol[z], np.full(z.sum(), v[v > 0].min() / 3), marker=st["marker"], facecolors="none",
                       edgecolors=st["color"], s=30, linewidths=0.9, zorder=2)
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator(VOL_TICKS))
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_xticklabels([str(t) for t in VOL_TICKS])
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda y, _: f"{y:g}"))
        ax.set_title(label(r.taxon), fontsize=9.5, color=INK, loc="left", style="italic")
        ax.text(0.02, 0.97, f"coef {r.coef:+.2f}, p = {r.p:.2g}, q = {r.q:.2f}", transform=ax.transAxes,
                ha="left", va="top", fontsize=8, color=MUTED)
        ax.set_xlabel(f"{VOLUME_LABEL} (mm³, log)", fontsize=8.5, color=MUTED)
        ax.tick_params(labelsize=8, colors=MUTED)
        for s_ in ("top", "right"):
            ax.spines[s_].set_visible(False)
    axes[0][0].set_ylabel("share of reads, % (log; hollow: absent)", fontsize=8.5, color=MUTED)
    axes[0][0].legend(frameon=False, fontsize=8, loc="lower right")
    save(fig, out, f"MaAsLin3_tumour_{tag}_scatter")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="in_dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--tag", default="volume")
    ap.add_argument("--top", type=int, default=20)
    a = ap.parse_args()
    rows = pd.read_csv(os.path.join(a.in_dir, f"MaAsLin3_tumour_{a.tag}_rows.tsv"), sep="\t")
    rows = rows[rows.term == TERM]
    for genus_only in (False, True):
        forest(rows, genus_only, a.top, a.out, a.tag)
    scatter(rows, a.in_dir, a.out, a.tag)


if __name__ == "__main__":
    main()
