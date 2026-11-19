#!/usr/bin/env python3
"""Structural zeros for the tumour-volume report: described, not tested.

Taxa are the Greengenes2 species collapse from 1_prep_maaslin3.R. Groups are the
two treatment arms, the study's only design groups: tumour volume is continuous,
and whether a taxon's presence follows it is MaAsLin3's presence model (step 1).
A taxon counts if it is seen in at least --min-samples samples; it is a
structural zero if no sample of one arm carries it.

  tables/presence_tumour_cells.tsv            every counted taxon: carriers and mean share per arm
  tables/presence_tumour_structural_zeros.tsv one row per taxon absent from one arm and seen in the other
  figures/presence_tumour_presence_dots{,_gplus}.{png,svg,tsv}
                                              clustered dot map, every taxon and genus-and-above

Inside the qiime2 container:
    python3 4_structural_zeros.py --in DIR --tables DIR --figures DIR [--min-samples 5]
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, LogNorm  # noqa: E402
from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage  # noqa: E402

from tumour_style import ARM, ARMS, INK as TEXT_INK, MUTED as MUTED_INK, genus_or_above, label, save  # noqa: E402

CELLS = ARMS
NAME = {c: c for c in CELLS}
RAMP = ["#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]


def load(in_dir):
    counts = pd.read_csv(os.path.join(in_dir, "counts_Greengenes2.tsv"), sep="\t", index_col=0)
    meta = pd.read_csv(os.path.join(in_dir, "metadata.tsv"), sep="\t", index_col=0)
    key = pd.read_csv(os.path.join(in_dir, "feature_key.tsv"), sep="\t", index_col=0).taxon
    pct = 100 * counts.div(counts.sum(axis=1), axis=0)
    pct.columns = key.loc[pct.columns].values
    return meta.loc[pct.index], pct.T   # taxa x samples


def draw(genus_only, pres, mean, norm, sizes, out_dir):
    if genus_only:
        keep = [genus_or_above(t) for t in pres.index]
        pres, mean = pres[keep], mean[keep]
    Z = linkage(pres.values, method="average", metric="euclidean")
    order = [pres.index[i] for i in leaves_list(Z)]
    pres, mean = pres.loc[order], mean.loc[order]
    n = len(order)
    fig = plt.figure(figsize=(6.4, 2.3 + 0.2 * n))
    h = fig.get_figheight()
    top, bot = 1 - 1.5 / h, 1.0 / h
    ax_d = fig.add_axes([0.01, bot, 0.08, top - bot])
    ax = fig.add_axes([0.11, bot, 0.15, top - bot])
    dendrogram(Z, ax=ax_d, orientation="left", no_labels=True, color_threshold=0, above_threshold_color=MUTED_INK)
    ax_d.invert_yaxis()
    ax_d.axis("off")
    cmap = LinearSegmentedColormap.from_list("seq", RAMP)
    area = lambda f: 150 * f   # noqa: E731  dot area proportional to the share of samples
    for i in range(n):
        ax.axhline(i, color="#eeeeeb", lw=0.5, zorder=0)
    yy, xx = np.nonzero(pres.values)
    ax.scatter(xx, yy, s=area(pres.values[yy, xx]), c=mean.values[yy, xx], cmap=cmap, norm=norm,
               edgecolors="white", linewidths=0.4, zorder=2)
    ax.set_xlim(-0.5, len(CELLS) - 0.5)
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_xticks(range(len(CELLS)), [f"{NAME[c]} (n={sizes[c]})" for c in CELLS], rotation=60, ha="left", fontsize=8.5)
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", pad=16)
    for i, c in enumerate(CELLS):
        ax.add_patch(plt.Rectangle((i - 0.5, -1.25), 1, 0.6, color=ARM[c]["color"], clip_on=False))
    ax.set_yticks(range(n), [label(t) for t in order], fontsize=8.5, color=TEXT_INK)
    ax.yaxis.tick_right()
    for tl in ax.get_yticklabels():
        tl.set_fontstyle("italic")
    ax.tick_params(length=0)
    for s_ in ax.spines.values():
        s_.set_visible(False)

    cax = fig.add_axes([0.08, bot - 0.40 / h, 0.34, 0.10 / h])
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=cmap, norm=norm), cax=cax, orientation="horizontal")
    lo, hi = norm.vmin, norm.vmax
    ticks = [t for t in (0.001, 0.01, 0.1, 1, 10)
             if lo < t < hi and abs(np.log10(t / lo)) > 0.6 and abs(np.log10(t / hi)) > 0.6]
    cb.set_ticks([lo] + ticks + [hi], labels=[f"{lo:.1g}%"] + [f"{t:g}%" for t in ticks] + [f"{hi:.2g}%"])
    cb.ax.minorticks_off()
    cb.set_label("group mean share of reads\n(log scale; absent samples count as 0)", fontsize=8.5, color=MUTED_INK)
    cb.ax.tick_params(labelsize=8, colors=MUTED_INK)
    cb.outline.set_visible(False)
    steps = [0.25, 0.5, 0.75, 1]
    kax = fig.add_axes([0.58, bot - 0.52 / h, 0.28, 0.30 / h])
    kax.scatter(range(len(steps)), [0] * len(steps), s=[area(c) for c in steps], color=MUTED_INK,
                edgecolors="white", lw=0.4)
    for j, c in enumerate(steps):
        kax.text(j, -0.9, f"{c:.0%}", ha="center", va="top", fontsize=8, color=MUTED_INK)
    kax.text((len(steps) - 1) / 2, -2.1, "share of the group's samples with the taxon (no dot: none)",
             ha="center", va="top", fontsize=8.5, color=MUTED_INK)
    kax.set_xlim(-0.6, len(steps) - 0.4)
    kax.set_ylim(-2.5, 0.8)
    kax.axis("off")

    name = f"presence_tumour{'_gplus' if genus_only else ''}_presence_dots"
    save(fig, out_dir, name)
    absent = pres == 0
    side = {"taxa": n, "structural_zeros": int(absent.any(axis=1).sum()),
            **{f"absent_{NAME[c]}": int(absent[c].sum()) for c in CELLS},
            "min_pct": norm.vmin, "max_pct": norm.vmax}
    pd.DataFrame([side]).to_csv(os.path.join(out_dir, f"{name}.tsv"), sep="\t", index=False)
    print(f"    {side}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="in_dir", required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--figures", required=True)
    ap.add_argument("--min-samples", type=int, default=5)
    a = ap.parse_args()

    meta, pct = load(a.in_dir)
    pct = pct[(pct > 0).sum(axis=1) >= a.min_samples]
    cell = list(meta.Treatment)
    sizes = {c: sum(x == c for x in cell) for c in CELLS}
    in_cell = {c: np.array([x == c for x in cell]) for c in CELLS}
    pres = pd.DataFrame({c: (pct.loc[:, in_cell[c]] > 0).mean(axis=1) for c in CELLS})
    mean = pd.DataFrame({c: pct.loc[:, in_cell[c]].mean(axis=1) for c in CELLS})
    # Share of reads in the samples that carry it.
    where = pd.DataFrame({c: pct.loc[:, in_cell[c]].where(pct.loc[:, in_cell[c]] > 0).mean(axis=1) for c in CELLS})

    os.makedirs(a.tables, exist_ok=True)
    out = pd.DataFrame({"taxon": pct.index, "label": [label(t) for t in pct.index],
                        "samples_with": (pct > 0).sum(axis=1).values})
    for c in CELLS:
        out[f"{NAME[c]}_carriers"] = (pres[c] * sizes[c]).round().astype(int).values
        out[f"{NAME[c]}_n"] = sizes[c]
        out[f"{NAME[c]}_mean_pct"] = mean[c].values
    out["structural_zero"] = (pres == 0).any(axis=1).values
    out.to_csv(os.path.join(a.tables, "presence_tumour_cells.tsv"), sep="\t", index=False)

    rows = []
    for t in pct.index:
        for absent, seen in ((CELLS[0], CELLS[1]), (CELLS[1], CELLS[0])):
            if pres.at[t, absent] == 0 and pres.at[t, seen] > 0:
                rows.append({"taxon": t, "label": label(t), "absent_from": absent, "seen_in": seen,
                             "carriers_in_other": int(round(pres.at[t, seen] * sizes[seen])),
                             "n_other": sizes[seen], "pct_where_present": where.at[t, seen],
                             "complete_separation": pres.at[t, seen] == 1})
    sz = pd.DataFrame(rows)
    sz.to_csv(os.path.join(a.tables, "presence_tumour_structural_zeros.tsv"), sep="\t", index=False)
    print(f"  {len(pct)} taxa in >= {a.min_samples} samples; {int(out.structural_zero.sum())} structural zeros; "
          f"{len(sz)} absent from one arm")

    shown = mean.values[pres.values > 0]
    norm = LogNorm(vmin=shown.min(), vmax=shown.max())
    for genus_only in (False, True):
        draw(genus_only, pres, mean, norm, sizes, a.figures)


if __name__ == "__main__":
    main()
