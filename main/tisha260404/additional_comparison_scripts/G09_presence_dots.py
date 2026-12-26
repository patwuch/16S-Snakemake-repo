#!/usr/bin/env python3
"""Presence dot map for one two-group comparison (grouped reports, shared by tisha260404 and
tisha260707), drawn as 4_structural_zeros.py draws the tumour-volume report's: one row per taxon
seen in at least --min-samples of the comparison's mice, one column per group; dot size is the
share of the group's mice carrying the taxon (no dot: none), shade the group's mean share of
reads (log scale; a mouse without the taxon counts as 0). Rows are clustered on presence.

    python3 G09_presence_dots.py --dir COMPARISON_DIR --inputs INPUT_DIR --levels A,B [--min-samples 2]
Writes <dir>/figures/presence_dots{,_gplus}.{png,svg,tsv}. Colours from GROUPS_COLOURS.
(in containers/qiime2-2025.10-amplicon-core.sif)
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

INK, MUTED = "#2b2b28", "#6b6b66"
RAMP = ["#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"]


def ranks(taxon):
    return [p.strip() for p in taxon.split(";") if p.strip() and not p.strip().endswith("__")]


def genus_or_above(taxon):
    return not ranks(taxon)[-1].startswith("s__")


def label(taxon):
    r = ranks(taxon)
    name = r[-1][3:]
    if r[-1].startswith("s__"):
        return name
    rank = {"g": "genus", "f": "family", "o": "order", "c": "class", "p": "phylum"}.get(r[-1][0], "higher rank")
    return f"{name} (no species call)" if rank == "genus" else f"{name} ({rank} only)"


def save(fig, out, name):
    os.makedirs(out, exist_ok=True)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  wrote {name}")


def draw(genus_only, pres, mean, norm, sizes, groups, colours, out):
    if genus_only:
        keep = [genus_or_above(t) for t in pres.index]
        pres, mean = pres[keep], mean[keep]
    Z = linkage(pres.values, method="average", metric="euclidean")
    order = [pres.index[i] for i in leaves_list(Z)]
    pres, mean = pres.loc[order], mean.loc[order]
    n = len(order)
    fig = plt.figure(figsize=(6.0, 2.3 + 0.2 * n))
    h = fig.get_figheight()
    top, bot = 1 - 1.5 / h, 1.0 / h
    ax_d = fig.add_axes([0.01, bot, 0.08, top - bot])
    ax = fig.add_axes([0.11, bot, 0.10, top - bot])
    dendrogram(Z, ax=ax_d, orientation="left", no_labels=True, color_threshold=0, above_threshold_color=MUTED)
    ax_d.invert_yaxis()
    ax_d.axis("off")
    cmap = LinearSegmentedColormap.from_list("seq", RAMP)
    area = lambda f: 150 * f   # noqa: E731  dot area proportional to the share of mice
    for i in range(n):
        ax.axhline(i, color="#eeeeeb", lw=0.5, zorder=0)
    yy, xx = np.nonzero(pres.values)
    ax.scatter(xx, yy, s=area(pres.values[yy, xx]), c=mean.values[yy, xx], cmap=cmap, norm=norm,
               edgecolors="white", linewidths=0.4, zorder=2)
    ax.set_xlim(-0.5, len(groups) - 0.5)
    ax.set_ylim(n - 0.5, -0.5)
    ax.set_xticks(range(len(groups)), [f"{g} (n={sizes[g]})" for g in groups], rotation=60, ha="left", fontsize=8.5)
    ax.xaxis.tick_top()
    ax.tick_params(axis="x", pad=16)
    for i, g in enumerate(groups):
        ax.add_patch(plt.Rectangle((i - 0.5, -1.25), 1, 0.6, color=colours.get(g, MUTED), clip_on=False))
    ax.set_yticks(range(n), [label(t) for t in order], fontsize=8.5, color=INK)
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
             if lo < t < hi and abs(np.log10(t / lo)) > 1.0 and abs(np.log10(t / hi)) > 0.6]
    cb.set_ticks([lo] + ticks + [hi], labels=[f"{lo:.1g}%"] + [f"{t:g}%" for t in ticks] + [f"{hi:.2g}%"])
    cb.ax.minorticks_off()
    cb.set_label("group mean share of reads\n(log scale; absent mice count as 0)", fontsize=8.5, color=MUTED)
    cb.ax.tick_params(labelsize=8, colors=MUTED)
    cb.outline.set_visible(False)
    steps = [0.25, 0.5, 0.75, 1]
    kax = fig.add_axes([0.58, bot - 0.52 / h, 0.28, 0.30 / h])
    kax.scatter(range(len(steps)), [0] * len(steps), s=[area(c) for c in steps], color=MUTED,
                edgecolors="white", lw=0.4)
    for j, c in enumerate(steps):
        kax.text(j, -0.9, f"{c:.0%}", ha="center", va="top", fontsize=8, color=MUTED)
    kax.text((len(steps) - 1) / 2, -2.1, "share of the group's mice with the taxon (no dot: none)",
             ha="center", va="top", fontsize=8.5, color=MUTED)
    kax.set_xlim(-0.6, len(steps) - 0.4)
    kax.set_ylim(-2.5, 0.8)
    kax.axis("off")
    name = f"presence_dots{'_gplus' if genus_only else ''}"
    save(fig, out, name)
    absent = pres == 0
    pd.DataFrame([{"taxa": n, "structural_zeros": int(absent.any(axis=1).sum()),
                   **{f"absent_{g}": int(absent[g].sum()) for g in groups}}]).to_csv(
        os.path.join(out, f"{name}.tsv"), sep="\t", index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--inputs", required=True)
    ap.add_argument("--levels", required=True)
    ap.add_argument("--min-samples", type=int, default=2)
    a = ap.parse_args()
    groups = a.levels.split(",")
    colours = dict(p.split("=", 1) for p in os.environ.get("GROUPS_COLOURS", "").split(";") if p)
    meta = pd.read_csv(os.path.join(a.dir, "metadata.tsv"), sep="\t", index_col=0)
    counts = pd.read_csv(os.path.join(a.inputs, "counts_Greengenes2.tsv"), sep="\t", index_col=0)
    key = pd.read_csv(os.path.join(a.inputs, "feature_key.tsv"), sep="\t", index_col=0, quoting=3)["taxon"]
    pct = 100 * counts.div(counts.sum(axis=1), axis=0)
    pct.columns = key.loc[pct.columns].values
    pct = pct.loc[meta.index].T
    pct = pct[(pct > 0).sum(axis=1) >= a.min_samples]
    in_g = {g: (meta.Group == g).values for g in groups}
    sizes = {g: int(in_g[g].sum()) for g in groups}
    pres = pd.DataFrame({g: (pct.loc[:, in_g[g]] > 0).mean(axis=1) for g in groups})
    mean = pd.DataFrame({g: pct.loc[:, in_g[g]].mean(axis=1) for g in groups})
    shown = mean.values[pres.values > 0]
    norm = LogNorm(vmin=shown.min(), vmax=shown.max())
    for genus_only in (False, True):
        draw(genus_only, pres, mean, norm, sizes, groups, colours, os.path.join(a.dir, "figures"))


if __name__ == "__main__":
    main()
