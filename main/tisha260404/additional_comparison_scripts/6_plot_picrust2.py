#!/usr/bin/env python3
"""PICRUSt2 figures for the tumour-volume report.

  picrust2_nsti        weighted NSTI per sample against tumour volume
  picrust2_pcoa        PCoA of each level's Bray-Curtis distances, shaded by volume
  picrust2_volcano     volume coefficient against p, abundance model, one panel per level
  picrust2_dispersion  each mouse's distance from its fitted position against volume

Inside the qiime2 container:
    python3 6_plot_picrust2.py --picrust2 DIR --tables DIR --meta M --out DIR
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
from matplotlib.ticker import FixedLocator, MaxNLocator, NullLocator  # noqa: E402

from pcoa_ellipse import ellipse  # noqa: E402
from tumour_style import ARM, VOLUME_LABEL, INK, MUTED, VOLUME_CMAP, dispersion_figure, save  # noqa: E402

LEVELS = {"MetaCyc": "MetaCyc pathways", "EC": "Enzymes (EC)", "KO": "KEGG orthologs (KO)"}
VOL_TICKS = [75, 100, 150, 200, 300, 400]


def vol_axis(ax):
    ax.set_xscale("log")
    ax.xaxis.set_major_locator(FixedLocator(VOL_TICKS))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.set_xticklabels([str(t) for t in VOL_TICKS])


def style(ax):
    ax.tick_params(labelsize=8, colors=MUTED)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def arm_keys():
    return [plt.Line2D([], [], ls="", marker=st["marker"], ms=7, mfc="white", mec=st["color"], mew=1.4, label=arm)
            for arm, st in ARM.items()]


def nsti(pic, meta, out):
    wn = pd.read_csv(os.path.join(pic, "pipeline", "KO_metagenome_out", "weighted_nsti.tsv.gz"), sep="\t", index_col=0)
    d = meta.join(wn, how="inner")
    if len(d) != len(meta):
        raise SystemExit(f"weighted NSTI for {len(d)} of {len(meta)} samples")
    fig, ax = plt.subplots(figsize=(5.2, 3.4))
    for arm, st in ARM.items():
        a = d[d.Treatment == arm]
        ax.scatter(a.TumourVolume, a.weighted_NSTI, marker=st["marker"], color=st["color"], s=44,
                   edgecolors="white", linewidths=0.6, label=arm)
    vol_axis(ax)
    ax.set_ylim(0, max(0.2, d.weighted_NSTI.max() * 1.15))
    ax.set_xlabel(f"{VOLUME_LABEL} (mm³, log)", fontsize=8.5, color=MUTED)
    ax.set_ylabel("weighted NSTI", fontsize=8.5, color=MUTED)
    ax.set_title("Distance of each sample's ASVs to their nearest reference genome", fontsize=9.5, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=8)
    style(ax)
    fig.tight_layout()
    save(fig, out, "picrust2_nsti")
    return d.weighted_NSTI


def pcoa(tables, meta, out):
    p = pd.read_csv(os.path.join(tables, "PICRUSt2_pcoa.tsv"), sep="\t")
    norm = LogNorm(vmin=meta.TumourVolume.min(), vmax=meta.TumourVolume.max())
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.9), layout="constrained")
    for ax, lv in zip(axes, LEVELS):
        d = p[p.level == lv].set_index("sampleid").join(meta)
        for arm, st in ARM.items():
            a = d[d.Treatment == arm]
            sc = ax.scatter(a.PC1, a.PC2, s=58, marker=st["marker"], c=a.TumourVolume, cmap=VOLUME_CMAP, norm=norm,
                            edgecolors=st["color"], linewidths=1.4, zorder=3)
            ellipse(ax, a.PC1, a.PC2, st["color"])
        for _, r in d.iterrows():
            ax.annotate(r.Cage, (r.PC1, r.PC2), xytext=(4, 3), textcoords="offset points", fontsize=6.5, color=MUTED)
        ax.set_title(LEVELS[lv], fontsize=10.5, color=INK, loc="left")
        ax.set_xlabel(f"PCo1 ({d.PC1_pct.iloc[0]:.0f}%)", fontsize=8.5, color=MUTED)
        ax.set_ylabel(f"PCo2 ({d.PC2_pct.iloc[0]:.0f}%)", fontsize=8.5, color=MUTED)
        ax.xaxis.set_major_locator(MaxNLocator(5))
        style(ax)
    axes[0].legend(handles=arm_keys(), frameon=False, fontsize=8.5, loc="best")
    cb = fig.colorbar(sc, ax=list(axes), shrink=0.8, pad=0.02)
    cb.ax.yaxis.set_major_locator(FixedLocator(VOL_TICKS))
    cb.ax.yaxis.set_minor_locator(NullLocator())
    cb.ax.set_yticklabels([str(t) for t in VOL_TICKS])
    cb.set_label(f"{VOLUME_LABEL} (mm³)", fontsize=8.5, color=MUTED)
    cb.ax.tick_params(labelsize=8, colors=MUTED)
    cb.outline.set_visible(False)
    save(fig, out, "picrust2_pcoa")


def volcano(tables, out):
    fig, axes = plt.subplots(1, 3, figsize=(12.5, 3.6), layout="constrained")
    for ax, lv in zip(axes, LEVELS):
        r = pd.read_csv(os.path.join(tables, lv, "MaAsLin3_tumour_picrust2_rows.tsv"), sep="\t")
        r = r[(r.term == "log10_volume") & (r.model == "abundance") & r.p.notna()]
        col = np.where(r.q < 0.05, "#1f6f8b", np.where(r.p < 0.05, "#9a6700", "#b8c1c8"))
        ax.scatter(r.coef, -np.log10(r.p), s=9, c=col, linewidths=0, alpha=0.85)
        ax.axvline(0, color=MUTED, lw=0.7)
        ax.axhline(-np.log10(0.05), color=MUTED, lw=0.7, ls=":")
        ax.set_title(f"{LEVELS[lv]}: {len(r)} fitted, {int((r.q < 0.05).sum())} with q < 0.05",
                     fontsize=10, color=INK, loc="left")
        ax.set_xlabel("change in log2 share per SD of log10 volume", fontsize=8.5, color=MUTED)
        ax.set_ylabel("−log10 p", fontsize=8.5, color=MUTED)
        style(ax)
    save(fig, out, "picrust2_volcano")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--picrust2", required=True)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--meta", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    meta = pd.read_csv(a.meta, sep="\t", index_col=0)
    w = nsti(a.picrust2, meta, a.out)
    print(f"  weighted NSTI {w.min():.3f}-{w.max():.3f}, median {w.median():.3f}")
    pcoa(a.tables, meta, a.out)
    volcano(a.tables, a.out)
    v = pd.read_csv(os.path.join(a.tables, "PICRUSt2_dispersion_values.tsv"), sep="\t").rename(columns={"level": "key"})
    v = v.join(meta[["Treatment", "Cage", "TumourVolume"]], on="sampleid")
    b = pd.read_csv(os.path.join(a.tables, "PICRUSt2_permanova.tsv"), sep="\t")
    b = b[b.analysis == "dispersion"].set_index("level")
    sd = np.log10(meta.TumourVolume).std()
    dispersion_figure(v, {lv: (b.at[lv, "coef"] * sd, b.at[lv, "p"]) for lv in LEVELS}, LEVELS, a.out,
                      "picrust2_dispersion")


if __name__ == "__main__":
    main()
