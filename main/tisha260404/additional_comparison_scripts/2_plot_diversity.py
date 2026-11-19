#!/usr/bin/env python3
"""Diversity figures for the tumour-volume report, from 2_diversity.R's tables.

  diversity_alpha.png      each alpha metric against tumour volume (log axis), with
                           each arm's line from the tested model (one shared slope)
  diversity_alpha_by_arm.png  the same with a slope per arm (Treatment x volume check)
  diversity_beta_pcoa.png  PCoA of each distance matrix, shaded by tumour volume
  diversity_dispersion.png each mouse's distance from its fitted position against volume

Arm colours and markers from tumour_style.ARM (RS light circles, RS+IR dark triangles). Inside the
qiime2 container:
    python3 2_plot_diversity.py --div DIR --out DIR
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LogNorm  # noqa: E402
from matplotlib.ticker import FixedLocator, NullLocator  # noqa: E402

from tumour_style import ARM, VOLUME_LABEL, INK, MUTED, VOLUME_CMAP, dispersion_figure, save  # noqa: E402

VOL_TICKS = [75, 100, 150, 200, 300, 400]
ALPHA = {"shannon": "Shannon", "simpson": "Simpson", "evenness": "Pielou's evenness", "chao1": "Chao1",
         "faith_pd": "Faith's PD"}
BETA = {"jaccard": "Jaccard", "bray_curtis": "Bray-Curtis",
        "unweighted_unifrac": "Unweighted UniFrac", "weighted_unifrac": "Weighted UniFrac"}


def alpha_figure(div, out, model="shared slope", name="diversity_alpha"):
    """Alpha metrics against volume with each arm's fitted line from `model`: "shared slope"
    (the tested Treatment + volume fit) or "slope per arm" (the Treatment x volume check)."""
    v = pd.read_csv(os.path.join(div, "tumour_alpha_values.tsv"), sep="\t")
    fits = pd.read_csv(os.path.join(div, "tumour_alpha.tsv"), sep="\t")
    lines = pd.read_csv(os.path.join(div, "tumour_alpha_lines.tsv"), sep="\t")
    lines = lines[lines.model == model]
    metrics = [m for m in ALPHA if m in set(v.metric)]
    fig, axes = plt.subplots(1, len(metrics), figsize=(3.2 * len(metrics), 3.3), squeeze=False)
    for ax, m in zip(axes[0], metrics):
        d = v[v.metric == m]
        for arm, st in ARM.items():
            a = d[d.Treatment == arm]
            ax.scatter(a.TumourVolume, a.value, s=46, marker=st["marker"], color=st["color"],
                       edgecolors="white", linewidths=0.6, label=arm, zorder=3)
            ln = lines[(lines.metric == m) & (lines.Treatment == arm)].iloc[0]
            x = np.geomspace(a.TumourVolume.min(), a.TumourVolume.max(), 50)
            ax.plot(x, ln.intercept + ln.slope * np.log10(x), color=st["color"], lw=1.6, zorder=2)
        f = fits[(fits.metric == m) & (fits.term == "log10_volume")].iloc[0]
        # Per SD of log10 volume, the unit MaAsLin3 reports in (it standardises).
        sd = np.log10(d.drop_duplicates("sampleid").TumourVolume).std()
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(FixedLocator(VOL_TICKS))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xticklabels([str(t) for t in VOL_TICKS])
        lo, hi = ax.get_ylim()
        ax.set_ylim(lo, hi + 0.22 * (hi - lo))  # room for the label above the data
        ax.set_title(ALPHA[m], fontsize=10.5, color=INK, loc="left")
        if model == "shared slope":
            label = f"{f.coef * sd:+.3g} per SD of log10 volume\np = {f.p:.2g}"
        else:
            slopes = "  ".join(f"{arm} {r.slope * sd:+.3g}" for arm in ARM
                               for r in [lines[(lines.metric == m) & (lines.Treatment == arm)].iloc[0]])
            label = f"per SD: {slopes}\ninteraction p = {lines[lines.metric == m].interaction_p.iloc[0]:.2g}"
        ax.text(0.02, 0.97, label, transform=ax.transAxes,
                ha="left", va="top", fontsize=8, color=MUTED)
        ax.set_xlabel(f"{VOLUME_LABEL} (mm³, log)", fontsize=8.5, color=MUTED)
        ax.tick_params(labelsize=8, colors=MUTED)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    h, lab = axes[0][0].get_legend_handles_labels()
    fig.legend(h, lab, frameon=False, fontsize=8.5, loc="lower center", ncol=len(lab))
    save(fig, out, name)


def pcoa_figure(div, out):
    p = pd.read_csv(os.path.join(div, "tumour_pcoa.tsv"), sep="\t")
    v = (pd.read_csv(os.path.join(div, "tumour_alpha_values.tsv"), sep="\t")
         .drop_duplicates("sampleid").set_index("sampleid"))
    metrics = [m for m in BETA if m in set(p.metric)]
    norm = LogNorm(vmin=v.TumourVolume.min(), vmax=v.TumourVolume.max())
    fig, axes = plt.subplots(1, len(metrics), figsize=(4.4 * len(metrics), 3.9), squeeze=False,
                             layout="constrained")
    for ax, m in zip(axes[0], metrics):
        d = p[p.metric == m].set_index("sampleid").join(v[["Treatment", "Cage", "TumourVolume"]])
        for arm, st in ARM.items():
            a = d[d.Treatment == arm]
            sc = ax.scatter(a.PC1, a.PC2, s=62, marker=st["marker"], c=a.TumourVolume, cmap=VOLUME_CMAP, norm=norm,
                            edgecolors=st["color"], linewidths=1.4, label=arm, zorder=3)
        for sid, r in d.iterrows():
            ax.annotate(r.Cage, (r.PC1, r.PC2), xytext=(4, 3), textcoords="offset points", fontsize=6.5, color=MUTED)
        ax.set_title(BETA[m], fontsize=10.5, color=INK, loc="left")
        ax.set_xlabel(f"PCo1 ({d.PC1_pct.iloc[0]:.0f}%)", fontsize=8.5, color=MUTED)
        ax.set_ylabel(f"PCo2 ({d.PC2_pct.iloc[0]:.0f}%)", fontsize=8.5, color=MUTED)
        ax.tick_params(labelsize=8, colors=MUTED)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    # Outline-only keys: fill means volume, the outline and shape the arm.
    keys = [plt.Line2D([], [], ls="", marker=st["marker"], ms=8, mfc="white", mec=st["color"], mew=1.4, label=arm)
            for arm, st in ARM.items()]
    axes[0][0].legend(handles=keys, frameon=False, fontsize=8.5, loc="lower left")
    cb = fig.colorbar(sc, ax=axes[0].tolist(), shrink=0.8, pad=0.02)
    cb.ax.yaxis.set_major_locator(FixedLocator(VOL_TICKS))
    cb.ax.yaxis.set_minor_locator(NullLocator())
    cb.ax.set_yticklabels([str(t) for t in VOL_TICKS])
    cb.set_label(f"{VOLUME_LABEL} (mm³)", fontsize=8.5, color=MUTED)
    cb.ax.tick_params(labelsize=8, colors=MUTED)
    cb.outline.set_visible(False)
    save(fig, out, "diversity_beta_pcoa")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--div", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    alpha_figure(a.div, a.out)
    alpha_figure(a.div, a.out, "slope per arm", "diversity_alpha_by_arm")
    pcoa_figure(a.div, a.out)
    v = pd.read_csv(os.path.join(a.div, "tumour_dispersion_values.tsv"), sep="\t").rename(columns={"metric": "key"})
    b = pd.read_csv(os.path.join(a.div, "tumour_beta.tsv"), sep="\t")
    b = b[b.analysis == "dispersion"].set_index("metric")
    sd = np.log10(v.drop_duplicates("sampleid").TumourVolume).std()
    panels = {m: BETA[m] for m in BETA if m in b.index}
    dispersion_figure(v, {m: (b.at[m, "coef"] * sd, b.at[m, "p"]) for m in panels}, panels, a.out, "diversity_dispersion")


if __name__ == "__main__":
    main()
