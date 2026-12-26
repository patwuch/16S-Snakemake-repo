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

from pcoa_ellipse import ellipse  # noqa: E402
import sys  # noqa: E402
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "scripts"))
import stats_box as sb  # noqa: E402  shared PERMANOVA/PERMDISP box (green/orange on q)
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
    vol = fits[fits.term == "log10_volume"]   # q across the five metrics, as the report's alpha table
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
            q = dict(zip(vol.metric, bh(vol.p.values)))[m]
            label = f"{f.coef * sd:+.3g} per SD of log10 volume\np = {sb.fmt(f.p)}, q = {sb.fmt(q)}"
        else:
            slopes = "  ".join(f"{arm} {r.slope * sd:+.3g}" for arm in ARM
                               for r in [lines[(lines.metric == m) & (lines.Treatment == arm)].iloc[0]])
            label = f"per SD: {slopes}\ninteraction p = {lines[lines.metric == m].interaction_p.iloc[0]:.2g}"
        sig = model == "shared slope" and q < 0.05   # shared rule: bold green when q < 0.05
        ax.text(0.02, 0.97, label, transform=ax.transAxes, ha="left", va="top", fontsize=8,
                color=sb.GREEN if sig else MUTED, fontweight="bold" if sig else "normal")
        ax.set_xlabel(f"{VOLUME_LABEL} (mm³, log)", fontsize=8.5, color=MUTED)
        ax.tick_params(labelsize=8, colors=MUTED)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    h, lab = axes[0][0].get_legend_handles_labels()
    fig.legend(h, lab, frameon=False, fontsize=8.5, loc="lower center", ncol=len(lab))
    save(fig, out, name)


def bh(p):
    """Benjamini-Hochberg, as the report's q columns (across the four metrics, per term)."""
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n); out[o] = np.minimum(q, 1); return out


def beta_box_lines(beta, metric):
    """PERMANOVA (volume; treatment untestable within cage) and the spread model, as the report tables."""
    b = beta.set_index(["metric", "analysis", "term"])
    v = b.loc[(metric, "permanova", "log10_volume")]
    t = b.loc[(metric, "permanova", "Treatment")]
    d = b.loc[(metric, "dispersion", "log10_volume")]
    return [[(f"{'PERMANOVA':<11}{'Tumour volume':<15}F={v.F:<5.2f} R²={v.R2 * 100:>3.0f}%  ", None)]
            + sb.pq(v.p, v.q, "permanova"),
            [(f"{'':<11}{'Treatment':<15}F={t.F:<5.2f} R²={t.R2 * 100:>3.0f}%  not testable within cage", None)],
            [(f"{'Spread':<11}{'Tumour volume':<15}{'':<17}", None)] + sb.pq(d.p, d.q, "permdisp")]


def r2_figure(div, out):
    """Stacked PERMANOVA R² per metric: tumour volume, treatment (no p: constant within cage), and what
    is left between mice. Marginal R² need not sum to 1 exactly; each segment is drawn at its own value."""
    beta = pd.read_csv(os.path.join(div, "tumour_beta.tsv"), sep="\t")
    pm = beta[beta.analysis == "permanova"].set_index(["metric", "term"])
    vq = dict(zip([m for m in BETA if (m, "log10_volume") in pm.index],
                  bh([pm.loc[(m, "log10_volume")].p for m in BETA if (m, "log10_volume") in pm.index])))
    metrics = [m for m in BETA if m in vq][::-1]
    parts = [("log10_volume", "Tumour volume", "#7b3294"), ("Treatment", "Treatment", "#e08214")]
    fig, ax = plt.subplots(figsize=(9, 0.55 * len(metrics) + 1.3))
    for y, m in enumerate(metrics):
        left = 0
        for term, lab, colr in parts:
            v = pm.loc[(m, term)].R2 * 100
            ax.barh(y, v, left=left, height=0.6, color=colr, edgecolor="white", lw=1.5)
            ax.text(left + v / 2, y, f"{v:.0f}%", ha="center", va="center", fontsize=8, color="white")
            left += v
        ax.barh(y, 100 - left, left=left, height=0.6, color="#dcdcd7", edgecolor="white", lw=1.5)
        ax.text(101, y, f"volume q={sb.fmt(vq[m])}", va="center", fontsize=8, color=INK)
    ax.set_yticks(range(len(metrics)), [BETA[m] for m in metrics])
    ax.set_xlim(0, 118)
    ax.set_xlabel("share of variation in distances (PERMANOVA R², %); grey: between mice, unexplained", color=MUTED)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for _, _, c in parts]
    ax.legend(handles, [lab for _, lab, _ in parts], ncol=2, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0))
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.tight_layout()
    save(fig, out, "diversity_permanova_r2")


def pcoa_figure(div, out):
    p = pd.read_csv(os.path.join(div, "tumour_pcoa.tsv"), sep="\t")
    beta = pd.read_csv(os.path.join(div, "tumour_beta.tsv"), sep="\t")
    beta["q"] = np.nan
    for (an, term), g in beta[beta.p.notna()].groupby(["analysis", "term"]):
        beta.loc[g.index, "q"] = bh(g.p.values)
    v = (pd.read_csv(os.path.join(div, "tumour_alpha_values.tsv"), sep="\t")
         .drop_duplicates("sampleid").set_index("sampleid"))
    metrics = [m for m in BETA if m in set(p.metric)]
    norm = LogNorm(vmin=v.TumourVolume.min(), vmax=v.TumourVolume.max())
    fig, axes = plt.subplots(1, len(metrics), figsize=(4.4 * len(metrics), 3.9), squeeze=False,
                             layout="constrained")
    fig.suptitle("Tests on the full distance matrix under each panel (q across the four metrics). " + sb.KEY.replace(
        "PERMDISP", "spread"), fontsize=8.5, color=MUTED)
    for ax, m in zip(axes[0], metrics):
        d = p[p.metric == m].set_index("sampleid").join(v[["Treatment", "Cage", "TumourVolume"]])
        for arm, st in ARM.items():
            a = d[d.Treatment == arm]
            sc = ax.scatter(a.PC1, a.PC2, s=62, marker=st["marker"], c=a.TumourVolume, cmap=VOLUME_CMAP, norm=norm,
                            edgecolors=st["color"], linewidths=1.4, label=arm, zorder=3)
            ellipse(ax, a.PC1, a.PC2, st["color"])
        for sid, r in d.iterrows():
            ax.annotate(r.Cage, (r.PC1, r.PC2), xytext=(4, 3), textcoords="offset points", fontsize=6.5, color=MUTED)
        ax.set_title(BETA[m], fontsize=10.5, color=INK, loc="left")
        sb.box(ax, beta_box_lines(beta, m), y=-0.2, fontsize=6.6)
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
    r2_figure(a.div, a.out)
    v = pd.read_csv(os.path.join(a.div, "tumour_dispersion_values.tsv"), sep="\t").rename(columns={"metric": "key"})
    b = pd.read_csv(os.path.join(a.div, "tumour_beta.tsv"), sep="\t")
    b = b[b.analysis == "dispersion"].set_index("metric")
    sd = np.log10(v.drop_duplicates("sampleid").TumourVolume).std()
    panels = {m: BETA[m] for m in BETA if m in b.index}
    dispersion_figure(v, {m: (b.at[m, "coef"] * sd, b.at[m, "p"]) for m in panels}, panels, a.out, "diversity_dispersion")


if __name__ == "__main__":
    main()
