#!/usr/bin/env python3
"""Figures for the Treatment x Radiation factorial diversity analysis.

Consumes what F04a_run_diversity_factorial.R writes, the same _run -> interface file
-> _plot split the main pipeline uses for LEfSe. Nothing is recomputed here
except the PCoA ordinations, and those are deliberately recomputed rather than
read from core-metrics-results: the stored PCoAs were fitted on all 32 samples
including the Day25 colon set, whose axes would distort a Day17-only picture.

Produces four figures, each as paired .svg + .png:
  1. alpha    - per-metric boxplots across the 3x2 design
  2. beta     - PCoA per distance metric, points with per-group ellipses
  3. permanova_r2 - PERMANOVA R2 per term, stacked per metric
  4. dispersion - betadisper distance-to-centroid per cell

Usage (from anywhere), inside the qiime2 container:
    python3 F04b_plot_diversity_factorial.py [--timepoint Day17]
"""
import argparse
import os
import subprocess
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.lines import Line2D
from matplotlib.patches import Ellipse
from skbio.stats.ordination import pcoa
from skbio import DistanceMatrix

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
STUDY_DIR = os.path.dirname(os.path.dirname(THIS_DIR))
CORE = os.path.join(STUDY_DIR, "qiime2_artifacts", "core-metrics-results")
OUT_DIR = os.path.join(STUDY_DIR, "comparison-Treatment-x-Radiation-factorial")
# Plots live in figures/, data and tables at the root. A hundred-odd plots at
# the root bury the handful of files a person actually opens.
FIG_DIR = os.path.join(OUT_DIR, "figures")
TAB_DIR = os.path.join(OUT_DIR, "tables")
os.makedirs(FIG_DIR, exist_ok=True)

TREATMENT_ORDER = ["Control", "IFA", "Inosine"]
RAD_ORDER = ["None", "IR"]
RAD_MARKERS = {"None": "o", "IR": "^"}


def group_palette(meta_full):
    """Colour and order per Group, taken from the study's own metadata.

    Read from the UNSUBSETTED metadata on purpose: the same convention the main
    pipeline uses for GROUP_COLORS, so a group keeps its colour and position
    across every comparison, including ones it does not appear in.

    Group is the Treatment x Radiation cell, so this also gives the cell palette.
    """
    for col in ("Group", "Treatment", "Radiation", "PrimaryColor", "PrimaryOrder"):
        if col not in meta_full.columns:
            raise ValueError(f"metadata has no '{col}' column; cannot take colours from it")
    spec = meta_full[["Group", "PrimaryColor", "PrimaryOrder", "Treatment", "Radiation"]].drop_duplicates()
    dup = spec.Group[spec.Group.duplicated()].unique()
    if len(dup):
        raise ValueError(f"Group(s) {list(dup)} carry more than one PrimaryColor/PrimaryOrder/cell")
    spec = spec.sort_values("PrimaryOrder")
    order = spec.Group.tolist()
    colors = dict(zip(spec.Group, spec.PrimaryColor))
    cell = {(d, r): g for g, d, r in zip(spec.Group, spec.Treatment, spec.Radiation)}
    return order, colors, cell

ALPHA_PANELS = [("shannon", "any", "Shannon"), ("simpson", "any", "Simpson"),
                ("evenness", "any", "Pielou's Evenness"), ("chao1", "any", "Chao1"),
                ("faith_pd", "Greengenes2", "Faith's PD (Greengenes2)")]
BETA_PANELS = [("jaccard", "any", "jaccard-distance-matrix.qza", "Jaccard"),
               ("bray_curtis", "any", "bray-curtis-distance-matrix.qza", "Bray-Curtis"),
               ("unweighted_unifrac", "Greengenes2", "Greengenes2-unweighted-unifrac-distance-matrix.qza", "Unweighted UniFrac (Greengenes2)"),
               ("weighted_unifrac", "Greengenes2", "Greengenes2-weighted-unifrac-distance-matrix.qza", "Weighted UniFrac (Greengenes2)")]


def export_qza(qza, want):
    tmp = tempfile.mkdtemp()
    subprocess.run(["qiime", "tools", "export", "--input-path", qza, "--output-path", tmp],
                   check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    path = os.path.join(tmp, want)
    if not os.path.exists(path):
        raise FileNotFoundError(f"{want} not produced from {qza}")
    return path


def save(fig, stem):
    for ext, kw in (("svg", {}), ("png", {"dpi": 300})):
        path = os.path.join(FIG_DIR, f"{stem}.{ext}")
        fig.savefig(path, format=ext, bbox_inches="tight", **kw)
        print(f"  wrote {path}")
    plt.close(fig)


def stat_label(stats, analysis, metric, db, term):
    row = stats[(stats.analysis == analysis) & (stats.metric == metric)
                & (stats.db == db) & (stats.term == term)]
    if row.empty or pd.isna(row.iloc[0]["p_raw"]):
        return f"{term}: n/a"
    p, q = row.iloc[0]["p_raw"], row.iloc[0]["p_BH"]
    # q is what the claim rests on; p is shown so a near-miss stays visible.
    mark = "*" if pd.notna(q) and q < 0.05 else ""
    return f"{term}: p={p:.3g}, q={q:.3g}{mark}"


def plot_alpha(alpha, stats, suffix, order, colors, cell):
    alpha = alpha.copy()
    alpha["Group"] = [cell[(d, r)] for d, r in zip(alpha.Treatment, alpha.Radiation)]
    present = [g for g in order if g in set(alpha.Group)]
    palette = [colors[g] for g in present]
    fig, axes = plt.subplots(2, 3, figsize=(16, 9.5))
    for ax in axes.ravel()[len(ALPHA_PANELS):]:
        ax.set_visible(False)
    for ax, (metric, db, label) in zip(axes.ravel(), ALPHA_PANELS):
        d = alpha[(alpha.metric == metric) & (alpha.db == db)]
        if d.empty:
            ax.set_visible(False)
            continue
        sns.boxplot(data=d, x="Group", y="value", order=present, palette=palette,
                    showfliers=False, linewidth=1.1, ax=ax)
        np.random.seed(42)   # stripplot's jitter draws from numpy's global RNG
        sns.stripplot(data=d, x="Group", y="value", order=present, size=5,
                      linewidth=0.6, edgecolor="black", color="white", ax=ax)
        ax.set_title(label, fontsize=11, weight="bold")
        ax.set_xlabel(""); ax.set_ylabel(label)
        ax.tick_params(axis="x", rotation=35)
        for lbl in ax.get_xticklabels():
            lbl.set_ha("right")
        sub = "\n".join(stat_label(stats, "alpha", metric, db, t)
                        for t in ("Treatment", "Radiation", "Treatment:Radiation"))
        ax.text(0.98, 0.98, sub, transform=ax.transAxes, fontsize=7.5,
                va="top", ha="right", family="monospace",
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.7", alpha=0.9))
    fig.suptitle("Alpha diversity, Treatment x Radiation (Day17, n=4/cell)\n"
                 "two-way ANOVA on Treatment * Radiation; q = BH within each term across the 5 metric-panels shown. "
                 "Colours/order from metadata PrimaryColor/PrimaryOrder.",
                 fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    save(fig, f"diversity_alpha{suffix}")


def plot_beta(meta, suffix, order, colors, cell):
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    for ax, (metric, db, fname, label) in zip(axes.ravel(), BETA_PANELS):
        qza = os.path.join(CORE, fname)
        if not os.path.exists(qza):
            ax.set_visible(False)
            continue
        dm = pd.read_csv(export_qza(qza, "distance-matrix.tsv"), sep="\t", index_col=0)
        ids = [s for s in meta.index if s in dm.index]
        sub = dm.loc[ids, ids]
        ord_ = pcoa(DistanceMatrix(sub.values, ids=ids))
        pts = ord_.samples.iloc[:, :2]
        pts.index = ids
        ve = ord_.proportion_explained[:2] * 100
        d = meta.loc[ids].copy()
        d["PC1"], d["PC2"] = pts.iloc[:, 0].values, pts.iloc[:, 1].values

        for treatment in TREATMENT_ORDER:
            for rad in RAD_ORDER:
                sel = d[(d.Treatment == treatment) & (d.Radiation == rad)]
                if sel.empty:
                    continue
                ax.scatter(sel.PC1, sel.PC2, c=colors[cell[(treatment, rad)]],
                           marker=RAD_MARKERS[rad], s=95, alpha=0.9,
                           edgecolor="black", linewidth=0.6, zorder=3)
                # Visual grouping only. A covariance ellipse from four points is not
                # a confidence region, and the report says so.
                if len(sel) >= 3:
                    cov = np.cov(sel.PC1, sel.PC2)
                    vals, vecs = np.linalg.eigh(cov)
                    theta = np.degrees(np.arctan2(vecs[1, -1], vecs[0, -1]))
                    w, h = 2 * np.sqrt(np.maximum(vals[::-1], 0))
                    shade = colors[cell[(treatment, rad)]]
                    ax.add_patch(Ellipse((sel.PC1.mean(), sel.PC2.mean()), w, h,
                                         angle=theta, facecolor=shade, alpha=0.10,
                                         edgecolor=shade, linestyle="--", linewidth=1.0,
                                         zorder=1))
        ax.set_title(label, fontsize=11, weight="bold")
        ax.set_xlabel(f"PC1 ({ve.iloc[0]:.1f}%)")
        ax.set_ylabel(f"PC2 ({ve.iloc[1]:.1f}%)")

    handles = [Line2D([], [], marker=RAD_MARKERS[r], ls="", mfc=colors[cell[(d, r)]],
                      mec="black", ms=9, label=cell[(d, r)])
               for d in TREATMENT_ORDER for r in RAD_ORDER]
    handles.sort(key=lambda h: order.index(h.get_label()))
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False, fontsize=10)
    # Deliberately bare: the report reads this plot on its own first, then brings
    # in PERMANOVA and PERMDISP, which run on the full distance matrix, not on these axes.
    fig.suptitle("Beta diversity, PCoA (first two axes)", fontsize=12)
    fig.tight_layout(rect=[0, 0.07, 1, 0.93])
    save(fig, f"diversity_beta_pcoa{suffix}")


# PERMANOVA terms are not groups, so they take a categorical palette of their own
# rather than the metadata group colours. Validated for colour-vision deficiency;
# the aqua slot is under 3:1 on white, which the direct labels cover.
TERM_COLORS = {"Treatment": "#2a78d6", "Radiation": "#eb6834",
               "Treatment:Radiation": "#1baf7a", "Residual": "#dcdcd7"}
TERM_LABELS = {"Treatment": "Treatment", "Radiation": "Radiation",
               "Treatment:Radiation": "Interaction", "Residual": "Residual"}


def plot_permanova_r2(stats, suffix):
    """Stacked R2 per metric: how much of the variation in distances each term
    explains. The q-values cannot show effect size, and several sit at the
    permutation floor where they all look the same."""
    perm = stats[stats.analysis == "beta_permanova"]
    rows = []
    for metric, db, _f, label in BETA_PANELS:
        r = perm[(perm.metric == metric) & (perm.db == db)].set_index("term")["effect"]
        if r.empty:
            continue
        parts = {t: float(r[t]) for t in ("Treatment", "Radiation", "Treatment:Radiation")}
        parts["Residual"] = 1 - sum(parts.values())
        rows.append((label, parts))
    rows = rows[::-1]  # first metric on top

    fig, ax = plt.subplots(figsize=(10, 3.6))
    for y, (label, parts) in enumerate(rows):
        left = 0.0
        for term, val in parts.items():
            ax.barh(y, val * 100, left=left * 100, height=0.6, color=TERM_COLORS[term],
                    edgecolor="white", linewidth=2)
            if val >= 0.04:
                ax.text((left + val / 2) * 100, y, f"{val * 100:.0f}%", ha="center",
                        va="center", fontsize=9, color="#14181d")
            left += val
    ax.set_yticks(range(len(rows)), [r[0] for r in rows])
    ax.set_xlim(0, 100)
    ax.set_xlabel("share of variation in distances (PERMANOVA R², %)")
    for side in ("top", "right", "left"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="y", length=0)
    handles = [plt.Rectangle((0, 0), 1, 1, color=TERM_COLORS[t]) for t in TERM_COLORS]
    ax.legend(handles, [TERM_LABELS[t] for t in TERM_COLORS], ncol=4, frameon=False,
              loc="lower left", bbox_to_anchor=(0, 1.0), fontsize=9)
    fig.tight_layout()
    save(fig, f"diversity_permanova_r2{suffix}")


def plot_dispersion(disp, stats, suffix, order, colors, cell):
    # betadisper labels cells "Treatment/Radiation"; show them by their metadata
    # Group name, as every other figure does.
    disp = disp[disp.grouping == "Cell"].copy()
    disp["Group"] = [cell[tuple(c.split("/"))] for c in disp.group]
    present = [g for g in order if g in set(disp.Group)]
    palette = [colors[g] for g in present]
    fig, axes = plt.subplots(2, 2, figsize=(12, 9))
    for ax, (metric, db, _f, label) in zip(axes.ravel(), BETA_PANELS):
        d = disp[(disp.metric == metric) & (disp.db == db)]
        if d.empty:
            ax.set_visible(False)
            continue
        sns.boxplot(data=d, x="Group", y="distance", order=present, palette=palette,
                    showfliers=False, linewidth=1.1, ax=ax)
        np.random.seed(42)
        sns.stripplot(data=d, x="Group", y="distance", order=present, size=5,
                      color="black", alpha=0.65, ax=ax)
        ax.set_title(label, fontsize=11, weight="bold")
        ax.set_xlabel(""); ax.set_ylabel("distance to centroid")
        ax.tick_params(axis="x", rotation=35)
        for lbl in ax.get_xticklabels():
            lbl.set_ha("right")
        ax.text(0.02, 0.97, stat_label(stats, "beta_dispersion", metric, db, "Cell"),
                transform=ax.transAxes, fontsize=8, va="top", ha="left",
                family="monospace",
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="0.7", alpha=0.85))
    fig.suptitle("Within-cell dispersion (PERMDISP distance to centroid)\n"
                 "spread, not location: tests whether a PERMANOVA result could be a "
                 "variance difference rather than a centroid shift", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    save(fig, f"diversity_dispersion{suffix}")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--timepoint", default="Day17")
    args = ap.parse_args()
    suffix = "_all-timepoints" if args.timepoint == "all" else f"_{args.timepoint}"

    # keep_default_na=False is load-bearing: "None" is a real Radiation level
    # here, and pandas' default NA list contains the string "None", so without
    # this every unirradiated sample silently becomes NaN and drops out of the
    # figures while the stats (computed in R) stay correct.
    literal = dict(keep_default_na=False, na_values=[""])
    stats = pd.read_csv(os.path.join(TAB_DIR, f"diversity_factorial{suffix}.tsv"), sep="\t")
    alpha = pd.read_csv(os.path.join(TAB_DIR, f"diversity_alpha_values{suffix}.tsv"), sep="\t", **literal)
    disp = pd.read_csv(os.path.join(TAB_DIR, f"diversity_dispersion_distances{suffix}.tsv"), sep="\t", **literal)

    # Full metadata for the palette, subset only for the data being drawn.
    meta_full = pd.read_csv(os.path.join(STUDY_DIR, "metadata.tsv"), sep="\t", index_col=0, **literal)
    order, colors, cell = group_palette(meta_full)
    meta = meta_full
    for col, expected in (("Treatment", TREATMENT_ORDER), ("Radiation", RAD_ORDER)):
        missing = set(expected) - set(meta[col].unique())
        if missing:
            raise ValueError(f"metadata {col} is missing levels {missing}; got {sorted(meta[col].unique())}")
    if args.timepoint != "all":
        meta = meta[meta.Timepoint == args.timepoint]

    print(f"[plot] {len(meta)} samples, {stats.metric.nunique()} metrics")
    plot_alpha(alpha, stats, suffix, order, colors, cell)
    plot_beta(meta, suffix, order, colors, cell)
    plot_permanova_r2(stats, suffix)
    plot_dispersion(disp, stats, suffix, order, colors, cell)


if __name__ == "__main__":
    main()
