#!/usr/bin/env python3
"""Figures and SCFA tables for one two-group comparison (grouped reports, shared by
tisha260404 and tisha260707). Reads the tables steps 2-4 wrote under <cmp>/tables:

  alpha            box plot per alpha metric, Welch p and BH q in each title
  beta_pcoa        first two PCoA axes per distance, PERMANOVA R2 and p in each title
  taxa_volcano     MaAsLin3 coefficient against -log10 p (abundance, prevalence)
  taxa_top         the 15 abundance features with the smallest p, coefficient +- 95% CI
  picrust2_pcoa    first two PCoA axes per PICRUSt2 database
  picrust2_volcano MaAsLin3 abundance model per database
  picrust2_<m>     the curated acetate/formate/propionate/butyrate features (picrust2_scfa_lists.py),
                   coefficient +- 95% CI; values in tables/PICRUSt2_<m>_results.tsv

Colours come from GROUPS_COLOURS ("Level=#hex;..."), set in run_groups/env.sh.
    python3 G06_figures.py --dir COMPARISON_DIR --levels A,B
(in containers/qiime2-2025.10-amplicon-core.sif)
"""
import argparse
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pcoa_ellipse import ellipse  # noqa: E402
from picrust2_scfa_lists import SETS  # noqa: E402
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "scripts"))
import stats_box as sb  # noqa: E402  shared PERMANOVA/PERMDISP box (green/orange on q)

INK, MUTED, GRID = "#2b2b28", "#6b6b66", "#e4e4df"
ALPHA_NAMES = {"shannon": "Shannon", "simpson": "Simpson", "evenness": "Pielou's evenness",
               "chao1": "Chao1", "faith_pd": "Faith's PD"}
BETA_NAMES = {"jaccard": "Jaccard", "bray_curtis": "Bray-Curtis",
              "unweighted_unifrac": "Unweighted UniFrac", "weighted_unifrac": "Weighted UniFrac"}
DBS = ["MetaCyc", "EC", "KO"]
DB_NAMES = {"MetaCyc": "MetaCyc pathways", "EC": "Enzymes (EC)", "KO": "KEGG orthologs (KO)"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": MUTED,
                     "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "axes.titlesize": 9.5})


def colours():
    pairs = os.environ.get("GROUPS_COLOURS", "")
    return dict(p.split("=", 1) for p in pairs.split(";") if p)


def fmt_p(p):
    if pd.isna(p):
        return "NA"
    return f"{p:.2g}" if p >= 0.001 else f"{p:.1e}"


def save(fig, out, name):
    os.makedirs(out, exist_ok=True)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out, f"{name}.{ext}"), dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  wrote {name}")


def ranks(taxon):
    return [p.strip() for p in taxon.split(";") if p.strip() and not p.strip().endswith("__")]


def taxon_label(taxon):
    """Deepest rank assigned; a placeholder is named by the rank it really reached."""
    r = ranks(taxon)
    name = r[-1][3:]
    if r[-1].startswith("s__"):
        return name
    rank = {"g": "genus", "f": "family", "o": "order", "c": "class", "p": "phylum"}.get(r[-1][0], "higher rank")
    return f"{name} (no species call)" if rank == "genus" else f"{name} ({rank} only)"


def tidy(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def alpha_fig(t, levels, col, out):
    vals = pd.read_csv(os.path.join(t, "alpha_values.tsv"), sep="\t")
    stats = pd.read_csv(os.path.join(t, "alpha.tsv"), sep="\t").set_index("metric")
    metrics = [m for m in ALPHA_NAMES if m in stats.index]
    fig, axes = plt.subplots(1, len(metrics), figsize=(2.3 * len(metrics), 3.2))
    rng = np.random.default_rng(1)
    for ax, m in zip(np.atleast_1d(axes), metrics):
        d = vals[vals.metric == m]
        data = [d.value[d.Group == lv].values for lv in levels]
        bp = ax.boxplot(data, widths=0.55, patch_artist=True, showfliers=False,
                        medianprops={"color": INK, "lw": 1.2}, whiskerprops={"color": MUTED}, capprops={"color": MUTED})
        for patch, lv in zip(bp["boxes"], levels):
            patch.set(facecolor=col[lv] + "33", edgecolor=col[lv])
        for i, (lv, y) in enumerate(zip(levels, data), 1):
            ax.scatter(i + rng.uniform(-0.12, 0.12, len(y)), y, s=22, color=col[lv], edgecolor="white", lw=0.5, zorder=3)
        ax.set_xticks([1, 2], [f"{lv}\n(n={len(y)})" for lv, y in zip(levels, data)])
        s = stats.loc[m]
        sig = s.q < 0.05   # shared rule: bold green when q < 0.05
        ax.set_title(f"{ALPHA_NAMES[m]}\np = {fmt_p(s.p)}, q = {fmt_p(s.q)}",
                     color=sb.GREEN if sig else INK, fontweight="bold" if sig else "normal")
        tidy(ax)
    fig.tight_layout()
    save(fig, out, "alpha")


def pcoa_fig(pc, stats, key, names, levels, col, out, name, stat_cols):
    items = [k for k in names if k in set(pc[key])]
    boxed = "permanova_q" in stats.columns   # the taxa beta table has q; draw the shared stats box
    fig, axes = plt.subplots(1, len(items), figsize=(3.1 * len(items), 3.2 if not boxed else 3.9))
    for ax, k in zip(np.atleast_1d(axes), items):
        d = pc[pc[key] == k]
        for lv in levels:
            g = d[d.Group == lv]
            ax.scatter(g.PC1, g.PC2, s=36, color=col[lv], edgecolor="white", lw=0.6, label=lv, zorder=3)
            ellipse(ax, g.PC1, g.PC2, col[lv])
        s = stats.loc[k]
        if boxed:
            ax.set_title(names[k])
            sb.box(ax, [[(f"PERMANOVA F={s.permanova_F:<5.2f} R²={s.permanova_R2 * 100:>3.0f}%  ", None)]
                        + sb.pq(s.permanova_p, s.permanova_q, "permanova"),
                        [(f"PERMDISP  {'':<17}", None)] + sb.pq(s.permdisp_p, s.permdisp_q, "permdisp")],
                   y=-0.14, fontsize=6.2)
        else:
            ax.set_title(f"{names[k]}\nPERMANOVA R² = {s[stat_cols[0]]:.2f}, p = {fmt_p(s[stat_cols[1]])}")
        ax.set_xlabel(f"PC1 ({d.PC1_pct.iloc[0]:.0f}%)")
        ax.set_ylabel(f"PC2 ({d.PC2_pct.iloc[0]:.0f}%)")
        ax.set_xticks([]); ax.set_yticks([])
        ax.spines[["top", "right"]].set_visible(False)
    np.atleast_1d(axes)[-1].legend(frameon=False, loc="upper left", bbox_to_anchor=(1, 1))
    if boxed:
        fig.suptitle("Tests on the full distance matrix (q across the four metrics). " + sb.KEY, fontsize=7.5, color=MUTED)
    fig.tight_layout()
    save(fig, out, name)


def r2_fig(stats, out):
    """PERMANOVA R² per metric for this comparison; a bar is filled when q < 0.05."""
    items = [k for k in BETA_NAMES if k in stats.index][::-1]
    fig, ax = plt.subplots(figsize=(5.6, 0.5 * len(items) + 1.0))
    top = max(stats.loc[items, "permanova_R2"]) * 100
    for y, k in enumerate(items):
        r = stats.loc[k]
        filled = r.permanova_q < 0.05
        ax.barh(y, r.permanova_R2 * 100, height=0.6, color=sb.GREEN if filled else "white", edgecolor=sb.GREEN, lw=1.2)
        ax.text(r.permanova_R2 * 100 + top * 0.02, y, f"{r.permanova_R2 * 100:.0f}%  q={sb.fmt(r.permanova_q)}",
                va="center", fontsize=8, color=INK)
    ax.set_yticks(range(len(items)), [BETA_NAMES[k] for k in items])
    ax.set_xlim(0, top * 1.6)
    ax.set_xlabel("share of variation in distances (PERMANOVA R², %); filled: q < 0.05")
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    fig.tight_layout()
    save(fig, out, "beta_permanova_r2")


def volcano(ax, rows, title):
    r = rows[rows.p.notna()]
    hit = r.call
    raw = (r.p < 0.05) & ~hit
    ax.scatter(r.coef[~raw & ~hit], -np.log10(r.p[~raw & ~hit]), s=9, color="#b9b9b2", lw=0)
    ax.scatter(r.coef[raw], -np.log10(r.p[raw]), s=12, color="#d99a2b", lw=0, label="raw p < 0.05")
    ax.scatter(r.coef[hit], -np.log10(r.p[hit]), s=18, color="#2f5fb3", lw=0, label="q < 0.05")
    ax.axhline(-np.log10(0.05), color=MUTED, ls=":", lw=0.8)
    ax.axvline(0, color=GRID, lw=0.8)
    ax.set_title(f"{title}\n{len(r)} fitted, {int(hit.sum())} with q < 0.05")
    ax.set_ylabel("−log10 p")
    ax.spines[["top", "right"]].set_visible(False)


def taxa_figs(t, levels, out):
    rows = pd.read_csv(os.path.join(t, "maaslin3_taxa_rows.tsv"), sep="\t", quoting=3)
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.3))
    for ax, model in zip(axes, ["abundance", "prevalence"]):
        volcano(ax, rows[rows.model == model], f"{model.capitalize()} model")
        ax.set_xlabel(f"{levels[0]} vs {levels[1]}: " + ("log2 change in share" if model == "abundance" else "log odds of presence") + f" (+ = higher in {levels[1]})")
    axes[1].legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1, 1))
    fig.tight_layout()
    save(fig, out, "taxa_volcano")
    a = rows[(rows.model == "abundance") & rows.p.notna()].sort_values("p").head(15).iloc[::-1]
    fig, ax = plt.subplots(figsize=(6.4, 0.32 * len(a) + 1.1))
    forest(ax, a, [taxon_label(x) for x in a.taxon])
    ax.set_xlabel(f"{levels[0]} vs {levels[1]}: log2 change in share of reads, + = higher in {levels[1]} (95% CI)")
    ax.set_title("Smallest p, abundance model (filled: q < 0.05)", loc="left")
    save(fig, out, "taxa_top")


def forest(ax, d, labels):
    y = np.arange(len(d))
    up = d.coef.values > 0
    c = np.where(up, "#c8553d", "#3b6fb6")
    ax.errorbar(d.coef, y, xerr=1.96 * d.stderr, fmt="none", ecolor=c, elinewidth=1.1, capsize=0)
    filled = d.call.values.astype(bool)
    ax.scatter(d.coef[filled], y[filled], s=34, color=c[filled], zorder=3)
    ax.scatter(d.coef[~filled], y[~filled], s=34, facecolor="white", edgecolor=c[~filled], lw=1.2, zorder=3)
    for yi, (p, q) in enumerate(zip(d.p, d.q)):
        ax.annotate(f"p {fmt_p(p)}, q {fmt_p(q)}", (1.01, yi), xycoords=("axes fraction", "data"), va="center",
                    fontsize=7.5, color=MUTED)
    ax.axvline(0, color=MUTED, lw=0.8)
    ax.set_yticks(y, labels)
    ax.set_ylim(-0.7, len(d) - 0.3)
    ax.spines[["top", "right"]].set_visible(False)


def picrust_figs(t, levels, col, out):
    pc = pd.read_csv(os.path.join(t, "picrust2_pcoa.tsv"), sep="\t")
    st = pd.read_csv(os.path.join(t, "picrust2_beta.tsv"), sep="\t").set_index("database")
    pcoa_fig(pc, st, "database", DB_NAMES, levels, col, out, "picrust2_pcoa", ("permanova_R2", "permanova_p"))
    rows = {db: pd.read_csv(os.path.join(t, f"maaslin3_picrust2_{db}_rows.tsv"), sep="\t", quoting=3) for db in DBS}
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.3))
    for ax, db in zip(axes, DBS):
        volcano(ax, rows[db][rows[db].model == "abundance"], DB_NAMES[db])
        ax.set_xlabel(f"{levels[0]} vs {levels[1]}: log2 change in share (+ = higher in {levels[1]})")
    axes[-1].legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1, 1))
    fig.tight_layout()
    save(fig, out, "picrust2_volcano")
    for m, (feats, heading, _) in SETS.items():
        recs = []
        for db, fid, role, lab in feats:
            r = rows[db]
            r = r[(r.model == "abundance") & r.taxon.str.startswith(fid + ":")]
            rec = {"database": db, "feature": fid, "role": role, "label": lab}
            if len(r):
                x = r.iloc[0]
                rec.update(coef=x.coef, stderr=x.stderr, p=x.p, q=x.q, call=bool(x.call),
                           **{c: x[c] for c in r.columns if c.startswith("carriers_")}, note=x.error if pd.isna(x.p) else "")
            else:
                rec.update(coef=np.nan, stderr=np.nan, p=np.nan, q=np.nan, call=False, note="not predicted in these samples")
            recs.append(rec)
        tab = pd.DataFrame(recs)
        tab.to_csv(os.path.join(t, f"PICRUSt2_{m}_results.tsv"), sep="\t", index=False)
        d = tab[tab.p.notna()].iloc[::-1]
        if d.empty:
            continue
        fig, ax = plt.subplots(figsize=(7.2, 0.3 * len(d) + 1.2))
        forest(ax, d, [f"{lab} [{db}]" for lab, db in zip(d.label, d.database)])
        ax.set_xlabel(f"{levels[0]} vs {levels[1]}: log2 change in share, + = higher in {levels[1]} (95% CI)")
        ax.set_title(f"{heading}: curated features, abundance model (filled: q < 0.05)", loc="left")
        save(fig, out, f"picrust2_{m}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--levels", required=True)
    a = ap.parse_args()
    levels = a.levels.split(",")
    col = colours()
    t, out = os.path.join(a.dir, "tables"), os.path.join(a.dir, "figures")
    alpha_fig(t, levels, col, out)
    pc = pd.read_csv(os.path.join(t, "pcoa.tsv"), sep="\t")
    st = pd.read_csv(os.path.join(t, "beta.tsv"), sep="\t").set_index("metric")
    pcoa_fig(pc, st, "metric", BETA_NAMES, levels, col, out, "beta_pcoa", ("permanova_R2", "permanova_p"))
    r2_fig(st, out)
    taxa_figs(t, levels, out)
    picrust_figs(t, levels, col, out)


if __name__ == "__main__":
    main()
