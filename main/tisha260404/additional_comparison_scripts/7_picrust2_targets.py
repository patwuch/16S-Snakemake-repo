#!/usr/bin/env python3
"""Short-chain fatty acid and formate panels for the tumour-volume report's PICRUSt2 section.

Adapted from tisha251224/additional_comparison_scripts/plot_picrust2_targets.py: the same
curated lists (picrust2_scfa_lists.py) and the same cell code, with two columns instead of
twelve, the terms of the model ~ Treatment + log10_volume + log10_reads + (1|Cage):
  tumour volume  change in log2 share of the predicted total per SD of log10 volume
  RS+IR vs RS    change in log2 share, irradiated against unirradiated (volume held fixed)
from 1_maaslin3.R's abundance rows (tables/picrust2/<level>/MaAsLin3_tumour_picrust2_rows.tsv).
A filled dot marks a robust call (q < 0.05 in every leave-one-mouse-out refit), a ring a call
that is not robust, a small dot raw p < 0.05 without a call, a grey cell a feature not tested.
Each database block opens with the term's typical (median) shift.

Writes figures/picrust2_<metabolite>.{png,svg} and tables/PICRUSt2_<metabolite>_results.tsv.

When step 6's per-arm fits exist (MaAsLin3_tumour_picrust2_slope_<arm>_rows.tsv, the model
~ Treatment * log10_volume with each arm as reference), also writes a check view,
figures/picrust2_<metabolite>_by_arm.{png,svg} and tables/PICRUSt2_<metabolite>_by_arm_results.tsv:
the volume slope within each arm, their difference (the interaction), and the treatment column
again. Both views of a metabolite share one colour scale.

Inside the qiime2 container:
    python3 7_picrust2_targets.py --tables DIR --figures DIR
"""
import argparse
import html
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import TwoSlopeNorm  # noqa: E402

from picrust2_scfa_lists import SETS  # noqa: E402
from tumour_style import ARMS  # noqa: E402


def slope_tag(arm):
    return "picrust2_slope_" + arm.replace("+", "")


# (fit tag, term, column label)
COLS = [("picrust2", "log10_volume", "Tumour volume (per SD)"),
        ("picrust2", f"Treatment{ARMS[1]}", f"{ARMS[1]} vs {ARMS[0]}")]
ARM_COLS = [(slope_tag(ARMS[0]), "log10_volume", f"Volume in {ARMS[0]} (per SD)"),
            (slope_tag(ARMS[1]), "log10_volume", f"Volume in {ARMS[1]} (per SD)"),
            (slope_tag(ARMS[0]), f"Treatment{ARMS[1]}:log10_volume", f"Slope difference ({ARMS[1]} − {ARMS[0]})"),
            ("picrust2", f"Treatment{ARMS[1]}", f"{ARMS[1]} vs {ARMS[0]}")]
DBS = ["MetaCyc", "EC", "KO"]
DBNAME = {"MetaCyc": "MetaCyc pathways", "EC": "Enzymes (EC)", "KO": "KEGG orthologs (KO)"}
INK, MUTED, NA = "#14181d", "#6b7280", "#e5e5e2"


def rows_path(tables, lv, tag):
    return os.path.join(tables, "picrust2", lv, f"MaAsLin3_tumour_{tag}_rows.tsv")


def load(tables, tags):
    out = {}
    for tag in tags:
        for lv in DBS:
            d = pd.read_csv(rows_path(tables, lv, tag), sep="\t", keep_default_na=False, na_values=["NA"], quoting=3)
            d = d[d.model == "abundance"].copy()
            d["id"] = d.taxon.str.split(": ", n=1).str[0]
            d["description"] = d.taxon.str.split(": ", n=1).str[1]
            out[(tag, lv)] = d
    return out


def table(res, cols, feats):
    """One row per curated feature and column, plus each column's typical (median) shift."""
    med = {(lv, c): (lambda d: d[(d.term == c[1]) & d.p.notna()].coef.median())(res[(c[0], lv)])
           for lv in DBS for c in cols}
    rows, recs = [], []
    for lv in DBS:
        fl = [f for f in feats if f[0] == lv]
        if not fl:
            continue
        rows.append(("median", lv, f"{DBNAME[lv]}: typical shift"))
        role = None
        for _db, fid, rl, lab in fl:
            if rl != role:
                rows.append(("role", lv, rl))
                role = rl
            rows.append(("feat", lv, (fid, lab)))
            for c in cols:
                d = res[(c[0], lv)]
                x = d[(d.term == c[1]) & (d.id == fid)]
                x = x.iloc[0] if len(x) else None
                tested = x is not None and pd.notna(x.p)
                recs.append(dict(database=lv, feature=fid, role=rl, label=lab,
                                 description=html.unescape(str(x.description)) if x is not None else "",
                                 term=c[2], coef=x.coef if tested else np.nan, p=x.p if tested else np.nan,
                                 q=x.q if tested else np.nan, call=bool(tested and x.call),
                                 robust=bool(tested and x.robust),
                                 loo_holds_in=x.loo_holds_in if tested else np.nan,
                                 typical_shift=med[(lv, c)]))
    return rows, pd.DataFrame(recs), med


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tables", required=True)
    ap.add_argument("--figures", required=True)
    a = ap.parse_args()
    by_arm = all(os.path.exists(rows_path(a.tables, lv, slope_tag(arm))) for lv in DBS for arm in ARMS)
    views = [("", COLS)] + ([("_by_arm", ARM_COLS)] if by_arm else [])
    res = load(a.tables, sorted({c[0] for _, cols in views for c in cols}))
    for comp, (feats, heading, _role) in SETS.items():
        built = []
        for suffix, cols in views:
            rows, tab, med = table(res, cols, feats)
            tab.insert(0, "compound", comp)
            tab.to_csv(os.path.join(a.tables, f"PICRUSt2_{comp}{suffix}_results.tsv"), sep="\t", index=False)
            built.append((suffix, cols, rows, tab, med))
        vals = pd.concat([b[3].coef for b in built]).dropna().abs()
        lim = max(1.0, float(np.ceil(np.nanpercentile(vals, 97) if len(vals) else 1)))
        for suffix, cols, rows, tab, med in built:
            draw(comp, heading, suffix, cols, rows, tab, med, lim, a.figures)


def draw(comp, heading, suffix, cols, rows, tab, med, lim, figures):
    norm = TwoSlopeNorm(vmin=-lim, vcenter=0, vmax=lim)
    cmap = plt.get_cmap("RdBu_r")
    nr, nc = len(rows), len(cols)
    fig_h = 1.8 + 0.24 * nr
    fig_w = 8.2 + 0.55 * (nc - 2)  # each column keeps the two-column figure's width
    ax_w = 0.08 * nc * 8.2 / fig_w
    key_x = 0.52 + ax_w + 0.04  # colour bar and dot key, right of the cells
    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([0.52, 0.9 / fig_h, ax_w, 1 - 2.6 / fig_h])
    for i, (kind, lv, lab) in enumerate(rows):
        y = nr - 1 - i
        if kind == "role":
            ax.text(-0.6, y, lab, ha="right", va="center", fontsize=7.5, color=MUTED, style="italic")
            continue
        for j, c in enumerate(cols):
            if kind == "median":
                v = med[(lv, c)]
                ax.add_patch(plt.Rectangle((j - 0.5, y - 0.5), 1, 1, color=cmap(norm(np.clip(v, -lim, lim))), lw=0))
                ax.text(j, y, f"{v:+.2f}", ha="center", va="center", fontsize=6.5,
                        color="white" if abs(v) > 0.6 * lim else INK)
                continue
            r = tab[(tab.database == lv) & (tab.feature == lab[0]) & (tab.term == c[2])].iloc[0]
            if np.isnan(r.coef):
                ax.add_patch(plt.Rectangle((j - 0.5, y - 0.5), 1, 1, color=NA, lw=0))
                continue
            fill = cmap(norm(np.clip(r.coef, -lim, lim)))
            ax.add_patch(plt.Rectangle((j - 0.5, y - 0.5), 1, 1, color=fill, lw=0))
            mk = "white" if 0.2126 * fill[0] + 0.7152 * fill[1] + 0.0722 * fill[2] < 0.45 else INK
            if r.robust:
                ax.scatter(j, y, s=30, facecolor=mk, edgecolor="none", zorder=3)
            elif r.call:
                ax.scatter(j, y, s=30, facecolor="none", edgecolor=mk, linewidth=1.1, zorder=3)
            elif r.p < 0.05:
                ax.scatter(j, y, s=7, facecolor=mk, edgecolor="none", zorder=3)
        if kind == "median":
            ax.axhline(y + 0.5, color=INK, lw=0.8)
            ax.text(-0.6, y, lab, ha="right", va="center", fontsize=8, color=INK, weight="bold")
        else:
            ax.text(-0.6, y, lab[1], ha="right", va="center", fontsize=7.5, color=INK)
    ax.set_xlim(-0.5, nc - 0.5)
    ax.set_ylim(-0.5, nr - 0.5)
    ax.set_xticks(range(nc), [c[2] for c in cols], rotation=55, ha="left", fontsize=7.5)
    ax.xaxis.tick_top()
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    cax = fig.add_axes([key_x, 0.9 / fig_h + 0.5 * (1 - 2.6 / fig_h), 0.2 * 8.2 / fig_w, 0.12 / fig_h])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    cb.set_label("change in log2 share of the\npredicted total (higher → red)", fontsize=7.5, color=MUTED)
    cb.ax.tick_params(labelsize=7)
    fig.text(key_x, 0.9 / fig_h + 0.5 * (1 - 2.6 / fig_h) - 0.9 / fig_h,
             "●  robust call\n○  call, not robust\n·  raw p < 0.05\ngrey: not tested",
             fontsize=7.5, color=MUTED, va="top")
    fig.suptitle(f"{heading}-related predicted features", x=0.01, ha="left", fontsize=11, color=INK)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(figures, f"picrust2_{comp}{suffix}.{ext}"), dpi=200, bbox_inches="tight",
                    facecolor="white")
    plt.close(fig)
    print(f"  {comp}{suffix}: {tab.feature.nunique()} features; robust calls {int(tab.robust.sum())}, "
          f"calls {int(tab.call.sum())}, raw p < 0.05 {int((tab.p < 0.05).sum())}, "
          f"tested cells {int(tab.coef.notna().sum())} of {len(tab)}")


if __name__ == "__main__":
    main()
