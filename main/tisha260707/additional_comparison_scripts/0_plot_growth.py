#!/usr/bin/env python3
"""Tumour growth of the 16 sequenced mice, from comparison-tumour/tumour_growth.tsv (0_tumour_growth.py).

  figures/tumour_growth.{png,svg}  left: each mouse's volume from day 6 to day 30 (log axis),
                                   stool sampling (day 20) marked; right: day 20 against day 30
                                   volume, with Spearman's rho
  tables/tumour_growth_check.tsv   per mouse: day 20 and day 30 volume and their ranks

Inside the qiime2 container, with run_tumour/env.sh's settings:
    python3 0_plot_growth.py --growth FILE --out DIR
"""
import argparse
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.ticker import FixedLocator, NullLocator  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

sys.path.insert(0, os.path.join(os.environ.get("TUMOUR_STUDY_DIR", ""), "..", "tisha260404",
                                "additional_comparison_scripts"))
from tumour_style import ARM, INK, MUTED, REPORT_DIR, save  # noqa: E402

STOOL_DAY, FINAL_DAY = 20, 30


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--growth", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    g = pd.read_csv(a.growth, sep="\t")
    g = g[g.sequenced & g.volume_mm3.notna() & (g.volume_mm3 > 0)]

    fig, (ax, bx) = plt.subplots(1, 2, figsize=(9.6, 3.8), gridspec_kw={"width_ratios": [1.5, 1]})
    for arm, st in ARM.items():
        for _, m in g[g.arm == arm].groupby("mouse"):
            ax.plot(m.day, m.volume_mm3, color=st["color"], lw=1.1, alpha=0.8, marker=st["marker"], ms=3)
        ax.plot([], [], color=st["color"], marker=st["marker"], label=arm)
    ax.axvline(STOOL_DAY, color=MUTED, lw=0.8, ls="--")
    ax.text(STOOL_DAY + 0.3, 0.98, "stool sampled", transform=ax.get_xaxis_transform(), fontsize=7.5,
            color=MUTED, va="top")
    ax.set_yscale("log")
    ticks = [5, 10, 25, 50, 100, 200, 400]
    ax.yaxis.set_major_locator(FixedLocator(ticks))
    ax.yaxis.set_minor_locator(NullLocator())
    ax.set_yticklabels([str(t) for t in ticks])
    ax.set_xlabel("days after tumour injection", fontsize=8.5, color=MUTED)
    ax.set_ylabel("tumour volume (mm³, log)", fontsize=8.5, color=MUTED)
    ax.set_title("Growth of each mouse's tumour", fontsize=10.5, color=INK, loc="left")
    ax.legend(frameon=False, fontsize=8.5, loc="lower right")

    w = g[g.day.isin([STOOL_DAY, FINAL_DAY])].pivot(index="mouse", columns="day", values="volume_mm3")
    w = w.join(g.drop_duplicates("mouse").set_index("mouse")[["arm", "cage"]])
    rho, p = spearmanr(w[STOOL_DAY], w[FINAL_DAY])
    for arm, st in ARM.items():
        s = w[w.arm == arm]
        bx.scatter(s[STOOL_DAY], s[FINAL_DAY], s=46, marker=st["marker"], color=st["color"],
                   edgecolors="white", linewidths=0.6, zorder=3)
    for mouse, r in w.iterrows():
        bx.annotate(r.cage, (r[STOOL_DAY], r[FINAL_DAY]), xytext=(4, 2), textcoords="offset points",
                    fontsize=6.5, color=MUTED)
    bx.text(0.02, 0.97, f"Spearman ρ = {rho:.2f} (p = {p:.2g})", transform=bx.transAxes, ha="left", va="top",
            fontsize=8, color=MUTED)
    bx.set_xlabel(f"day {STOOL_DAY} volume (mm³)", fontsize=8.5, color=MUTED)
    bx.set_ylabel(f"day {FINAL_DAY} volume (mm³)", fontsize=8.5, color=MUTED)
    bx.set_title("Rank at sampling and at the end", fontsize=10.5, color=INK, loc="left")
    for x in (ax, bx):
        x.tick_params(labelsize=8, colors=MUTED)
        for s in ("top", "right"):
            x.spines[s].set_visible(False)
    fig.tight_layout()
    save(fig, a.out, "tumour_growth")

    w = w.rename(columns={STOOL_DAY: "volume_day20", FINAL_DAY: "volume_day30"})
    w["rank_day20"] = w.volume_day20.rank().astype(int)
    w["rank_day30"] = w.volume_day30.rank().astype(int)
    os.makedirs(os.path.join(REPORT_DIR, "tables"), exist_ok=True)
    w.sort_values("volume_day30").to_csv(os.path.join(REPORT_DIR, "tables", "tumour_growth_check.tsv"), sep="\t")
    print(f"  day 20 against day 30 volume: Spearman rho = {rho:.3f}, p = {p:.2g}, n = {len(w)}")


if __name__ == "__main__":
    main()
