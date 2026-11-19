"""Colours, markers, taxon labels and study settings shared by the tumour-report scripts.

Each study's run_tumour/env.sh exports the settings read here:
  TUMOUR_STUDY_DIR     the study folder (main/<study>)
  TUMOUR_ARMS          the treatment arms, reference first, comma-separated
  TUMOUR_VOLUME_LABEL  the volume the model uses, as axis labels name it ("Day 25 tumour volume")
"""
import os


def setting(name):
    value = os.environ.get(name)
    if not value:
        raise SystemExit(f"{name} is not set: run this through the study's run_tumour/env.sh")
    return value


STUDY_DIR = setting("TUMOUR_STUDY_DIR")
REPORT_DIR = os.path.join(STUDY_DIR, "comparison-tumour")
ARMS = setting("TUMOUR_ARMS").split(",")
VOLUME_LABEL = setting("TUMOUR_VOLUME_LABEL")
STYLE = {"RS": {"color": "#f08a4b", "marker": "o"},
         "RS+IR": {"color": "#9c4a1a", "marker": "^"},
         "RS+BP+IR": {"color": "#2f5fb3", "marker": "s"}}
ARM = {a: STYLE[a] for a in ARMS}
INK, MUTED = "#2b2b28", "#6b6b66"
VOLUME_CMAP = "viridis"


def save(fig, out_dir, name):
    os.makedirs(out_dir, exist_ok=True)
    for ext in ("png", "svg"):
        fig.savefig(os.path.join(out_dir, f"{name}.{ext}"), dpi=200, bbox_inches="tight", facecolor="white")
    print(f"  wrote {name}")
    import matplotlib.pyplot as plt
    plt.close(fig)


def ranks(taxon):
    return [p.strip() for p in taxon.split(";") if p.strip() and not p.strip().endswith("__")]


def genus_or_above(taxon):
    return not ranks(taxon)[-1].startswith("s__")


def label(taxon):
    """Deepest rank assigned; a placeholder is named by the rank it really reached."""
    r = ranks(taxon)
    name = r[-1][3:]
    if r[-1].startswith("s__"):
        return name
    rank = {"g": "genus", "f": "family", "o": "order", "c": "class", "p": "phylum"}.get(r[-1][0], "higher rank")
    if taxon.rstrip().endswith("s__"):
        return f"{name} (no species call)" if rank == "genus" else f"{name} ({rank} only, no species call)"
    return f"{name} (classifier stopped at {rank})"


VOL_TICKS = [75, 100, 150, 200, 300, 400]


def dispersion_figure(values, fits, panels, out_dir, name):
    """Residual distance (from the location model) against tumour volume, one panel per
    distance. values: sampleid, panel key, Treatment, Cage, TumourVolume, distance;
    fits: {key: (coef per SD, p)}; panels: {key: title}."""
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, NullLocator
    fig, axes = plt.subplots(1, len(panels), figsize=(3.6 * len(panels), 3.4), squeeze=False)
    for ax, (key, title) in zip(axes[0], panels.items()):
        d = values[values.key == key]
        for arm, st in ARM.items():
            a = d[d.Treatment == arm]
            ax.scatter(a.TumourVolume, a.distance, s=46, marker=st["marker"], color=st["color"],
                       edgecolors="white", linewidths=0.6, label=arm, zorder=3)
        for _, r in d.iterrows():
            ax.annotate(r.Cage, (r.TumourVolume, r.distance), xytext=(4, 2), textcoords="offset points",
                        fontsize=6.5, color=MUTED)
        coef, p = fits[key]
        ax.text(0.02, 0.97, f"{coef:+.3g} per SD of log10 volume\np = {p:.2g} (cage random effect)",
                transform=ax.transAxes, ha="left", va="top", fontsize=8, color=MUTED)
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(FixedLocator(VOL_TICKS))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xticklabels([str(t) for t in VOL_TICKS])
        ax.set_ylim(0, d.distance.max() * 1.25)
        ax.set_title(title, fontsize=10.5, color=INK, loc="left")
        ax.set_xlabel(f"{VOLUME_LABEL} (mm³, log)", fontsize=8.5, color=MUTED)
        ax.tick_params(labelsize=8, colors=MUTED)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[0][0].set_ylabel("distance from fitted position", fontsize=8.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    h, lab = axes[0][0].get_legend_handles_labels()
    fig.legend(h, lab, frameon=False, fontsize=8.5, loc="lower center", ncol=len(lab))
    save(fig, out_dir, name)
