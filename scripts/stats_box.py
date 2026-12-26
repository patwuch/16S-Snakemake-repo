"""Shared PERMANOVA/PERMDISP stats box for the PCoA figures of the project reports
(user, 2026-11-25). Each PCoA panel carries a monospace box of its tests under it.

Colour always means significant (q < 0.05), and the hue says which kind:
  bold green   PERMANOVA q < 0.05: the groups differ in location
  bold orange  PERMDISP q < 0.05: the groups differ in spread, a caution for PERMANOVA
Everything else is plain. p and q of a row share its colour; the call rests on q.

    import stats_box as sb
    lines = [[("PERMANOVA  Treatment  F=2.23 R²=16%  ", None)] + sb.pq(p, q, "permanova"), ...]
    sb.box(ax, lines)
    fig.suptitle("..." + "\\n" + sb.KEY)

Matplotlib only; imported by scripts running in the qiime2 container.
"""
from matplotlib.offsetbox import AnchoredOffsetbox, HPacker, TextArea, VPacker

ALPHA = 0.05
GREEN = "#1b7a3a"
ORANGE = "#c25a00"
STYLE = {None: dict(color="black", weight="normal"),
         "permanova": dict(color=GREEN, weight="bold"),
         "permdisp": dict(color=ORANGE, weight="bold"),
         "sig": dict(color=GREEN, weight="bold")}   # any other test (e.g. alpha diversity): q < 0.05
KEY = "bold green: PERMANOVA q < 0.05 (location differs) · bold orange: PERMDISP q < 0.05 (spread differs)"


def fmt(v):
    """A p- or q-value to two significant figures, trailing zero kept."""
    if v != v:
        return "—"
    if v < 0.001:
        return f"{v:.1e}"
    return f"{v:#.2g}".rstrip(".")


def pq(p, q, kind):
    """p and q as box segments, coloured by `kind` ("permanova" or "permdisp") when q < 0.05."""
    st = kind if (q == q and q < ALPHA) else None
    return [(f"p={fmt(p):<8}", st), (f"q={fmt(q)}", st)]


def box(ax, lines, y=-0.13, loc="upper center", x=0.5, fontsize=8):
    """Monospace box anchored to `ax` (by default under it); each line is a list of
    (text, style) segments, style a STYLE key."""
    rows = [HPacker(children=[TextArea(t, textprops=dict(family="monospace", fontsize=fontsize, **STYLE[s]))
                              for t, s in segs], pad=0, sep=0) for segs in lines]
    b = AnchoredOffsetbox(loc=loc, child=VPacker(children=rows, pad=0, sep=2, align="left"),
                          bbox_to_anchor=(x, y), bbox_transform=ax.transAxes, frameon=True, pad=0.4, borderpad=0)
    b.patch.set(boxstyle="round,pad=0.3", fc="white", ec="0.7")
    ax.add_artist(b)
    return b
