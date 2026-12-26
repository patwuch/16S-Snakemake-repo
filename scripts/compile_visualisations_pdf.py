import os
# Send this job's stdout/stderr, subprocesses included, to its Snakemake log.
_log = os.open(snakemake.log[0], os.O_WRONLY | os.O_CREAT | os.O_TRUNC)
os.dup2(_log, 1)
os.dup2(_log, 2)

import csv
import io
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.font_manager import FontProperties
from matplotlib.textpath import TextToPath
from PIL import Image
import cairosvg
import pypdf

# ── Snakemake inputs / params ─────────────────────────────────────
plot_inputs    = [Path(p) for p in snakemake.input.plots]
metadata_path  = Path(snakemake.input.metadata)
run_info_path  = Path(snakemake.input.run_info)
permanova_paths = [Path(p) for p in snakemake.input.permanova]
rarefy_base    = Path(snakemake.input.rarefy_base)
rarefy_dbs     = [Path(p) for p in snakemake.input.rarefy_dbs]
reference_dbs  = list(snakemake.params.reference_dbs)
phylogenetic_reference_dbs = list(snakemake.params.phylogenetic_reference_dbs)
trunc_len_csv  = snakemake.params.get("trunc_len_csv")   # None for TGS
group_orders   = dict(snakemake.params.group_orders)     # factor -> configured level order
out_pdf        = Path(str(snakemake.output.pdf))

A4_W, A4_H = 11.69, 8.27   # landscape A4, inches

HEADER_BG   = "#2c3e50"
HEADER_FG   = "white"
ALT_ROW     = "#f5f6fa"
ACCENT      = "#2980b9"
VALUE_COLOR = "#16a085"

# ── Core helpers ──────────────────────────────────────────────────

def add_figure(writer: pypdf.PdfWriter, fig: plt.Figure, tight: bool = True) -> None:
    """Convert a matplotlib figure to a PDF page and append it.

    tight=False keeps the full A4 page, for pages laid out in inches."""
    buf = io.BytesIO()
    fig.savefig(buf, format="pdf", bbox_inches="tight" if tight else None)
    plt.close(fig)
    buf.seek(0)
    for page in pypdf.PdfReader(buf).pages:
        writer.add_page(page)


def add_pdf_file(writer: pypdf.PdfWriter, path: Path) -> None:
    try:
        for page in pypdf.PdfReader(str(path)).pages:
            writer.add_page(page)
    except Exception as exc:
        print(f"[WARN] Skipping PDF {path.name}: {exc}", file=sys.stderr)


# ── Page builders ─────────────────────────────────────────────────

def section_title_figure(title: str) -> plt.Figure:
    fig, ax = plt.subplots(figsize=(A4_W, A4_H))
    ax.text(0.5, 0.5, title, ha="center", va="center",
            fontsize=30, fontweight="bold", transform=ax.transAxes)
    ax.axis("off")
    return fig


# A4 landscape in PDF points (1 pt = 1/72 inch)
_A4_W_PT = 841.89
_A4_H_PT = 595.28
_MARGIN_PT = 25.0  # ~0.35 inch


def _add_svg_vector(writer: pypdf.PdfWriter, path: Path) -> None:
    """Convert SVG → PDF (true vector, no rasterisation) and add as an A4 page."""
    pdf_bytes = cairosvg.svg2pdf(url=str(path))
    reader = pypdf.PdfReader(io.BytesIO(pdf_bytes))
    page = reader.pages[0]

    svg_x0 = float(page.mediabox.left)
    svg_y0 = float(page.mediabox.bottom)
    svg_w  = float(page.mediabox.width)
    svg_h  = float(page.mediabox.height)

    if svg_w == 0 or svg_h == 0:
        return

    avail_w = _A4_W_PT - 2 * _MARGIN_PT
    avail_h = _A4_H_PT - 2 * _MARGIN_PT
    scale   = min(avail_w / svg_w, avail_h / svg_h)

    # Centre on the page; shift by origin in case mediabox doesn't start at (0,0)
    tx = _MARGIN_PT + (avail_w - svg_w * scale) / 2 - scale * svg_x0
    ty = _MARGIN_PT + (avail_h - svg_h * scale) / 2 - scale * svg_y0

    page.add_transformation((scale, 0, 0, scale, tx, ty))
    page.mediabox.lower_left  = (0, 0)
    page.mediabox.upper_right = (_A4_W_PT, _A4_H_PT)

    writer.add_page(page)


def image_figure(path: Path) -> plt.Figure:
    """Render a PNG image on an A4 landscape matplotlib figure (raster fallback)."""
    img = Image.open(str(path))
    fig = plt.figure(figsize=(A4_W, A4_H))
    ax = fig.add_axes([0.02, 0.06, 0.96, 0.90])
    ax.imshow(img)
    ax.axis("off")
    fig.text(0.5, 0.01, path.name, ha="center", va="bottom",
             fontsize=7, color="#666666")
    return fig


def _table_figure(df: pd.DataFrame, title: str, page_label: str = "",
                  rows_per_page: int = 22, col_widths=None) -> plt.Figure:
    """Render a DataFrame as a single A4 landscape figure with a styled table.

    Rows are sized for a full page and the table is anchored at the top, so a
    short last page keeps the same row height. col_widths (fractions of the
    table width) keep columns identical across the pages of one table."""
    n_rows, n_cols = df.shape

    fig = plt.figure(figsize=(A4_W, A4_H))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis("off")

    # Title — fixed position
    y = 0.96
    ax.text(0.5, y, title, ha="center", va="top",
            fontsize=13, fontweight="bold", transform=ax.transAxes, color=HEADER_BG)
    y -= 0.06
    # Always render the page-label slot (text only when non-empty) so that
    # table_top is identical on every page regardless of how full the page is.
    if page_label:
        ax.text(0.5, y, page_label, ha="center", va="top",
                fontsize=9, color="#7f8c8d", transform=ax.transAxes)
    y -= 0.04   # reserved unconditionally

    table_top = y - 0.01

    # Format cell values
    def fmt(v):
        if pd.isna(v):
            return "—"
        if isinstance(v, float):
            return f"{v:.4g}"
        return str(v)

    cell_vals = [[fmt(v) for v in row] for row in df.itertuples(index=False)]

    # The bbox fixes the table's size, so its height must come from the row
    # count: a full-height bbox stretches a short page's rows to fill it.
    row_h = (table_top - 0.02) / (rows_per_page + 1)  # +1 for header
    height = (n_rows + 1) * row_h
    tbl = ax.table(
        cellText=cell_vals,
        colLabels=df.columns.tolist(),
        cellLoc="left",
        colWidths=[w * 0.98 for w in col_widths] if col_widths else None,
        bbox=[0.01, table_top - height, 0.98, height],
    )
    tbl.auto_set_font_size(False)
    font_size = max(5, min(9, int(72 / n_cols)))
    tbl.set_fontsize(font_size)
    if not col_widths:
        tbl.auto_set_column_width(col=list(range(n_cols)))

    for j in range(n_cols):
        tbl[0, j].set_facecolor(HEADER_BG)
        tbl[0, j].set_text_props(color=HEADER_FG, fontweight="bold")

    for i in range(1, n_rows + 1):
        for j in range(n_cols):
            if i % 2 == 0:
                tbl[i, j].set_facecolor(ALT_ROW)

    return fig


def dataframe_figures(df: pd.DataFrame, title: str, rows_per_page: int = 22):
    """Yield one figure per page of a (possibly large) DataFrame."""
    # Column widths from the whole table (longest cell or header, in characters),
    # so every page of it has the same columns.
    chars = [max([len(str(c))] + [len(str(v)) for v in df[c]]) + 2 for c in df.columns]
    col_widths = [c / sum(chars) for c in chars]
    total = len(df)
    n_pages = max(1, -(-total // rows_per_page))
    for i in range(n_pages):
        chunk = df.iloc[i * rows_per_page : (i + 1) * rows_per_page]
        label = f"Page {i + 1} of {n_pages}" if n_pages > 1 else ""
        yield _table_figure(chunk, title, label, rows_per_page, col_widths)


def study_params_figure() -> plt.Figure:
    """Render sequencing platform, rarefaction depths and (NGS) DADA2 truncation lengths."""
    fig, ax = plt.subplots(figsize=(A4_W, A4_H))
    ax.axis("off")

    ax.text(0.5, 0.93, "Study Parameters", ha="center", va="top",
            fontsize=22, fontweight="bold", transform=ax.transAxes, color=HEADER_BG)
    ax.plot([0.05, 0.95], [0.875, 0.875],
            transform=ax.transAxes, color=HEADER_BG, linewidth=1.5)

    y = 0.82

    def section_hdr(text):
        nonlocal y
        ax.text(0.08, y, text, ha="left", va="top",
                fontsize=14, fontweight="bold", transform=ax.transAxes, color=ACCENT)
        y -= 0.045
        ax.plot([0.08, 0.92], [y, y],
                transform=ax.transAxes, color=ACCENT, linewidth=0.8)
        y -= 0.025

    def item(label, value):
        nonlocal y
        ax.text(0.12, y, "•", ha="left", va="top",
                fontsize=12, transform=ax.transAxes, color="#95a5a6")
        ax.text(0.16, y, label, ha="left", va="top",
                fontsize=12, transform=ax.transAxes)
        ax.text(0.72, y, str(value), ha="left", va="top",
                fontsize=12, fontweight="bold", transform=ax.transAxes,
                color=VALUE_COLOR, fontfamily="monospace")
        y -= 0.058

    # Sequencing
    section_hdr("Sequencing")
    with open(run_info_path) as fh:
        run_info = next(csv.DictReader(fh, delimiter="\t"))
    item("Platform", run_info["platform"])
    item("Region", {"full_length": "Full-length 16S",
                    "region_V3V4": "16S V3-V4"}.get(run_info["region"], run_info["region"]))

    # Rarefaction depths
    y -= 0.03
    section_hdr("Rarefaction Depths")
    with open(rarefy_base) as fh:
        depth = int(next(csv.DictReader(fh))["rarefaction_depth"])
    item("Non-phylogenetic  (Bray-Curtis / Jaccard)", f"{depth:,} reads")

    for db, path in zip(phylogenetic_reference_dbs, rarefy_dbs):
        with open(path) as fh:
            depth = int(next(csv.DictReader(fh))["rarefaction_depth"])
        item(f"{db}  (Faith PD / UniFrac)", f"{depth:,} reads")

    # Truncation lengths (NGS only)
    if trunc_len_csv and Path(trunc_len_csv).exists():
        y -= 0.03
        section_hdr("DADA2 Truncation Lengths")
        with open(trunc_len_csv) as fh:
            row = next(csv.DictReader(fh))
        item("Forward read (R1)", f"{row['trunc_len_f']} bp")
        item("Reverse read (R2)", f"{row['trunc_len_r']} bp")

    return fig


# ── PERMANOVA / PERMDISP pages ────────────────────────────────────
# tables/<db>_permanova_permdisp.tsv stays the complete long-format record;
# these pages are a reading view of it. Per database and factor: a q-value
# grid overview, then one compact table per distance metric with both tests
# side by side.
#
# Marking (same hues as scripts/stats_box.py): a test's p and q are bold in
# its own colour when q < 0.05 (green PERMANOVA, orange PERMDISP); p is
# underlined (grid: cell outlined) when p < 0.05 but q is not. A global test
# is one test per metric with no q, so its p is coloured on p alone.

ALPHA = 0.05
TEST_LABEL = {"permanova": "PERMANOVA", "betadisper": "PERMDISP"}
TEST_COLOR = {"PERMANOVA": "#1b7a3a", "PERMDISP": "#c25a00"}
TEST_FILL  = {"PERMANOVA": "#d7efdd", "PERMDISP": "#fbe3cf"}
NEUTRAL_FILL = "#f2f3f4"
STATS_KEY = ("bold green: PERMANOVA q < 0.05 (location differs) · "
             "bold orange: PERMDISP q < 0.05 (spread differs)")

# Substring → display name; "unweighted" must be tested before "weighted".
_METRIC_NAMES = [
    ("jaccard", "Jaccard"),
    ("bray-curtis", "Bray-Curtis"),
    ("unweighted-unifrac", "Unweighted UniFrac"),
    ("weighted-unifrac", "Weighted UniFrac"),
]


def _metric_name(distance: str) -> str:
    for key, name in _METRIC_NAMES:
        if key in distance:
            return name
    return distance.replace("-distance-matrix.qza", "")


def _metric_rank(name: str):
    names = [n for _, n in _METRIC_NAMES]
    return (names.index(name), name) if name in names else (len(names), name)


def _fmt_p(v) -> str:
    return "—" if pd.isna(v) else f"{v:.2g}"


def _fmt_f(v) -> str:
    return "—" if pd.isna(v) else f"{v:.2f}"


def _r2(F, n, g):
    """PERMANOVA R² (between-group share of total sum of squares) from pseudo-F."""
    if pd.isna(F) or pd.isna(n) or pd.isna(g) or n <= g:
        return float("nan")
    return F * (g - 1) / (F * (g - 1) + (n - g))


def _fmt_r2(v) -> str:
    return "—" if pd.isna(v) else f"{v:.0%}"


def _marks(test: str, p, q):
    """(style for the p and q cells, whether p alone passes)."""
    passed = q < ALPHA                      # NaN compares False
    style = {"color": TEST_COLOR[test], "fontweight": "bold"} if passed else {}
    return style, bool(p < ALPHA and not passed)


_T2P = TextToPath()


def _text_w(text: str, fontsize: float, fontweight="normal") -> float:
    """Width in inches from the font's own metrics. The Agg renderer measures
    small text a little narrow, which drifts across a long line in the PDF."""
    w, _, _ = _T2P.get_text_width_height_descent(
        text, FontProperties(size=fontsize, weight=fontweight), ismath=False)
    return w / 72


def _runs(fig, x, y, runs, fontsize, ha="left"):
    """Draw [(text, style)] side by side on one baseline at (x, y) inches from the
    page's bottom-left. A style may carry underline=True. Returns the width drawn."""
    tr = fig.dpi_scale_trans
    drawn = []
    for text, style in runs:
        style = dict(style)
        underline = style.pop("underline", False)
        t = fig.text(0, y, text, fontsize=fontsize, va="baseline", transform=tr,
                     **{"color": "black", **style})
        drawn.append((t, _text_w(text, fontsize, style.get("fontweight", "normal")),
                      underline))
    total = sum(w for _, w, _ in drawn)
    x0 = {"left": x, "center": x - total / 2, "right": x - total}[ha]
    for t, w, underline in drawn:
        t.set_x(x0)
        if underline:
            fig.add_artist(plt.Line2D([x0, x0 + w], [y - 0.035, y - 0.035],
                                      transform=tr, color=t.get_color(), lw=0.7))
        x0 += w
    return total


def _page_header(fig, title, notes):
    fig.text(A4_W / 2, A4_H - 0.32, title, ha="center", va="top", fontsize=14,
             fontweight="bold", color=HEADER_BG, transform=fig.dpi_scale_trans)
    for i, line in enumerate(notes):
        fig.text(A4_W / 2, A4_H - 0.68 - i * 0.17, line, ha="center", va="top",
                 fontsize=7.5, color="#555555", transform=fig.dpi_scale_trans)


class _Factor:
    """One factor's PERMANOVA/PERMDISP results for one database."""

    def __init__(self, df: pd.DataFrame, factor: str):
        self.factor = factor
        self.perms = int(df["perms"].dropna().iloc[0])
        self.metrics = sorted(df["metric"].unique(), key=_metric_rank)
        glob = df[df["scope"] == "global"]
        self.n = int(glob["n"].max())
        self.globals = {(r.metric, r.test): r for r in glob.itertuples()}

        pairwise = df[df["scope"] == "pairwise"]
        seen = sorted({g for pair in pairwise["pair"] for g in pair.split(" vs ")},
                      key=_natural_sort)
        configured = [g for g in group_orders.get(factor, []) if g in seen]
        self.groups = configured + [g for g in seen if g not in configured]
        rank = {g: i for i, g in enumerate(self.groups)}

        # pairs[metric][(reference, other)][test] -> row, reference first
        self.pairs = {m: {} for m in self.metrics}
        for r in pairwise.itertuples():
            a, b = r.pair.split(" vs ")
            if rank[a] > rank[b]:
                a, b = b, a
            self.pairs[r.metric].setdefault((a, b), {})[r.test] = r
        self.pair_order = sorted({k for m in self.pairs.values() for k in m},
                                 key=lambda ab: (rank[ab[0]], rank[ab[1]]))

    def global_runs(self, metric):
        """Text runs for the metric's global line, each p in its own test's colour."""
        runs = [(f"Global (n={self.n}, {len(self.groups) or '?'} groups):  ", {})]
        for test in ("PERMANOVA", "PERMDISP"):
            r = self.globals.get((metric, test))
            if r is None:
                continue
            if test == "PERMDISP":
                runs.append(("   ·   ", {}))
            stat = f"{test} F={_fmt_f(r.F)}"
            if test == "PERMANOVA":
                stat += f", R²={_fmt_r2(_r2(r.F, r.n, r.groups))}"
            runs.append((stat + ", p=", {}))
            hit = r.p < ALPHA
            runs.append((_fmt_p(r.p),
                         {"color": TEST_COLOR[test], "fontweight": "bold"} if hit else {}))
        return runs


def _natural_sort(value):
    import re
    return [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", str(value))]


def _grid_figures(f: _Factor, db: str):
    """Overview: per metric a group × group grid of q (lower PERMANOVA, upper PERMDISP)."""
    G = len(f.groups)
    if G < 2 or not f.pair_order:
        return
    per_page = 4 if G <= 8 else 2
    for start in range(0, len(f.metrics), per_page):
        metrics = f.metrics[start:start + per_page]
        fig = plt.figure(figsize=(A4_W, A4_H))
        _page_header(fig, f"Pairwise overview — {db} · {f.factor}", [
            "Lower triangle: PERMANOVA q (green fill: q < 0.05, location differs)   ·   "
            "Upper triangle: PERMDISP q (orange fill: q < 0.05, spread differs)",
            "Outlined cell: p < 0.05 but q ≥ 0.05   ·   q = Benjamini-Hochberg-adjusted p "
            "across the pairs of each metric and test   ·   global p-values are not adjusted",
        ])
        # Shape follows the metrics on this page: 1 → 1×1, 2 → 1×2, 3–4 → 2×2.
        ncols = 1 if len(metrics) == 1 else 2
        nrows = -(-len(metrics) // ncols)
        gs = fig.add_gridspec(nrows, ncols, left=0.14, right=0.92,
                              top=0.77 if nrows > 1 else 0.74, bottom=0.07 if nrows > 1 else 0.16,
                              wspace=0.45, hspace=0.6)
        for k, metric in enumerate(metrics):
            ax = fig.add_subplot(gs[k // ncols, k % ncols])
            ax.set_xlim(-0.5, G - 0.5)
            ax.set_ylim(G - 0.5, -0.5)
            ax.set_aspect("equal")
            # Cell text scaled to the drawn cell: six bold characters ("0.0088") must fit.
            ax.apply_aspect()
            # Cap cells at 0.5 in, so few groups don't make giant cells whose
            # rotated labels run into the next grid. Shrink toward the top centre.
            pos = ax.get_position()
            side = min(pos.width * A4_W, G * 0.5)
            w, h = side / A4_W, side / A4_H
            ax.set_position([pos.x0 + (pos.width - w) / 2, pos.y1 - h, w, h])
            cell_pt = side / G * 72
            fontsize = max(4.5, min(9.0, 0.22 * cell_pt))
            for i in range(G):
                for j in range(G):
                    if i == j:
                        continue
                    test = "PERMANOVA" if i > j else "PERMDISP"
                    a, b = sorted((f.groups[i], f.groups[j]), key=f.groups.index)
                    r = f.pairs[metric].get((a, b), {}).get(test)
                    p = r.p if r is not None else float("nan")
                    q = r.q if r is not None else float("nan")
                    style, p_only = _marks(test, p, q)
                    ax.add_patch(plt.Rectangle(
                        (j - 0.5, i - 0.5), 1, 1, lw=1.5,
                        facecolor=TEST_FILL[test] if style else NEUTRAL_FILL,
                        edgecolor="white"))
                    if p_only:
                        ax.add_patch(plt.Rectangle((j - 0.44, i - 0.44), 0.88, 0.88,
                                                   fill=False, lw=1.0, edgecolor="#333333"))
                    ax.text(j, i, _fmt_p(q), ha="center", va="center",
                            fontsize=fontsize, **{"color": "#444444", **style})
            ax.set_xticks(range(G))
            ax.set_xticklabels(f.groups, rotation=45, ha="right", fontsize=fontsize)
            ax.set_yticks(range(G))
            ax.set_yticklabels(f.groups, fontsize=fontsize)
            ax.tick_params(length=0)
            for spine in ax.spines.values():
                spine.set_visible(False)
            ax.set_title(metric, fontsize=10, fontweight="bold", color=HEADER_BG, pad=34)
            # Global line under the title, in figure inches
            fig.canvas.draw()
            bb = ax.get_window_extent()
            cx = (bb.x0 + bb.x1) / 2 / fig.dpi
            top = bb.y1 / fig.dpi + 0.06
            for test, dy in (("PERMANOVA", 0.15), ("PERMDISP", 0.0)):
                r = f.globals.get((metric, test))
                if r is None:
                    continue
                hit = r.p < ALPHA
                _runs(fig, cx, top + dy, [
                    (f"global {test} p=", {"color": "#555555"}),
                    (_fmt_p(r.p),
                     {"color": TEST_COLOR[test], "fontweight": "bold"} if hit
                     else {"color": "#555555"})], 7.5, ha="center")
        yield fig


# Table geometry, in inches. Numeric columns are right-aligned at their right edge.
_ROW = 0.225
_FONT = 7.5
_NUM_COLS = [  # (header, width, group)
    ("n", 0.30, None),
    ("F", 0.42, "PERMANOVA"), ("R²", 0.40, "PERMANOVA"),
    ("p", 0.52, "PERMANOVA"), ("q", 0.46, "PERMANOVA"),
    ("F", 0.46, "PERMDISP"), ("p", 0.52, "PERMDISP"), ("q", 0.46, "PERMDISP"),
]
_NUM_W = sum(w for _, w, _ in _NUM_COLS)
_MARGIN_X, _GAP_X = 0.45, 0.45
_CONTENT_TOP, _CONTENT_BOTTOM = A4_H - 1.05, 0.25
_TITLE_DROP = 0.20      # block top to metric-title baseline
_BAND = 1.8            # header band height, in rows


def _table_figures(f: _Factor, db: str):
    """One compact block per metric, flowed into one or two columns per page."""
    notes = [
        f"Grouping: {f.factor} · {f.perms} permutations · q = Benjamini-Hochberg-adjusted p "
        "across the pairs of each metric and test · R² = PERMANOVA effect size, from pseudo-F",
        STATS_KEY + " · underlined p: p < 0.05 but q ≥ 0.05 · global p-values are not adjusted",
    ]
    title = f"PERMANOVA & PERMDISP — {db} · {f.factor}"

    # Measure the widest pair label to choose one or two columns per page.
    labels = [f"{a} vs {b}" for a, b in f.pair_order] or [""]
    pair_w = max(_text_w(s, _FONT) for s in labels) + 0.25
    half = (A4_W - 2 * _MARGIN_X - _GAP_X) / 2
    two_cols = pair_w + _NUM_W <= half
    slot_w = half if two_cols else min(A4_W - 2 * _MARGIN_X, pair_w + _NUM_W)
    slot_xs = ([_MARGIN_X, _MARGIN_X + half + _GAP_X] if two_cols else [_MARGIN_X])
    pair_w = slot_w - _NUM_W
    capacity = (_CONTENT_TOP - _CONTENT_BOTTOM) / _ROW

    # Lay out blocks as (metric, pair rows, continued?) chunks in reading order.
    head_rows = _TITLE_DROP / _ROW + 1.3 + (0.45 + _BAND if f.pair_order else 0.3)
    gap_rows = 0.6
    chunks, used = [], 0.0
    slot = 0
    for metric in f.metrics:
        rows = [k for k in f.pair_order if k in f.pairs[metric]]
        continued = False
        while True:
            need = head_rows + len(rows)
            # Start a fresh column when the block fits one but not what is left
            # here, or when not even its header and two rows fit here.
            if used and (need > capacity - used and need <= capacity
                         or capacity - used < head_rows + min(len(rows), 2)):
                slot, used = slot + 1, 0.0
            fit = int(capacity - used - head_rows) if rows else 0
            take, rows = rows[:fit], rows[fit:]
            chunks.append((slot, used, metric, take, continued))
            used += head_rows + len(take) + gap_rows
            if not rows:
                break
            continued = True
            slot, used = slot + 1, 0.0

    per_page = len(slot_xs)
    n_pages = chunks[-1][0] // per_page + 1 if chunks else 0
    for page in range(n_pages):
        fig = plt.figure(figsize=(A4_W, A4_H))
        label = f"  (page {page + 1} of {n_pages})" if n_pages > 1 else ""
        _page_header(fig, title + label, notes)
        for slot, used, metric, rows, continued in chunks:
            if slot // per_page != page:
                continue
            x0 = slot_xs[slot % per_page]
            _draw_block(fig, f, metric, rows, continued, x0,
                        _CONTENT_TOP - used * _ROW, slot_w, pair_w)
        yield fig


def _draw_block(fig, f, metric, rows, continued, x0, y_top, width, pair_w):
    tr = fig.dpi_scale_trans
    y = y_top - _TITLE_DROP
    fig.text(x0, y, metric + ("  (continued)" if continued else ""), fontsize=11,
             fontweight="bold", color=HEADER_BG, va="baseline", transform=tr)
    y -= 1.3 * _ROW
    if not continued:
        _runs(fig, x0, y, f.global_runs(metric), _FONT)
    if not rows:
        return
    # Two-tier header band: test names over their columns, then column names.
    band_top = y - 0.45 * _ROW
    band_h = _BAND * _ROW
    fig.add_artist(plt.Rectangle((x0, band_top - band_h), width, band_h,
                                 transform=tr, color=HEADER_BG, lw=0))
    edges, x = [], x0 + pair_w
    for _, w, _ in _NUM_COLS:
        x += w
        edges.append(x)
    head = dict(color=HEADER_FG, fontweight="bold", fontsize=_FONT, transform=tr)
    y_sub = band_top - band_h + 0.07
    y_grp = band_top - 0.05
    fig.text(x0 + 0.06, y_sub, "pair", ha="left", va="baseline", **head)
    for (name, w, group), right in zip(_NUM_COLS, edges):
        fig.text(right - 0.05, y_sub, name, ha="right", va="baseline", **head)
    for test in ("PERMANOVA", "PERMDISP"):
        cols = [(right - w, right) for (_, w, g), right in zip(_NUM_COLS, edges) if g == test]
        fig.text((cols[0][0] + cols[-1][1]) / 2, y_grp, test, ha="center",
                 va="top", **head)

    y = band_top - band_h
    for i, (a, b) in enumerate(rows):
        if i % 2:
            fig.add_artist(plt.Rectangle((x0, y - _ROW), width, _ROW, transform=tr,
                                         color=NEUTRAL_FILL, lw=0))
        base = y - _ROW + 0.075
        tests = f.pairs[metric][(a, b)]
        pn, pd_ = tests.get("PERMANOVA"), tests.get("PERMDISP")
        nan = float("nan")
        n = pn.n if pn is not None else (pd_.n if pd_ is not None else nan)
        cells = [("n", "—" if pd.isna(n) else str(int(n)), {})]
        for test, r in (("PERMANOVA", pn), ("PERMDISP", pd_)):
            p, q, F = (r.p, r.q, r.F) if r is not None else (nan, nan, nan)
            style, p_only = _marks(test, p, q)
            cells.append(("F", _fmt_f(F), {}))
            if test == "PERMANOVA":
                cells.append(("R²", _fmt_r2(_r2(F, n, 2)), {}))
            cells.append(("p", _fmt_p(p), {**style, "underline": p_only}))
            cells.append(("q", _fmt_p(q), style))
        fig.text(x0 + 0.06, base, f"{a} vs {b}", fontsize=_FONT, va="baseline", transform=tr)
        for (_, text, style), right in zip(cells, edges):
            _runs(fig, right - 0.05, base, [(text, style)], _FONT, ha="right")
        y -= _ROW


def permanova_figures_for_db(path: Path, db_name: str):
    """Yield, per factor, the grid overview page(s) then the table page(s)."""
    df = pd.read_csv(path, sep="\t").rename(columns={
        "sample size": "n", "number of groups": "groups", "test statistic": "F",
        "p-value": "p", "p_adjusted": "q", "number of permutations": "perms"})
    df["metric"] = df["distance"].map(_metric_name)
    df["test"] = df["test"].map(TEST_LABEL).fillna(df["test"])
    for factor in pd.unique(df["comparison"]):
        f = _Factor(df[df["comparison"] == factor], str(factor))
        for fig in _grid_figures(f, db_name):
            yield fig
        for fig in _table_figures(f, db_name):
            yield fig


# ── Image section definitions ─────────────────────────────────────

_TAXA_LEVEL_RANK = {lvl: i for i, lvl in enumerate(
    ["Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"]
)}

def _sort_image_paths(section_title: str, paths) -> list:
    """Sort image paths; taxa barplots ordered Kingdom → Species, others alphabetically."""
    if section_title == "Taxonomic Composition":
        def _key(p):
            for lvl, rank in _TAXA_LEVEL_RANK.items():
                if f"taxa_barplot_{lvl}_" in p.name:
                    return (rank, p.name)
            return (len(_TAXA_LEVEL_RANK), p.name)
        return sorted(paths, key=_key)
    return sorted(paths)

SECTIONS = [
    ("Taxonomic Composition",           lambda p: "taxa_barplot"           in str(p)),
    ("Alpha Diversity",                  lambda p: "alpha_diversity"        in str(p)),
    ("Beta Diversity",                   lambda p: "beta_diversity"         in str(p)),
    ("Differential Abundance",           lambda p: "differential_abundance" in str(p)),
    ("Functional Prediction (PICRUSt2)", lambda p: "picrust2"              in str(p).lower()),
]

buckets = {title: [] for title, _ in SECTIONS}
for p in plot_inputs:
    for title, pred in SECTIONS:
        if pred(p):
            buckets[title].append(p)
            break

# ── Assemble PDF ──────────────────────────────────────────────────

writer = pypdf.PdfWriter()

# 1. Study Parameters
add_figure(writer, study_params_figure())

# 2. Metadata
meta_df = pd.read_csv(metadata_path, sep="\t")
for fig in dataframe_figures(meta_df, "Sample Metadata"):
    add_figure(writer, fig, tight=False)   # cropping would scale a short page up

# 3. PERMANOVA / PERMDISP (per DB and factor: grid overview, then tables)
for db, path in zip(reference_dbs, permanova_paths):
    for fig in permanova_figures_for_db(path, db):
        add_figure(writer, fig, tight=False)

# 4. Image and PDF sections
for section_title, paths in buckets.items():
    image_paths = _sort_image_paths(section_title, [p for p in paths if p.suffix in (".png", ".svg")])
    pdf_paths   = sorted(p for p in paths if p.suffix == ".pdf")
    if not image_paths and not pdf_paths:
        continue
    add_figure(writer, section_title_figure(section_title))
    for p in image_paths:
        try:
            if p.suffix.lower() == ".svg":
                _add_svg_vector(writer, p)
            else:
                add_figure(writer, image_figure(p))
        except Exception as exc:
            print(f"[WARN] Skipping {p.name}: {exc}", file=sys.stderr)
    for p in pdf_paths:
        add_pdf_file(writer, p)

with open(out_pdf, "wb") as fh:
    writer.write(fh)

print(f"[REPORT] Visualisations PDF written → {out_pdf}", file=sys.stderr)
