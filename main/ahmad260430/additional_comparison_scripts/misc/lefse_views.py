"""Run LEfSe once, then draw it as group views at a chosen rank, without refitting.

A view keeps only the markers whose top group is one of the view's groups;
every other node keeps its place in the tree, uncoloured. A genus view drops
the species rows (real species and LEfSe's "no species call" placeholders) from
the same result, so the tree stops at genus; it is not a refit.

Must run inside the LEfSe container, like the pipeline's lefse_Huttenhower_run.
"""
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

THIS_DIR = Path(__file__).resolve().parent
STUDY = THIS_DIR.parents[1]
REPO = STUDY.parents[1]
sys.path.insert(0, str(REPO / "scripts"))

from effectsize_cladogram_render import render_effectsize_cladogram  # noqa: E402
from lefse_marker_table import write_lefse_marker_table  # noqa: E402

# Snakefile defaults; config_ahmad260430.yaml does not override them.
LDA_CUTOFF, KW_CUTOFF, WILCOXON_CUTOFF = 3.0, 0.05, 0.05
# rank -> deepest lineage level kept (7 = species, 6 = genus). Silva138 has no
# species calls, so it gets the genus version only.
RANKS = {"Greengenes2": {"species": 7, "genus": 6}, "Silva138": {"genus": 6}}
# LEfSe's input step names an unassigned rank after the deepest real call plus
# its tree level ("g__COE1_s__L7", "f__X_g__L6"). The renderer's placeholder
# labelling knows write_res.R's form instead ("s__COE1_sp", "g__X_unresolved").
LEFSE_PLACEHOLDER = re.compile(r"^[a-z]__(.+?)(?:_[a-z]__L\d)+$")
LEVEL_PREFIX = "dpcofgs"


def renderer_lineage(lineage):
    """Rewrite LEfSe's placeholder tokens into the form resolve_placeholders reads."""
    tokens = lineage.split(".")
    for i, tok in enumerate(tokens):
        m = LEFSE_PLACEHOLDER.match(tok)
        if m:
            prefix = LEVEL_PREFIX[i]
            tokens[i] = f"{prefix}__{m.group(1)}_{'sp' if prefix == 's' else 'unresolved'}"
    return ".".join(tokens)


def run_lefse(metadata, db, colors, res):
    """LEfSe on every sample in `metadata`, classes from its Group column in `colors` order.

    PYTHONHASHSEED is fixed so the run is reproducible. Also writes the marker table.
    """
    subprocess.run([
        sys.executable, str(THIS_DIR / "run_lefse_huttenhower.py"),
        "--feature-table", str(STUDY / "qiime2_artifacts" / "table-analysis.qza"),
        "--taxonomy", str(STUDY / "qiime2_artifacts" / f"{db}-taxonomy.qza"),
        "--metadata", str(metadata),
        "--group-col", "Group",
        "--db", db,
        "--lda-cutoff", str(LDA_CUTOFF),
        "--kw-cutoff", str(KW_CUTOFF),
        "--wilcoxon-cutoff", str(WILCOXON_CUTOFF),
        *[a for g, c in colors.items() for a in ("--color", f"{g}={c}")],
        "--lefse-dir", str(REPO / "scripts" / "lefse"),
        "--output", str(res),
    ], check=True, env={**os.environ, "PYTHONHASHSEED": "0"})
    write_lefse_marker_table(res, res.with_suffix(".tsv"), list(colors))


def draw_view(res, db, colors, rank, sub_res, fig_stem, context):
    """Write the view's .res and marker table, then its barplot and cladogram.

    `colors` is the view's groups in legend order; `rank` a key of RANKS[db].
    """
    depth = RANKS[db][rank]
    with open(res) as src, open(sub_res, "w") as dst:
        for line in src:
            f = line.rstrip("\n").split("\t")
            if len(f[0].split(".")) > depth:
                continue
            if len(f) > 2 and f[2] and f[2] not in colors:
                f[2:] = ["", "", "-"]  # LEfSe's own non-marker row
            dst.write("\t".join(f) + "\n")
    write_lefse_marker_table(sub_res, sub_res.with_suffix(".tsv"), list(colors))
    draw_res = Path(tempfile.mkdtemp()) / sub_res.name
    draw_res.write_text("".join(
        renderer_lineage(line.split("\t", 1)[0]) + "\t" + line.split("\t", 1)[1]
        for line in sub_res.read_text().splitlines(keepends=True)))
    render_effectsize_cladogram(
        res_path        = draw_res,
        barplot_svg     = fig_stem.with_name(fig_stem.name + "_barplot.svg"),
        cladogram_svg   = fig_stem.with_name(fig_stem.name + "_cladogram.svg"),
        barplot_png     = fig_stem.with_name(fig_stem.name + "_barplot.png"),
        cladogram_png   = fig_stem.with_name(fig_stem.name + "_cladogram.png"),
        colors_map      = colors,
        db              = db,
        barplot_title   = "LEfSe LDA Effect Size",
        cladogram_title = "LEfSe Cladogram",
        context         = f"{context} · {rank.capitalize()}",
        # LEfSe draws two groups two-sided, with ticks at odd values.
        nice_ticks      = len(colors) == 2,
        resolve_placeholders = True,
        # One row of long labels is wider than the chart and clips.
        legend_ncol     = 1,
    )
