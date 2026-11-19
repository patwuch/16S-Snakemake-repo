#!/usr/bin/env python3
"""Four-cell LEfSe on the 16 Day17/Day25 samples, drawn for IFA+IR only.

The samples and cells are the Day17/Day25 comparison's own
(comparison-day17-day25/metadata_joint_cells.tsv): IFA and IFA+IR mice at Day 17
and Day 25, four per cell. LEfSe (pipeline cutoffs) runs once across the four
cells, so each marker is enriched in one cell against the other three. The
result is then drawn with only the markers enriched in IFA+IR Day17 or IFA+IR
Day25 (see lefse_views.py), at species and genus level.

Day colours are run_comparison.py's DAY_COLORS, as in the per-arm LEfSe figures;
the joint-cells file gives both IFA+IR days the same arm colour.

Must run inside the LEfSe container, like the pipeline's lefse_Huttenhower_run.
"""
import csv

from lefse_views import RANKS, STUDY, draw_view, run_lefse

OUT = STUDY / "comparison-day17-day25"
METADATA = OUT / "metadata_joint_cells.tsv"
DAY_COLORS = {"Day17": "#E69F00", "Day25": "#56B4E9"}
VIEW = ["IFA+IR Day17", "IFA+IR Day25"]

with open(METADATA) as fh:
    groups = {r["Group"]: int(r["PrimaryOrder"]) for r in csv.DictReader(fh, delimiter="\t")}
# LEfSe needs a colour per cell; only the view's cells are ever drawn.
COLORS = {g: DAY_COLORS[g.split()[-1]] for g in sorted(groups, key=groups.get)}

for db, ranks in RANKS.items():
    res = OUT / "tables" / f"LEfSe_day17day25_joint_cells_{db}.res"
    run_lefse(METADATA, db, COLORS, res)
    for rank in ranks:
        draw_view(res, db, {g: COLORS[g] for g in VIEW}, rank,
                  sub_res  = res.with_name(f"{res.stem}_IFA_IR_{rank}.res"),
                  fig_stem = OUT / "figures" / f"LEfSe_day17day25_joint_cells_IFA_IR_{rank}_{db}",
                  context  = "IFA+IR, Day 17 vs Day 25 (four-cell test)")
