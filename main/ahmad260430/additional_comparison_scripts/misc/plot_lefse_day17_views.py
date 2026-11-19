#!/usr/bin/env python3
"""Six-group LEfSe on Day 17 only, drawn as three group views at two ranks.

The pipeline's six-group LEfSe pools Day 17 and Day 25 samples, so the IFA and
IFA+IR groups carry both timepoints and every other group only Day 17. This
reruns the same LEfSe (pipeline cutoffs) on the 24 Day 17 samples, four per
group. Each marker is enriched in one group against the other five.

That one result is then drawn per view (see lefse_views.py), at species and
genus level:
  Inosine  Control, IR, Inosine, Inosine+IR
  IFA      Control, IR, IFA, IFA+IR
  IR_IFA   IR, IFA+IR

Group colours come from metadata.tsv (PrimaryColor); legend order is the view's.

Must run inside the LEfSe container, like the pipeline's lefse_Huttenhower_run.
"""
import csv

from lefse_views import RANKS, STUDY, draw_view, run_lefse

OUT = STUDY / "comparison-day17-six-group"
TIMEPOINT = "Day17"
VIEWS = {
    "Inosine": ["Control", "IR", "Inosine", "Inosine+IR"],
    "IFA":     ["Control", "IR", "IFA", "IFA+IR"],
    "IR_IFA":  ["IR", "IFA+IR"],
}

with open(STUDY / "metadata.tsv") as fh:
    reader = csv.DictReader(fh, delimiter="\t")
    fields, rows = reader.fieldnames, list(reader)
day_rows = [r for r in rows if r["Timepoint"] == TIMEPOINT]
groups = {r["Group"]: (int(r["PrimaryOrder"]), r["PrimaryColor"]) for r in day_rows}
COLORS = {g: c for g, (_, c) in sorted(groups.items(), key=lambda kv: kv[1][0])}

(OUT / "tables").mkdir(parents=True, exist_ok=True)
(OUT / "figures").mkdir(parents=True, exist_ok=True)
metadata = OUT / "tables" / f"metadata_{TIMEPOINT.lower()}.tsv"
with open(metadata, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(day_rows)

for db, ranks in RANKS.items():
    res = OUT / "tables" / f"LEfSe_{TIMEPOINT.lower()}_six_group_{db}.res"
    run_lefse(metadata, db, COLORS, res)
    for view, view_groups in VIEWS.items():
        for rank in ranks:
            draw_view(res, db, {g: COLORS[g] for g in view_groups}, rank,
                      sub_res  = res.with_name(f"{res.stem}_{view}_{rank}.res"),
                      fig_stem = OUT / "figures" / f"LEfSe_{TIMEPOINT.lower()}_six_group_{view}_{rank}_{db}",
                      context  = f"{' / '.join(view_groups)} · Day 17")
