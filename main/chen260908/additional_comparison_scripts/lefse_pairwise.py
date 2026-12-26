#!/usr/bin/env python3
"""One-off pairwise LEfSe for chen260908 (Greengenes2 only).

The pipeline's LEfSe tests all five arms at once. Each comparison here keeps
only its two arms and runs the pipeline's own scripts on them, unchanged:

    scripts/run_lefse_Huttenhower.py   LEfSe (species level, full length)
    scripts/lefse_marker_table.py      marker table
    scripts/plot_effectsize_cladogram.py  LDA barplot + cladogram

Each script runs in the pipeline's LEfSe container with a stand-in for the
`snakemake` object that Snakemake would normally pass it. Cutoffs are the
pipeline defaults: LDA 2.0, Kruskal-Wallis 0.05, Wilcoxon 0.05.
PYTHONHASHSEED is fixed so reruns give identical results (upstream LEfSe
otherwise varies slightly between runs).

Groups keep the colours they have in the pipeline's five-group figures.

Outputs: main/chen260908/comparison-lefse-pairwise/{tables,figures,logs}/

Usage, from anywhere:
    python3 main/chen260908/additional_comparison_scripts/lefse_pairwise.py
"""
import argparse
import csv
import json
import os
import subprocess
import sys
from pathlib import Path

THIS_FILE = Path(__file__).resolve()
STUDY_DIR = THIS_FILE.parents[1]
REPO_ROOT = STUDY_DIR.parents[1]
SCRIPTS_DIR = REPO_ROOT / "scripts"
CONTAINER = REPO_ROOT / "containers" / "lefse_MicrobiomeMarker-r-env.sif"

DB = "Greengenes2"
TABLE = STUDY_DIR / "qiime2_artifacts" / "table-analysis.qza"
TAXONOMY = STUDY_DIR / "qiime2_artifacts" / f"{DB}-taxonomy.qza"
METADATA = STUDY_DIR / "metadata.tsv"
OUT_DIR = STUDY_DIR / "comparison-lefse-pairwise"

LDA_CUTOFF = 2.0
KW_CUTOFF = 0.05
WILCOXON_CUTOFF = 0.05

# (file-name slug, reference arm, treated arm). Reference first, as in
# metadata.tsv's Group values.
COMPARISONS = [
    ("control_vs_caf",       "control", "caf"),
    ("caf_vs_caf-caf+akk",   "caf",     "caf/caf+akk"),
    ("caf-c_vs_caf-c+akk",   "caf/c",   "caf/c+akk"),
    ("caf_vs_caf-c",         "caf",     "caf/c"),
]

# Snakefile's OKABE_ITO, assigned in PrimaryOrder like the five-group run.
OKABE_ITO = ["#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
             "#D55E00", "#CC79A7", "#000000", "#999999", "#332288"]


def read_metadata():
    with open(METADATA, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def five_group_colors(rows):
    order = sorted({r["Group"]: int(r["PrimaryOrder"]) for r in rows}.items(),
                   key=lambda kv: kv[1])
    return {g: OKABE_ITO[i] for i, (g, _) in enumerate(order)}


def container_stage(stage, sm, log):
    """Run one pipeline script inside the LEfSe container."""
    cmd = ["apptainer", "exec", "--bind", f"{REPO_ROOT}:{REPO_ROOT}",
           "--env", "PYTHONHASHSEED=0", str(CONTAINER),
           "python", str(THIS_FILE), "--stage", stage, "--sm", json.dumps(sm)]
    print(f"  {stage:5} -> {log.relative_to(STUDY_DIR)}", flush=True)
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        tail = "\n".join((proc.stdout + proc.stderr).splitlines()[-20:])
        sys.exit(f"{stage} failed (see {log}):\n{tail}")


def run_comparison(slug, ref, treated, rows, colors):
    tables, figures, logs = (OUT_DIR / d for d in ("tables", "figures", "logs"))
    for d in (tables, figures, logs):
        d.mkdir(parents=True, exist_ok=True)

    subset = [r for r in rows if r["Group"] in (ref, treated)]
    n = {g: sum(r["Group"] == g for r in subset) for g in (ref, treated)}
    print(f"{ref} (n={n[ref]}) vs {treated} (n={n[treated]})", flush=True)

    meta = tables / f"metadata_{slug}.tsv"
    with open(meta, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["sampleid", "Group"])
        w.writerows([r["sampleid"], r["Group"]] for r in subset)

    pair_colors = {ref: colors[ref], treated: colors[treated]}
    res = tables / f"{DB}_lefse_{slug}.res"
    title = f"{ref} vs {treated}"

    container_stage("run", {
        "input": {"feature_table": str(TABLE), "metadata": str(meta),
                  "taxonomy": str(TAXONOMY)},
        "output": {"lefse_Huttenhower_results": str(res)},
        "params": {"group_col": "Group", "region": "full_length",
                   "lda_cutoff": LDA_CUTOFF, "kw_cutoff": KW_CUTOFF,
                   "wilcoxon_cutoff": WILCOXON_CUTOFF, "colors": pair_colors},
        "wildcards": {"db": DB},
        "log": [str(logs / f"{slug}_run.log")],
    }, logs / f"{slug}_run.log")

    container_stage("table", {
        "input": {"res": str(res)},
        "output": {"table": str(tables / f"{DB}_lefse_markers_{slug}.tsv")},
        "params": {"group_order": [ref, treated]},
        "log": [str(logs / f"{slug}_table.log")],
    }, logs / f"{slug}_table.log")

    container_stage("plot", {
        "input": {"res": str(res)},
        "output": {f"{kind}_{ext}": str(figures / f"{DB}_lefse_{label}_{slug}.{ext}")
                   for kind, label in (("barplot", "LDA"), ("cladogram", "Cladogram"))
                   for ext in ("svg", "png")},
        "params": {"colors": pair_colors,
                   "barplot_title": f"LEfSe LDA Effect Size: {title}",
                   "cladogram_title": f"LEfSe Cladogram: {title}"},
        "wildcards": {"db": DB},
        "log": [str(logs / f"{slug}_plot.log")],
    }, logs / f"{slug}_plot.log")


def inner(stage, sm_json):
    """Inside the container: run a pipeline script with a stand-in snakemake."""
    import runpy
    from types import SimpleNamespace

    sm = json.loads(sm_json)
    snakemake = SimpleNamespace(
        input=SimpleNamespace(**sm.get("input", {})),
        output=SimpleNamespace(**sm.get("output", {})),
        params=SimpleNamespace(**sm.get("params", {})),
        wildcards=SimpleNamespace(**sm.get("wildcards", {})),
        log=sm["log"],
        scriptdir=str(SCRIPTS_DIR),
    )
    script = {"run": "run_lefse_Huttenhower.py",
              "table": "lefse_marker_table.py",
              "plot": "plot_effectsize_cladogram.py"}[stage]
    sys.path.insert(0, str(SCRIPTS_DIR))
    runpy.run_path(str(SCRIPTS_DIR / script),
                   init_globals={"snakemake": snakemake}, run_name="__main__")


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--stage", help=argparse.SUPPRESS)
    ap.add_argument("--sm", help=argparse.SUPPRESS)
    args = ap.parse_args()
    if args.stage:
        return inner(args.stage, args.sm)

    rows = read_metadata()
    colors = five_group_colors(rows)
    for slug, ref, treated in COMPARISONS:
        run_comparison(slug, ref, treated, rows, colors)
    print(f"Done. Outputs in {OUT_DIR}")


if __name__ == "__main__":
    main()
