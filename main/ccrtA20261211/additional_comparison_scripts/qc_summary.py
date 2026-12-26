#!/usr/bin/env python3
"""Descriptive QC for an ONT study after the Emu branch (ont_taxa) has run.

Reads, without changing anything:
  tables/ont_inventory_samples.tsv           group, chemistry, run, flags
  logs/ont_filter/<sample>.log               reads before/after chopper
  logs/ont_emu_abundance/<sample>.log        mapped and unclassified reads
  tmp/ont/emu/<sample>_rel-abundance.tsv     plain Emu output, every sample

Writes to <study>/qc/:
  sample_qc_mqc.tsv        one row per sample (MultiQC custom-content table)
  read_retention_mqc.tsv   reads kept / removed by the filter (MultiQC bar graph)
  pairwise_bray_curtis.tsv species-level Bray-Curtis for every sample pair

No tests and no cut-offs: it lists values for a human to judge.

Usage: python3 qc_summary.py main/<study>
"""
import csv
import math
import re
import sys
from itertools import combinations
from pathlib import Path


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def grab(pattern, text, cast=int):
    m = re.search(pattern, text)
    return cast(m.group(1)) if m else None


def chemistry(models):
    chems = []
    if "r9.4.1" in models:
        chems.append("R9.4.1")
    if "r10.4.1" in models:
        chems.append("R10.4.1")
    return "+".join(chems)


def main(study):
    study = Path(study)
    out = study / "qc"
    out.mkdir(exist_ok=True)
    inventory = {r["sample"]: r for r in read_tsv(study / "tables/ont_inventory_samples.tsv")}

    rows, profiles = [], {}
    for s, inv in sorted(inventory.items()):
        emu_file = study / f"tmp/ont/emu/{s}_rel-abundance.tsv"
        if not emu_file.exists():
            rows.append({"sample": s, "group": inv["Group"], "raw_reads": inv["reads"] or 0,
                         "note": inv["flags"] or "no Emu output"})
            continue
        flt = (study / f"logs/ont_filter/{s}.log").read_text()
        emu = (study / f"logs/ont_emu_abundance/{s}.log").read_text()
        raw = grab(r"out of (\d+) reads", flt)
        kept = grab(r"Kept (\d+) reads", flt)
        mapped = grab(r"Mapped read count: (\d+)", emu)
        unclass = grab(r"\nUnclassified mapped read count: (\d+)", emu)

        prof = {}
        for r in read_tsv(emu_file):
            if not r["tax_id"].isdigit():
                continue  # unmapped / mapped_filtered / mapped_unclassified summary rows
            prof[r["species"]] = float(r["abundance"])
        profiles[s] = prof
        top_sp, top_ab = max(prof.items(), key=lambda kv: kv[1])
        shannon = -sum(a * math.log(a) for a in prof.values() if a > 0)

        rows.append({
            "sample": s,
            "group": inv["Group"],
            "chemistry": chemistry(inv["basecall_models"]),
            "basecall_models": inv["basecall_models"],
            "flow_cells": inv["flow_cells"],
            "run_dates": inv["first_day"] if inv["first_day"] == inv["last_day"]
                         else f'{inv["first_day"]}..{inv["last_day"]}',
            "raw_reads": raw,
            "kept_reads": kept,
            "kept_pct": round(100 * kept / raw, 1),
            "frac_len_1300_1700": inv["frac_len_1300_1700"],
            "median_readQ_basecaller": inv["readQ_median"],
            "mapped_reads": mapped,
            "unclassified_pct": round(100 * unclass / mapped, 2),
            "emu_floor_pct": round(100 * (10 / mapped if mapped > 1000 else 1 / (mapped + 1)), 4),
            "species_detected": len(prof),
            "shannon": round(shannon, 2),
            "top_species": top_sp,
            "top_species_pct": round(100 * top_ab, 1),
            "inventory_flags": inv["flags"],
        })

    def bray_curtis(a, b):
        return sum(abs(a.get(k, 0) - b.get(k, 0)) for k in set(a) | set(b)) / 2

    pairs = {}
    for a, b in combinations(sorted(profiles), 2):
        pairs[(a, b)] = pairs[(b, a)] = bray_curtis(profiles[a], profiles[b])
    for r in rows:
        s = r["sample"]
        if s in profiles:
            nn = min((p for p in profiles if p != s), key=lambda p: pairs[(s, p)])
            r["nearest_sample"] = nn
            r["nearest_bray_curtis"] = round(pairs[(s, nn)], 3)

    cols = ["sample", "group", "chemistry", "basecall_models", "flow_cells", "run_dates",
            "raw_reads", "kept_reads", "kept_pct", "frac_len_1300_1700", "median_readQ_basecaller",
            "mapped_reads", "unclassified_pct", "emu_floor_pct", "species_detected", "shannon",
            "top_species", "top_species_pct", "nearest_sample", "nearest_bray_curtis",
            "inventory_flags", "note"]
    with open(out / "sample_qc_mqc.tsv", "w", newline="") as fh:
        fh.write(
            f"# id: 'ont_sample_qc'\n"
            f"# section_name: 'ONT sample QC ({study.name})'\n"
            "# description: 'Per-sample reads, Emu classification and nearest neighbour "
            "(species-level Bray-Curtis on plain Emu output). Descriptive only.'\n"
            "# plot_type: 'table'\n"
        )
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    with open(out / "read_retention_mqc.tsv", "w", newline="") as fh:
        fh.write(
            "# id: 'ont_read_retention'\n"
            "# section_name: 'ONT reads kept by length/quality filter'\n"
            "# description: 'chopper: 1300-1700 bp, mean read quality >= 10.'\n"
            "# plot_type: 'bargraph'\n"
            "# pconfig:\n#     id: 'ont_read_retention_plot'\n#     ylab: 'Reads'\n"
            "Sample\tkept\tremoved\n"
        )
        for r in rows:
            if r.get("kept_reads") is not None:
                fh.write(f'{r["sample"]}\t{r["kept_reads"]}\t{r["raw_reads"] - r["kept_reads"]}\n')

    with open(out / "pairwise_bray_curtis.tsv", "w", newline="") as fh:
        fh.write("sample_a\tsample_b\tgroup_a\tgroup_b\tsame_flow_cell\tbray_curtis\n")
        for a, b in combinations(sorted(profiles), 2):
            ia, ib = inventory[a], inventory[b]
            same = bool(set(ia["flow_cells"].split(",")) & set(ib["flow_cells"].split(",")))
            fh.write(f'{a}\t{b}\t{ia["Group"]}\t{ib["Group"]}\t{same}\t{pairs[(a, b)]:.4f}\n')

    print(f"wrote {out}/sample_qc_mqc.tsv, read_retention_mqc.tsv, pairwise_bray_curtis.tsv")


if __name__ == "__main__":
    main(sys.argv[1])
