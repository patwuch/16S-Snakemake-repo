#!/usr/bin/env python3
"""Inventory the ONT reads in raw_data/ before anything merges them.

For every FASTQ file under <study>/raw_data/<sample>/ this records where the
reads came from (run, flow cell, MinKNOW experiment, basecall model, start
time) and basic read statistics, then rolls the files up per sample.

Outputs (in <study>/tables/):
  ont_inventory_files.tsv    one row per file
  ont_inventory_samples.tsv  one row per sample (raw_data folders + metadata rows)

Exit status 1 if any file is unusable: unreadable or truncated gzip, malformed
FASTQ record, a header without the fields below, a barcode or flow cell in the
file name that disagrees with the header, or a read ID seen more than once.
Study-design questions (empty samples, samples spanning runs or basecall
models, samples missing from metadata) are flagged in the samples table and
printed, but do not fail the run: they need a human decision, not a fix.

Headers must be MinKNOW/Guppy style "key=value" fields. Dorado-native SAM-style
tags (RG:Z:...) are not parsed; such files fail with "missing header field".

Called by rule ont_inventory in rules/ONT.smk; by hand:
  python3 scripts/ont_inventory.py --study-dir main/<study> [--threads N]
"""
import argparse
import csv
import gzip
import math
import os
import re
import statistics
import sys
import uuid
import zlib
from array import array
from collections import Counter, defaultdict
from datetime import datetime
from multiprocessing import Pool
from pathlib import Path

REQUIRED = ("runid", "flow_cell_id", "barcode", "basecall_model_version_id")
OPTIONAL = ("protocol_group_id", "sample_id", "start_time")
FASTQ_RE = re.compile(r"\.(fastq|fq)(\.gz)?$")
# Per-read error probability for each Phred+33 character.
ERR = [10 ** (-(c - 33) / 10) if c >= 33 else 1.0 for c in range(256)]


def read_q(qual):
    """Q of a read's mean error probability (not the mean of per-base Qs)."""
    counts = Counter(qual)  # bytes -> counts per character, in C
    mean_err = sum(ERR[c] * n for c, n in counts.items()) / len(qual)
    return -10 * math.log10(mean_err)


def scan_file(path):
    """Read one FASTQ file fully. Returns a dict; never raises."""
    res = {
        "path": path, "error": "", "reads": 0, "bases": 0,
        "lengths": array("I"), "qs": array("f"), "ids": [],
        "fields": {k: set() for k in REQUIRED + OPTIONAL},
        "start_min": None, "start_max": None,
    }
    opener = gzip.open if path.endswith(".gz") else open
    try:
        with opener(path, "rb") as fh:
            while True:
                head = fh.readline()
                if not head:
                    break
                seq = fh.readline().rstrip(b"\r\n")
                plus = fh.readline()
                qual = fh.readline().rstrip(b"\r\n")
                n = res["reads"] + 1
                if not head.startswith(b"@") or not plus.startswith(b"+"):
                    res["error"] = f"malformed record {n}"
                    return res
                if len(seq) != len(qual) or not seq:
                    res["error"] = f"record {n}: sequence/quality length mismatch or empty"
                    return res
                parts = head[1:].decode().split()
                kv = dict(p.split("=", 1) for p in parts[1:] if "=" in p)
                missing = [k for k in REQUIRED if k not in kv]
                if missing:
                    res["error"] = f"record {n}: missing header field {','.join(missing)}"
                    return res
                for k in REQUIRED + OPTIONAL:
                    if k in kv and k != "start_time":
                        res["fields"][k].add(kv[k])
                if "start_time" in kv:
                    t = datetime.fromisoformat(kv["start_time"])
                    res["start_min"] = t if res["start_min"] is None else min(res["start_min"], t)
                    res["start_max"] = t if res["start_max"] is None else max(res["start_max"], t)
                try:
                    res["ids"].append(uuid.UUID(parts[0]).bytes)
                except ValueError:
                    res["ids"].append(parts[0].encode())
                res["reads"] = n
                res["bases"] += len(seq)
                res["lengths"].append(len(seq))
                res["qs"].append(read_q(qual))
    except (OSError, EOFError, zlib.error, UnicodeDecodeError, ValueError) as e:
        res["error"] = f"unreadable: {type(e).__name__}: {e}"
    return res


def joined(values):
    return ",".join(sorted(values))


def median(xs):
    return round(float(statistics.median(xs)), 1) if len(xs) else ""


def frac(xs, cond):
    return round(sum(1 for x in xs if cond(x)) / len(xs), 3) if len(xs) else ""


def day(t):
    return t.date().isoformat() if t else ""


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--study-dir", type=Path, required=True)
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    study = args.study_dir.resolve()
    raw = study / "raw_data"
    out = study / "tables"
    out.mkdir(exist_ok=True)

    # Metadata: first column is the sample ID whatever its header says.
    meta_groups, meta_warn = {}, []
    meta_path = study / "metadata.tsv"
    with open(meta_path, newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    header, body = rows[0], [r for r in rows[1:] if r and r[0].strip()]
    if header[0] != "sampleid":
        meta_warn.append(f"metadata.tsv first column is {header[0]!r}; the pipeline requires exactly 'sampleid'")
    for r in body:
        meta_groups[r[0]] = r[1] if len(r) > 1 else ""
    group_col = header[1] if len(header) > 1 else "group"

    errors = []
    folders = sorted(p.name for p in raw.iterdir() if p.is_dir())
    stray = sorted(p.name for p in raw.iterdir() if not p.is_dir())
    errors += [f"raw_data/{s}: file outside a sample folder" for s in stray]

    files = []
    for s in folders:
        for f in sorted((raw / s).iterdir()):
            if FASTQ_RE.search(f.name):
                files.append((s, str(f)))
            else:
                errors.append(f"{s}/{f.name}: not a FASTQ file name")

    print(f"Scanning {len(files)} files in {len(folders)} sample folders "
          f"with {args.threads} processes...", file=sys.stderr)
    with Pool(args.threads) as pool:
        results = pool.map(scan_file, [p for _, p in files], chunksize=1)

    # Duplicate read IDs, within and across samples.
    seen = {}
    dups = defaultdict(set)
    for (s, _), r in zip(files, results):
        name = f"{s}/{Path(r['path']).name}"
        for rid in r["ids"]:
            if rid in seen and seen[rid] != name:
                dups[seen[rid]].add(name)
            elif rid in seen:
                dups[name].add(name)
            else:
                seen[rid] = name
        r["ids"] = None
    seen = None
    for a, bs in sorted(dups.items()):
        errors.append(f"duplicate read IDs between {a} and {joined(bs)}")

    file_rows = []
    by_sample = defaultdict(list)
    for (s, _), r in zip(files, results):
        fname = Path(r["path"]).name
        f = r["fields"]
        if not r["error"]:
            for key in ("flow_cell_id", "barcode"):
                for v in f[key]:
                    if v not in fname:
                        r["error"] = f"file name does not contain header {key}={v}"
            if not any(v[:8] in fname for v in f["runid"]):
                r["error"] = r["error"] or "file name does not contain the header runid prefix"
        if r["error"]:
            errors.append(f"{s}/{fname}: {r['error']}")
        by_sample[s].append(r)
        file_rows.append({
            "sample": s, "file": fname,
            "gzipped": fname.endswith(".gz"),
            "status": r["error"] or "ok",
            "reads": r["reads"], "bases": r["bases"],
            "length_median": median(r["lengths"]),
            "readQ_median": median(r["qs"]),
            "frac_Q15": frac(r["qs"], lambda q: q >= 15),
            "basecall_model": joined(f["basecall_model_version_id"]),
            "runid": joined(f["runid"]),
            "flow_cell_id": joined(f["flow_cell_id"]),
            "protocol_group_id": joined(f["protocol_group_id"]),
            "header_sample_id": joined(f["sample_id"]),
            "barcode": joined(f["barcode"]),
            "first_read": r["start_min"].isoformat() if r["start_min"] else "",
            "last_read": r["start_max"].isoformat() if r["start_max"] else "",
        })

    sample_rows = []
    flagged = []
    for s in sorted(set(folders) | set(meta_groups)):
        rs = by_sample.get(s, [])
        lengths = array("I"); qs = array("f")
        fields = defaultdict(set)
        starts = []
        for r in rs:
            lengths.extend(r["lengths"]); qs.extend(r["qs"])
            for k, v in r["fields"].items():
                fields[k] |= v
            starts += [t for t in (r["start_min"], r["start_max"]) if t]
        flags = []
        if s not in folders:
            flags.append("NO_RAW_DATA")
        elif not lengths:
            flags.append("EMPTY")
        if s not in meta_groups:
            flags.append("NOT_IN_METADATA")
        if len(fields["runid"]) > 1:
            flags.append("MULTI_RUN")
        if len(fields["basecall_model_version_id"]) > 1:
            flags.append("MULTI_MODEL")
        if len(fields["flow_cell_id"]) > 1:
            flags.append("MULTI_FLOWCELL")
        if len({r["path"].endswith(".gz") for r in rs}) > 1:
            flags.append("MIXED_COMPRESSION")
        if flags:
            flagged.append((s, flags))
        sample_rows.append({
            "sample": s, group_col: meta_groups.get(s, ""),
            "files": len(rs), "reads": len(lengths), "bases": sum(lengths),
            "length_median": median(lengths),
            "frac_len_1300_1700": frac(lengths, lambda x: 1300 <= x <= 1700),
            "readQ_median": median(qs),
            "frac_Q15": frac(qs, lambda q: q >= 15),
            "basecall_models": joined(fields["basecall_model_version_id"]),
            "runids": joined(v[:8] for v in fields["runid"]),
            "flow_cells": joined(fields["flow_cell_id"]),
            "protocol_groups": joined(fields["protocol_group_id"]),
            "barcodes": joined(fields["barcode"]),
            "first_day": day(min(starts)) if starts else "",
            "last_day": day(max(starts)) if starts else "",
            "flags": ",".join(flags),
        })

    for name, rows_ in (("ont_inventory_files.tsv", file_rows),
                        ("ont_inventory_samples.tsv", sample_rows)):
        with open(out / name, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows_[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows_)

    # Console summary: counts only, no interpretation.
    print(f"\nWrote {out}/ont_inventory_files.tsv ({len(file_rows)} files) "
          f"and ont_inventory_samples.tsv ({len(sample_rows)} samples)")
    print(f"\nSamples by basecall model and {group_col}:")
    tab = Counter()
    for row in sample_rows:
        tab[(row["basecall_models"] or "(no reads)", row[group_col] or "(no metadata)")] += 1
    for (m, g), n in sorted(tab.items()):
        print(f"  {n:3d}  {m:45s} {g}")
    if flagged:
        print("\nFlagged samples (need a decision, not a fix):")
        for s, fl in flagged:
            print(f"  {s:10s} {','.join(fl)}")
    for w in meta_warn:
        print(f"\nWARNING: {w}")
    if errors:
        print(f"\n{len(errors)} ERROR(S):", file=sys.stderr)
        for e in errors:
            print(f"  {e}", file=sys.stderr)
        sys.exit(1)
    print("\nAll files readable, headers complete, no duplicate read IDs.")


if __name__ == "__main__":
    main()
