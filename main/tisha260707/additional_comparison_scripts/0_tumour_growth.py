#!/usr/bin/env python3
"""Tumour growth records for tisha260707, from "Tumor growth Exp 3.xlsx" (sheet "Report 32 mice").

The sheet holds eight cage blocks of four mice, in cage order 1-8; column A names the arm at
each block's first row, column B the mouse (1, 3, 10, 0 = .01, .03, .10, .00). Each measuring
date (row 3, Excel serial) starts a block of three diameters (mm) and the volume (mm³, the
sheet's own pi/6 x product), followed by body weight and its change. Days are counted from the
tumour injection date (cell D2). Empty slots (a block's fifth row) and a mouse never measured
are skipped.

Writes comparison-tumour/tumour_growth.tsv: one row per mouse and day, every caged mouse,
sequenced or not, with `sequenced` marking the 16 in metadata.tsv.

Run once by hand with the host python (standard library only):
    python3 0_tumour_growth.py
"""
import csv
import datetime
import os
import re
import xml.etree.ElementTree as ET
import zipfile

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
STUDY = os.path.dirname(THIS_DIR)
WORKBOOK = os.path.join(STUDY, "Tumor growth Exp 3.xlsx")
OUT = os.path.join(STUDY, "comparison-tumour", "tumour_growth.tsv")
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def col_number(letters):
    n = 0
    for ch in letters:
        n = n * 26 + ord(ch) - 64
    return n


def col_letters(n):
    s = ""
    while n:
        n, r = divmod(n - 1, 26)
        s = chr(65 + r) + s
    return s


def read_cells(path):
    z = zipfile.ZipFile(path)
    strings = ["".join(t.text or "" for t in si.iter(NS + "t"))
               for si in ET.fromstring(z.read("xl/sharedStrings.xml")).iter(NS + "si")]
    cells = {}
    for c in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).iter(NS + "c"):
        v = c.find(NS + "v")
        if v is not None:
            cells[c.get("r")] = strings[int(v.text)] if c.get("t") == "s" else v.text
    return cells


def main():
    cells = read_cells(WORKBOOK)
    injection = int(float(cells["D2"]))
    # Measuring dates: row-3 serials left of the body-weight summary block (column CG on).
    dates = sorted((col_number(re.match(r"[A-Z]+", k).group()), int(float(v))) for k, v in cells.items()
                   if re.fullmatch(r"[D-Z]3|[A-C][A-Z]3", k) and col_number(k[:-1]) < col_number("CG")
                   and re.fullmatch(r"\d+(\.0)?", v))
    sequenced = set()
    with open(os.path.join(STUDY, "metadata.tsv")) as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sequenced.add(row["sampleid"].split(".20days")[0])
    rows, cage, arm = [], 0, None
    for r in range(5, 40):
        if f"B{r}" not in cells:
            continue
        if f"A{r}" in cells:
            cage += 1
            arm = cells[f"A{r}"].replace(" ", "")
        mouse = f"T{cage}.{int(float(cells[f'B{r}'])):02d}"
        vols = [cells.get(f"{col_letters(c + 3)}{r}", "") for c, _ in dates]
        if all(v in ("", "0", "0.0") for v in vols):
            continue
        for (c, serial), vol in zip(dates, vols):
            dims = [cells.get(f"{col_letters(c + i)}{r}", "") for i in range(3)]
            rows.append({"mouse": mouse, "cage": f"T{cage}", "arm": arm, "day": serial - injection,
                         "date": (datetime.date(1899, 12, 30) + datetime.timedelta(serial)).isoformat(),
                         "d1_mm": dims[0], "d2_mm": dims[1], "d3_mm": dims[2],
                         "volume_mm3": f"{float(vol):.4f}" if vol not in ("",) else "",
                         "sequenced": mouse in sequenced})
    missing = sequenced - {r["mouse"] for r in rows}
    if missing:
        raise SystemExit(f"sequenced mice without growth records: {sorted(missing)}")
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {OUT}: {len({r['mouse'] for r in rows})} mice, days "
          f"{min(r['day'] for r in rows)}-{max(r['day'] for r in rows)}, {len(sequenced)} sequenced")


if __name__ == "__main__":
    main()
