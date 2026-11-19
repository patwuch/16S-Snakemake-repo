#!/usr/bin/env python3
"""Check report.html against the tables it quotes; exit 1 on the first list of mismatches.

Each check recomputes a number from the analysis tables, formats it the way the report
prints it, and requires that text in the report. It does not parse prose: a number the
report quotes that has no check here is not verified. Also checks that every figure the
report shows exists and that the download row counts them.

Inside the qiime2 container, from this directory:
    python3 8_check_report.py
"""
import os
import re
import sys

import numpy as np
import pandas as pd

from tumour_style import ARMS, REPORT_DIR as OUT
T = os.path.join(OUT, "tables")
html = open(os.path.join(OUT, "report.html")).read()
text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", html).replace("&lt;", "<").replace("&gt;", ">"))
problems = []


def need(s, what):
    if s not in text and s not in html:
        problems.append(f"{what}: expected '{s}'")


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


# Without a doctype and charset, a browser serving the page over HTTP decodes it as
# Windows-1252 in quirks mode, and every ·, ρ, ³ and − turns to mojibake.
if not html.lstrip().lower().startswith("<!doctype html>"):
    problems.append("report.html must start with <!doctype html>")
if '<meta charset="utf-8">' not in html[:500].lower() or not html.rstrip().endswith("</html>"):
    problems.append('report.html needs <meta charset="utf-8"> in its head and must end with </html>')


def q2(x):
    return f"{x:.2g}" if x >= 0.01 else f"{x:.2g}"


def signed(x, nd):
    return ("+" if x >= 0 else "−") + f"{abs(x):.{nd}f}"


meta = pd.read_csv(os.path.join(OUT, "metadata_tumour.tsv"), sep="\t", index_col=0)
sd = np.log10(meta.TumourVolume).std()
need(f"{10 ** sd:.2f}-fold", "fold change per SD")
need(f"{meta.TumourVolume.min():.0f} to {meta.TumourVolume.max():.0f} mm³", "volume range")
need(f"{meta.TumourVolume.max() / meta.TumourVolume.min():.1f}-fold the smallest", "range ratio")

# Alpha: per-SD coefficients and q across metrics.
a = pd.read_csv(os.path.join(T, "diversity", "tumour_alpha.tsv"), sep="\t")
a = a[a.term == "log10_volume"].copy()
a["q"] = bh(a.p)
fmt = {"shannon": 2, "simpson": 3, "evenness": 3, "chao1": 2, "faith_pd": 0}
for _, r in a.iterrows():
    need(signed(r.coef * sd, fmt[r.metric]), f"alpha {r.metric} per-SD change")
    need(f"{r.q:.2f}", f"alpha {r.metric} q")

# Beta: PERMANOVA volume R2 and q; PERMDISP q.
b = pd.read_csv(os.path.join(T, "diversity", "tumour_beta.tsv"), sep="\t")
pv = b[(b.analysis == "permanova") & (b.term == "log10_volume")].copy()
pv["q"] = bh(pv.p)
for _, r in pv.iterrows():
    need(f"{r.q:.2f}", f"PERMANOVA {r.metric} q")
    need(f"{100 * r.R2:.0f}%", f"PERMANOVA {r.metric} R2")
ds = b[b.analysis == "dispersion"].copy()
ds["q"] = bh(ds.p)
for _, r in ds.iterrows():
    need(signed(r.coef * sd, 1 if abs(r.coef * sd) >= 10 else 3), f"spread {r.metric} per-SD change")
    need(f"{r.q:.2f}", f"spread {r.metric} q")

# Composition: the twelve most abundant species, mean per arm and range across mice.
cnt = pd.read_csv(os.path.join(T, "maaslin3", "counts_Greengenes2.tsv"), sep="\t", index_col=0)
key = pd.read_csv(os.path.join(T, "maaslin3", "feature_key.tsv"), sep="\t", index_col=0).taxon
pct = 100 * cnt.div(cnt.sum(axis=1), axis=0)
pct.columns = key.loc[pct.columns].values
m = meta.loc[pct.index]
means = pct.groupby(m.Treatment.values).mean().T[ARMS]
top = pct.mean().sort_values(ascending=False).index[:12]
rows = re.findall(r"<tr><td>(?:(?!</tr>).)*?</td>((?:<td class=\"n\">[0-9.–]+</td>){3})</tr>", html)
shown = [tuple(re.findall(r">([0-9.–]+)<", r)) for r in rows]
for t in top:
    r = means.loc[t]
    want = (f"{r[ARMS[0]]:.2f}", f"{r[ARMS[1]]:.2f}", f"{pct[t].min():.2f}–{pct[t].max():.2f}")
    if want not in shown:
        problems.append(f"composition row {t.split(';')[-1]}: {want} not in the table")

# Structural zeros.
cellsz = pd.read_csv(os.path.join(T, "presence_tumour_cells.tsv"), sep="\t")
need(f"{len(cellsz)} are seen in at least five mice; {int(cellsz.structural_zero.sum())} of those", "SZ counts")
if cellsz.structural_zero.any():
    sz = pd.read_csv(os.path.join(T, "presence_tumour_structural_zeros.tsv"), sep="\t")
    need(f"{int((sz.absent_from == ARMS[0]).sum())} / {int((sz.absent_from == ARMS[1]).sum())}", "SZ absent split")
    need(f"{sz.pct_where_present.min():.2g}–{sz.pct_where_present.max():.2g}%", "SZ share range")

# MaAsLin3 taxa.
r = pd.read_csv(os.path.join(T, "maaslin3", "MaAsLin3_tumour_volume_rows.tsv"), sep="\t")
v = r[r.term == "log10_volume"]
ab, pr = v[(v.model == "abundance") & v.p.notna()], v[(v.model == "prevalence") & v.p.notna()]
need(f">{len(ab)}<", "abundance fitted")
need(f">{len(pr)}<", "presence fitted")
need(f"{ab.q.min():.2f}", "abundance min q")
need(f"{pr.q.min():.2f}", "presence min q")
need(signed(ab.coef.median(), 2), "typical taxon")
if v.call.any():
    problems.append("the report says no taxon call, but the rows table has one")
best = ab.nsmallest(1, "p").iloc[0]
need(f"{abs(best.coef):.2f} log2", "best taxon coefficient")
need(f"p = {best.p:.2g}", "best taxon p")

# PICRUSt2, once the section is written.
if "Predicted function (PICRUSt2)" in html:
    perm = pd.read_csv(os.path.join(T, "picrust2", "PICRUSt2_permanova.tsv"), sep="\t")
    for _, x in perm[(perm.analysis == "permanova") & (perm.term == "log10_volume")].iterrows():
        need(f"{100 * x.R2:.0f}%", f"PICRUSt2 {x.level} volume R2")
    for _, x in perm[perm.analysis == "dispersion"].iterrows():
        need(f"{signed(x.coef * sd, 3)} ({x.p:.2g})", f"PICRUSt2 {x.level} spread")
    for lv in ("MetaCyc", "EC", "KO"):
        s = pd.read_csv(os.path.join(T, "picrust2", lv, "MaAsLin3_tumour_picrust2_summary.tsv"), sep="\t")
        s = s[s.term == "log10_volume"].iloc[0]
        need(f">{int(s.abund_fitted):,}<", f"PICRUSt2 {lv} fitted")
        need(f">{int(s.abund_calls)}<", f"PICRUSt2 {lv} calls")

# Figures.
figs = sorted(set(re.findall(r'src="(figures/[^"]+\.png)"', html)))
for f in figs:
    if not os.path.exists(os.path.join(OUT, f)):
        problems.append(f"missing figure {f}")
need(f"{len(figs)} figures, PNG and SVG", "download row figure count")

if problems:
    print(f"{len(problems)} problem(s):")
    for p in problems:
        print("  " + p)
    sys.exit(1)
print(f"report checks passed ({len(figs)} figures)")
