#!/usr/bin/env python3
"""HTML for the number tables of report.html, built from the result tables, one
row group per comparison in comparisons.tsv. Print one with

    python3 report_tables.py alpha|permanova|permdisp|sz|maaslin3|picrust2_perm|picrust2_<MetaCyc|KO|EC>

and paste it into report.html; check_report.py compares the report against the
same values. The prose around the tables is written by hand.
"""
import csv
import os
import sys

import comparisons

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(THIS_DIR), "comparison-Diet-x-Radiation-factorial")
TAB = os.path.join(OUT, "tables")
ALPHA = 0.05
METRIC = {"shannon": "Shannon", "simpson": "Simpson", "evenness": "Pielou's evenness", "chao1": "Chao1",
          "faith_pd": "Faith PD", "jaccard": "Jaccard", "bray_curtis": "Bray-Curtis",
          "unweighted_unifrac": "Unweighted UniFrac · Greengenes2", "weighted_unifrac": "Weighted UniFrac · Greengenes2"}
DIGITS = {"shannon": 2, "simpson": 4, "evenness": 3, "chao1": 0, "faith_pd": 0}
GROUP_NAME = {"Control": "Ctrl", "IR": "IR", "SCFAs": "SCFA", "SCFAs+IR": "SCFA+IR"}


def read(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def p_(p):
    """Two significant figures, three when two would round a p below 0.05 up to it."""
    p = float(p)
    if p < 0.001:
        return f"{p:.1e}"
    # two significant figures with the trailing zero kept (0.30, not 0.3), three when two would
    # round a p below 0.05 up to it
    digits = 2 if float(f"{p:.2g}") < ALPHA or p >= ALPHA else 3
    return f"{p:#.{digits}g}".rstrip(".")


def q_(q):
    s = p_(q)
    return f"<b>{s}</b>" if float(q) < ALPHA else s


def num(x, d):
    return f"{x:,.{d}f}"


def chip(q, p, ok="passes", lean="leans, not significant", no="not significant"):
    if float(q) < ALPHA:
        return f'<span class="chip ok">{ok}</span>'
    if float(p) < ALPHA:
        return f'<span class="chip warn">{lean}</span>'
    return f'<span class="chip no">{no}</span>'


def grouped(rows_by_cmp, head):
    out = ['<div class="scroll">', '<table class="long">',
           "<thead><tr>" + "".join(head) + "</tr></thead>", "<tbody>"]
    for label, cells in rows_by_cmp:
        for i, c in enumerate(cells):
            lead = (f'<tr class="grp"><td rowspan="{len(cells)}" class="term q">{label}</td>' if i == 0 else "<tr>")
            out.append(lead + "".join(c) + "</tr>")
    out += ["</tbody></table>", "</div>"]
    return "\n".join(out)


def cmp_cell(c):
    desc = c["description"]
    return f'{c["label"]}<br><span class="sub">{desc}</span>'


def alpha():
    res = [r for r in read(os.path.join(TAB, "diversity_factorial.tsv")) if r["analysis"] == "alpha"]
    vals = read(os.path.join(TAB, "diversity_alpha_values.tsv"))
    meta = {r["sampleid"]: r["Group"] for r in read(os.path.join(OUT, "metadata_factorial.tsv"))}
    acc = {}
    for v in vals:
        acc.setdefault((v["metric"], meta[v["sampleid"]]), []).append(float(v["value"]))
    mean = {k: sum(v) / len(v) for k, v in acc.items()}
    body = []
    for c in comparisons.ALL:
        cells = []
        for r in (r for r in res if r["term"] == c["label"]):
            m, d = r["metric"], DIGITS[r["metric"]]
            if c["key"] == "interaction":
                what = (f'IR: Ctrl diet {num(mean[(m, "Control")], d)} → {num(mean[(m, "IR")], d)}, '
                        f'SCFA diet {num(mean[(m, "SCFAs")], d)} → {num(mean[(m, "SCFAs+IR")], d)}')
            else:
                what = f'{num(mean[(m, c["ref"])], d)} → {num(mean[(m, c["treat"])], d)}'
            cells.append([f"<td>{METRIC[m]}</td>", f"<td>{what}</td>", f'<td class="n">{p_(r["p_raw"])}</td>',
                          f'<td class="n">{q_(r["p_BH"])}</td>'])
        body.append((cmp_cell(c), cells))
    return grouped(body, ["<th>Comparison</th>", "<th>Metric</th>", "<th>Group means</th>",
                          '<th class="n">raw p</th>', '<th class="n">q (pass &lt; 0.05)</th>'])


def beta(analysis):
    res = [r for r in read(os.path.join(TAB, "diversity_factorial.tsv")) if r["analysis"] == analysis]
    body = []
    for c in comparisons.ALL:
        cells = []
        for r in (r for r in res if r["term"] == c["label"]):
            if analysis == "beta_permanova":
                cells.append([f'<td>{METRIC[r["metric"]]}</td>', f'<td class="n">{p_(r["p_raw"])}</td>',
                              f'<td class="n">{q_(r["p_BH"])}</td>', f'<td>{chip(r["p_BH"], r["p_raw"])}</td>',
                              f'<td class="n">{float(r["effect"]) * 100:.0f}%</td>'])
            else:
                tighter = ""
                if c["key"] != "interaction":
                    tighter = GROUP_NAME[c["treat"]] if float(r["effect"]) < 0 else GROUP_NAME[c["ref"]]
                cells.append([f'<td>{METRIC[r["metric"]]}</td>', f"<td>{tighter}</td>",
                              f'<td class="n">{p_(r["p_raw"])}</td>', f'<td class="n">{q_(r["p_BH"])}</td>',
                              "<td>" + ('<span class="chip warn">spread differs</span>' if float(r["p_BH"]) < ALPHA
                                        else '<span class="chip plain">equal spread</span>') + "</td>"])
        body.append((cmp_cell(c), cells))
    if analysis == "beta_permanova":
        head = ["<th>Comparison</th>", "<th>Metric</th>", '<th class="n">raw p</th>',
                '<th class="n">q (pass &lt; 0.05)</th>', "<th>Result</th>", '<th class="n">R²</th>']
    else:
        head = ["<th>Comparison</th>", "<th>Metric</th>", "<th>Tighter group</th>", '<th class="n">raw p</th>',
                '<th class="n">q (pass &lt; 0.05)</th>', "<th>Result</th>"]
    return grouped(body, head)


def pct(x):
    x = float(x)
    return f"{x:.2g}%" if x < 1 else f"{x:.1f}%"


def sz():
    z = read(os.path.join(TAB, "presence_factorial_Greengenes2_structural_zeros.tsv"))
    out = ['<div class="scroll">', '<table class="long pic">',
           "<thead><tr><th>Comparison</th><th class=\"n\">Taxa</th><th class=\"n\">Absent from first / second</th>"
           "<th class=\"n\">In ≥ half of the other group</th><th class=\"n\">Share of reads where present</th></tr></thead>",
           "<tbody>"]
    for c in comparisons.PAIRS:
        d = [r for r in z if r["contrast"] == c["label"]]
        a_ref = sum(r["absent_from"] == c["ref"] for r in d)
        a_trt = sum(r["absent_from"] == c["treat"] for r in d)
        half = sum(2 * int(r["n_present"]) >= int(r["n_group"]) for r in d)
        meds = [float(r["carrier_median_pct"]) for r in d]
        rng = f"{pct(min(meds))[:-1]}–{pct(max(meds))}" if meds else "—"
        out.append(f'<tr class="grp"><td class="term q">{cmp_cell(c)}</td><td class="n">{len(d)}</td>'
                   f'<td class="n">{a_ref} / {a_trt}</td><td class="n">{half}</td><td class="n">{rng}</td></tr>')
    out += ["</tbody></table>", "</div>"]
    return "\n".join(out)


def signed(x):
    return f"{x:+.2f}".replace("-", "−")


def maaslin3():
    rows = read(os.path.join(TAB, "maaslin3", "MaAsLin3_factorial_Greengenes2_min4_median_rows.tsv"))
    summ = {r["row"]: r for r in read(os.path.join(TAB, "maaslin3", "MaAsLin3_factorial_Greengenes2_min4_median_rows_summary.tsv"))}
    out = ['<div class="scroll">', '<table class="long">',
           "<thead><tr><th>Comparison</th><th class=\"n\">Taxa tested</th><th class=\"n\">Calls (robust)</th>"
           "<th class=\"n\">Up / down (log2)</th><th class=\"n\">min q</th><th class=\"n\">Typical taxon</th>"
           "<th>Status</th></tr></thead>", "<tbody>"]
    for c in comparisons.ALL:
        s = summ[c["label"]]
        ab = [r for r in rows if r["row"] == c["label"] and r["model"] == "abundance" and r["p"] != "NA"]
        calls = [r for r in ab if float(r["q"]) < ALPHA]
        up = [float(r["coef"]) for r in calls if float(r["coef"]) > 0]
        dn = [float(r["coef"]) for r in calls if float(r["coef"]) < 0]
        updn = "—" if not calls else f'{signed(max(up)) if up else "—"} / {signed(min(dn)) if dn else "—"}'
        minq = q_(min(float(r["q"]) for r in ab)) if calls else "—"
        rob = int(s["abund_robust"])
        status = ('<span class="chip ok">robust</span>' if rob else '<span class="chip warn">not robust</span>'
                  if calls else '<span class="chip warn">below threshold</span>')
        out.append(f'<tr class="grp"><td class="term q">{cmp_cell(c)}</td><td class="n">{s["abund_fitted"]}</td>'
                   f'<td class="n">{len(calls)} ({rob})</td><td class="n">{updn}</td><td class="n">{minq}</td>'
                   f'<td class="n">{signed(float(s["median_share_shift"]))}</td><td>{status}</td></tr>')
    out += ["</tbody></table>", "</div>"]
    return "\n".join(out)


DBNAME = {"MetaCyc": "MetaCyc pathways", "KO": "KEGG orthologs (KO)", "EC": "Enzymes (EC)"}


def picrust2_perm():
    res = read(os.path.join(TAB, "PICRUSt2_permanova.tsv"))
    body = []
    for c in comparisons.ALL:
        cells = []
        for lv in ("MetaCyc", "KO", "EC"):
            pm = next(r for r in res if r["level"] == lv and r["term"] == c["label"] and r["analysis"].startswith("permanova"))
            pd_ = next(r for r in res if r["level"] == lv and r["term"] == c["label"] and r["analysis"].startswith("permdisp"))
            cells.append([f"<td>{DBNAME[lv]}</td>", f'<td class="n">{float(pm["effect"]) * 100:.1f}%</td>',
                          f'<td class="n">{p_(pm["p"])}</td>', f'<td class="n">{p_(pd_["p"])}</td>'])
        body.append((cmp_cell(c), cells))
    return grouped(body, ["<th>Comparison</th>", "<th>Database</th>", '<th class="n">PERMANOVA R²</th>',
                          '<th class="n">raw p</th>', '<th class="n">PERMDISP raw p</th>'])


def picrust2_ma(level):
    rows = read(os.path.join(TAB, f"PICRUSt2_{level}_maaslin3_rows.tsv"))
    summ = {r["row"]: r for r in read(os.path.join(TAB, f"PICRUSt2_{level}_maaslin3_rows_summary.tsv"))}
    out = ['<div class="scroll">', '<table class="long pic">',
           "<thead><tr><th>Comparison</th><th class=\"n\">Tested</th><th class=\"n\">Raw p &lt; 0.05 (chance)</th>"
           "<th class=\"n\">Lower / higher</th><th class=\"n\">Calls q &lt; 0.05 (robust)</th>"
           "<th class=\"n\">Typical shift (log2)</th></tr></thead>", "<tbody>"]
    for c in comparisons.ALL:
        s = summ[c["label"]]
        ab = [r for r in rows if r["row"] == c["label"] and r["model"] == "abundance" and r["p"] != "NA"]
        nom = [r for r in ab if float(r["p"]) < ALPHA]
        lo = sum(float(r["coef"]) < 0 for r in nom)
        n = int(s["abund_fitted"])
        out.append(f'<tr class="grp"><td class="term q">{cmp_cell(c)}</td><td class="n">{n:,}</td>'
                   f'<td class="n">{len(nom):,} ({round(n * ALPHA):,})</td><td class="n">{lo:,} / {len(nom) - lo:,}</td>'
                   f'<td class="n">{s["abund_calls"]} ({s["abund_robust"]})</td>'
                   f'<td class="n">{signed(float(s["median_share_shift"]))}</td></tr>')
    out += ["</tbody></table>", "</div>"]
    return "\n".join(out)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else ""
    if what == "alpha":
        print(alpha())
    elif what == "permanova":
        print(beta("beta_permanova"))
    elif what == "permdisp":
        print(beta("beta_dispersion"))
    elif what == "sz":
        print(sz())
    elif what == "maaslin3":
        print(maaslin3())
    elif what == "picrust2_perm":
        print(picrust2_perm())
    elif what.startswith("picrust2_"):
        print(picrust2_ma(what.split("_", 1)[1]))
    else:
        raise SystemExit(__doc__)
