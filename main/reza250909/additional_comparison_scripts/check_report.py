#!/usr/bin/env python3
"""Check comparison-Diet-x-Radiation-factorial/report.html against its tables.

Every figure the page references must exist and be non-empty, and each number
below is recomputed from its table and must appear in the report as formatted,
in its own table row where it has one. Exits non-zero listing every miss.

Ported from tisha251224/additional_comparison_scripts/check_report.py.

Usage, inside the qiime2 container:
    python3 check_report.py
"""
import math
import os
import re
import sys

import biom
import numpy as np
from scipy.stats import fisher_exact
import pandas as pd

import structural_zeros as sz
from structural_zeros import collapse

THIS_DIR = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(THIS_DIR), "comparison-Diet-x-Radiation-factorial")
TAB = os.path.join(OUT, "tables")
LN2 = np.log(2)
PRE = "presence_factorial_Greengenes2"   # structural_zeros.py outputs

html = open(os.path.join(OUT, "report.html")).read()
text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))
misses = []


def expect(value, why):
    if value not in text:
        misses.append(f"{why}: '{value}' not in report")


def sig2(v):
    """Two significant figures, trailing zero kept: 0.0302 -> '0.030'."""
    return f"{v:.{max(0, 1 - math.floor(math.log10(abs(v))))}f}"


def cells(row_html):
    return [re.sub(r"<[^>]+>", "", c).strip() for c in re.findall(r"<td[^>]*>(.*?)</td>", row_html)]


def mfmt(v):
    """Signed to two decimals with a real minus: -1.3 -> '−1.30'."""
    return f"{v:+.2f}".replace("-", "−")


def qfmt(v):
    return sig2(v) if v >= 0.01 else f"{v:.1e}"


WORDS = ["no", "one", "two", "three", "four", "five", "six", "seven", "eight", "nine"]


def table_rows(after):
    """The <tr> rows of the first table following the heading text `after`."""
    i = html.index(after)
    body = html[html.index("<tbody>", i):html.index("</tbody>", i)]
    return [cells(r) for r in re.findall(r"<tr[^>]*>(.*?)</tr>", body, re.S)]


# ---- figures ----
for src in set(re.findall(r'src="([^"]+)"', html)):
    path = os.path.join(OUT, src)
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        misses.append(f"figure missing or empty: {src}")
n_fig = len(set(re.findall(r'src="(figures/[^"]+\.png)"', html)))
expect(f"{n_fig} figures, PNG and SVG", "figure count")

# ---- design ----
meta = pd.read_csv(os.path.join(OUT, "metadata_factorial.tsv"), sep="\t")
expect(f"Samples {len(meta)}", "sample count")
per_cell = meta.groupby(["Diet", "Radiation"]).size()
if per_cell.nunique() != 1:
    misses.append(f"design is not balanced: {per_cell.to_dict()}")
expect(f"n = {per_cell.iloc[0]} mice", "per-cell n")

# ---- generated tables: each must appear verbatim, as report_tables.py builds it from the tables ----
import comparisons  # noqa: E402
import report_tables  # noqa: E402
for _w, _f in (("alpha", report_tables.alpha), ("PERMANOVA", lambda: report_tables.beta("beta_permanova")),
               ("PERMDISP", lambda: report_tables.beta("beta_dispersion")), ("structural zeros", report_tables.sz),
               ("MaAsLin3", report_tables.maaslin3), ("PICRUSt2 whole profile", report_tables.picrust2_perm),
               *((f"PICRUSt2 {lv}", (lambda lv=lv: report_tables.picrust2_ma(lv))) for lv in ("MetaCyc", "KO", "EC"))):
    if _f() not in html:
        misses.append(f"{_w} table differs from report_tables.py (rebuild it from the tables)")
for _c in comparisons.ALL:
    expect(f"{_c['label']} {_c['description']}", f"comparison {_c['label']} named with its description")

# ---- diversity: numbers the prose quotes ----
div = pd.read_csv(os.path.join(TAB, "diversity_factorial.tsv"), sep="\t")
D = lambda an, m, t: div[(div.analysis == an) & (div.metric == m) & (div.term == t)].iloc[0]
IRS, CSI, CI, CS, INX = "IR vs SCFA+IR", "Ctrl vs SCFA+IR", "Ctrl vs IR", "Ctrl vs SCFA", "Interaction"
alpha = div[div.analysis == "alpha"]
av = pd.read_csv(os.path.join(TAB, "diversity_alpha_values.tsv"), sep="\t", keep_default_na=False, na_values=[""])
_g = meta.set_index(meta.columns[0]).Group
av["Group"] = av.sampleid.map(_g)
gm = av.groupby(["metric", "Group"]).value.mean()
expect(f"Chao1 ({gm['chao1', 'IR']:.0f} → {gm['chao1', 'SCFAs+IR']:.0f}, raw p = {sig2(D('alpha', 'chao1', IRS).p_raw)})", "alpha Chao1 IR vs SCFA+IR")
expect(f"Faith PD ({gm['faith_pd', 'IR']:,.0f} → {gm['faith_pd', 'SCFAs+IR']:,.0f}, raw p = {sig2(D('alpha', 'faith_pd', IRS).p_raw)})", "alpha Faith IR vs SCFA+IR")
expect(f"Shannon (raw p = {sig2(D('alpha', 'shannon', IRS).p_raw)})", "alpha Shannon IR vs SCFA+IR")
_q = {sig2(D("alpha", m, IRS).p_BH) for m in ("chao1", "faith_pd")}
if len(_q) != 1:
    misses.append("alpha: Chao1 and Faith PD IR vs SCFA+IR q differ; the text gives one q for both")
expect(f"q = {_q.pop()}", "alpha IR vs SCFA+IR q")
expect(f"(smallest q {sig2(alpha[alpha.term == CSI].p_BH.min())})", "alpha Ctrl vs SCFA+IR smallest q")
expect(f"q ≥ {math.floor(alpha[alpha.term.isin([CI, CS])].p_BH.min() * 100) / 100:.2f})", "alpha single treatments q")
expect(f"(Faith PD raw p = {sig2(D('alpha', 'faith_pd', INX).p_raw)}, Chao1 {sig2(D('alpha', 'chao1', INX).p_raw)}; q = {sig2(D('alpha', 'faith_pd', INX).p_BH)})",
       "alpha interaction")
_i0 = lambda v: f"{v:+.0f}".replace("-", "−")
expect(f"(Chao1 {_i0(D('alpha', 'chao1', IRS).effect)}, Faith PD {_i0(D('alpha', 'faith_pd', IRS).effect)})", "alpha finding effects")
if alpha.p_BH.min() < 0.05:
    misses.append("alpha: a comparison passes, but the text says none does")
sh = alpha.groupby("metric").resid_normal_p.first()
expect(f"Shapiro p = {sh['simpson']:.1g} and {sh['evenness']:.2g}", "Shapiro p")

perm = div[div.analysis == "beta_permanova"]
P = lambda m, t: D("beta_permanova", m, t)
expect(f"Jaccard (q = {sig2(P('jaccard', IRS).p_BH)}, R² {P('jaccard', IRS).effect * 100:.0f}%)", "PERMANOVA IR vs SCFA+IR Jaccard")
expect(f"Bray-Curtis (q = {sig2(P('bray_curtis', IRS).p_BH)}, R² {P('bray_curtis', IRS).effect * 100:.0f}%)", "PERMANOVA IR vs SCFA+IR Bray")
expect(f"(q = {sig2(P('weighted_unifrac', IRS).p_BH)} and {sig2(P('unweighted_unifrac', IRS).p_BH)}; R² {P('weighted_unifrac', IRS).effect * 100:.0f}% on weighted UniFrac",
       "PERMANOVA IR vs SCFA+IR UniFrac")
if set(perm[perm.p_BH < 0.05].apply(lambda r: (r.term, r.metric), axis=1)) != {(IRS, "jaccard"), (IRS, "bray_curtis")}:
    misses.append("PERMANOVA: the passing tests are not exactly IR vs SCFA+IR on Jaccard and Bray-Curtis")
_c = perm[perm.term == CSI]
expect(f"(raw p {sig2(_c.p_raw.min())}–{sig2(_c.p_raw.max())}, q = {sig2(_c.p_BH.min())})", "PERMANOVA Ctrl vs SCFA+IR")
expect(f"R² of {_c.effect.min() * 100:.0f}–{_c.effect.max() * 100:.0f}%", "PERMANOVA Ctrl vs SCFA+IR R2")
if perm[perm.term == CI].p_BH.round(2).nunique() != 1:
    misses.append("PERMANOVA Ctrl vs IR: q differs across metrics, the text gives one")
expect(f"Ctrl vs IR q = {sig2(perm[perm.term == CI].p_BH.min())} on every metric", "PERMANOVA Ctrl vs IR")
expect(f"Ctrl vs SCFA smallest q {sig2(perm[perm.term == CS].p_BH.min())}", "PERMANOVA Ctrl vs SCFA")
expect(f"(raw p = {sig2(P('bray_curtis', INX).p_raw)} and {sig2(P('unweighted_unifrac', INX).p_raw)}, q = {sig2(P('bray_curtis', INX).p_BH)})",
       "PERMANOVA interaction")
_r = lambda t: perm[perm.term == t].effect * 100
expect(f"IR vs SCFA+IR explains the most, {_r(IRS).min():.0f}–{_r(IRS).max():.0f}%; the interaction {_r(INX).min():.0f}–{_r(INX).max():.0f}%", "R2 caption")
expect(f"each explains {pd.concat([_r(CI), _r(CS)]).min():.0f}–{pd.concat([_r(CI), _r(CS)]).max():.0f}%", "R2 single treatments")
disp = div[div.analysis == "beta_dispersion"]
expect(f"(q ≥ {math.floor(disp.p_BH.min() * 100) / 100:.2f})", "PERMDISP smallest q")
if disp.p_BH.min() < 0.05:
    misses.append("PERMDISP: a comparison differs in spread, but the text says none does")
_i = disp[disp.term == IRS]
if not (_i.effect < 0).all():
    misses.append("PERMDISP: SCFA+IR is not tighter than IR on every metric, as the text says")
expect(f"most on Jaccard (raw p = {sig2(D('beta_dispersion', 'jaccard', IRS).p_raw)}) and weighted UniFrac (raw p = {sig2(D('beta_dispersion', 'weighted_unifrac', IRS).p_raw)})",
       "PERMDISP IR vs SCFA+IR")
expect(f"(Ctrl vs IR, raw p = {sig2(D('beta_dispersion', 'unweighted_unifrac', CI).p_raw)}, q = {sig2(D('beta_dispersion', 'unweighted_unifrac', CI).p_BH)})",
       "PERMDISP Ctrl vs IR")

# ---- differential abundance (MaAsLin3: run_maaslin3_rows.R) ----
seen_all, untestable = sz.taxon_lists()
MA = pd.read_csv(os.path.join(TAB, "maaslin3", "MaAsLin3_factorial_Greengenes2_min4_median_rows.tsv"), sep="\t",
                 keep_default_na=False, na_values=["NA"])
for _c in ("call", "robust"):
    MA[_c] = MA[_c].astype(str).str.upper().eq("TRUE")
ab = MA[(MA.model == "abundance") & MA.p.notna()]
pr = MA[(MA.model == "prevalence") & MA.p.notna()]
INT = INX
_ver = pd.read_csv(os.path.join(TAB, "maaslin3", "MaAsLin3_factorial_Greengenes2_median_check_verdict.tsv"), sep="\t")
if not _ver["pass"].astype(str).str.upper().eq("TRUE").all() or list(_ver.row) != comparisons.LABELS:
    misses.append("the text says the median check passes in all five comparisons; the verdict file disagrees")
_cc = ["n_Control_None", "n_Control_IR", "n_SCFAs_None", "n_SCFAs_IR"]
expect(f"MaAsLin3 is given the {len(seen_all) + len(untestable)} taxa seen in at least 4 of the 32", "taxa given to MaAsLin3")
expect(f"{len(seen_all)} of them are seen in at least one mouse of every group", "seen-in-every-group count")
_nfit = ab.groupby("row").size()
expect(f"{_nfit[CI]} taxa for Ctrl vs IR, {_nfit[CS]} for Ctrl vs SCFA, {_nfit[CSI]} for Ctrl vs SCFA+IR and {_nfit[IRS]} for "
       f"IR vs SCFA+IR, and {_nfit[INT]} for the interaction", "taxa tested per comparison")
_p0 = MA[(MA.model == "prevalence") & (MA.row == INT)]
if _nfit[INT] != int((_p0[_cc] >= 2).all(axis=1).sum()):
    misses.append("interaction: tested taxa are not exactly those with 2 carriers in every group")
expect(f"The other {len(untestable)} taxa are missing from at least one whole group", "untestable count")
cells_un = [c for c in untestable.columns if "(n=" in c]
absent = untestable[cells_un].eq(0)
one = absent.sum(axis=1) == 1
for g in ("SCFAs+IR", "Control", "SCFAs", "IR"):
    col = next(c for c in cells_un if c.startswith(f"{g} (n="))
    k = int((one & absent[col]).sum())
    expect(f"{k} are missing only from {g}" if g == "SCFAs+IR" else f"{k} only from {g}", f"untestable missing only from {g}")
expect(f"the other {int((absent.sum(axis=1) == 2).sum())} are missing from two groups", "untestable two-group count")
shares = pd.read_csv(os.path.join(TAB, f"{PRE}_untestable_shares.tsv"), sep="\t")
expect(f"{shares.untestable_pct.mean():.2f}% of an average mouse's reads", "untestable mean share")
rod = untestable.taxon[untestable.taxon.str.contains("rodentium")].iloc[0]
counts = biom.load_table(os.path.join(os.path.dirname(OUT), "tables", "study-seqs.biom")).to_dataframe(dense=True)
tax = pd.read_csv(os.path.join(os.path.dirname(OUT), "tables", "exported-taxonomy", "Greengenes2_taxonomy.tsv"),
                  sep="\t", index_col=0)["Taxon"]
has_rod = collapse(counts, tax).loc[rod] > 0
prefixes = sorted({m.split(".")[0] for m in has_rod.index[has_rod]})
whole = all(has_rod[[m for m in has_rod.index if m.split(".")[0] == p]].all() for p in prefixes)
if prefixes != ["N4", "N5", "N6"] or not whole:
    misses.append(f"rodentium presence is not exactly every N4, N5 and N6 mouse: {sorted(has_rod.index[has_rod])}")
expect(f"up to {shares.top_taxon_pct[shares.top_taxon == rod].max():.1f}% of a mouse's reads, is in "
       f"{int(untestable.set_index('taxon').loc[rod, 'n_samples'])} mice", "rodentium share and prevalence")
fl = shares.loc[shares.top_taxon_pct.idxmax()]
expect(f"reaches {fl.top_taxon_pct:.1f}% in {fl.sampleid}", "flavefaciens peak")

# Calls named in the text, with group shares from the counts MaAsLin3 fitted.
_calls = ab[ab.call]
expect(f"{WORDS[len(_calls)].capitalize()} calls on {WORDS[_calls.feature.nunique()]} taxa", "call count")
if not (_calls[_cc].min(axis=1) == 8).all():
    misses.append("the text says both called taxa are carried by all 32 mice")
_cnt = pd.read_csv(os.path.join(TAB, "maaslin3", "counts_Greengenes2.tsv"), sep="\t", index_col=0)
_mm = pd.read_csv(os.path.join(TAB, "maaslin3", "metadata.tsv"), sep="\t", index_col=0, keep_default_na=False)
_sh = (_cnt.div(_cnt.sum(axis=1), axis=0) * 100).groupby(_mm.Group).mean()
_feat = lambda k: MA.feature[MA.taxon.str.rstrip("; _s").str.endswith(k)].iloc[0]
_dun, _uba = _feat("g__Duncaniella"), _feat("g__UBA3263")
_co = lambda f, row: ab[(ab.feature == f) & (ab.row == row)].iloc[0]
if set(_calls.feature[_calls.robust]) != {_dun} or set(_calls.feature) != {_dun, _uba}:
    misses.append(f"calls differ from the text (Duncaniella robust, UBA3263 not): {sorted(set(_calls.feature))}")
if set(_calls[_calls.feature == _dun].row) != {CI, IRS, INT} or not _calls[_calls.feature == _dun].robust.all():
    misses.append("Duncaniella is not robust in exactly Ctrl vs IR, IR vs SCFA+IR and the interaction")
_p1 = lambda v: f"{v:.1f}%"
expect(f"from {_p1(_sh.loc['Control', _dun])} of reads on average to {_p1(_sh.loc['IR', _dun])} (Ctrl vs IR, {mfmt(_co(_dun, CI).coef)} log2)",
       "Duncaniella standard of care")
expect(f"SCFA+IR mice carry {_p1(_sh.loc['SCFAs+IR', _dun])}, more than IR mice (IR vs SCFA+IR, {mfmt(_co(_dun, IRS).coef)})", "Duncaniella combination")
expect(f"its interaction passes ({mfmt(_co(_dun, INT).coef)})", "Duncaniella interaction")
expect(f"leaves it at {_p1(_sh.loc['SCFAs', _dun])}", "Duncaniella SCFA")
expect(f"{_p1(_sh.loc['SCFAs+IR', _uba])} of reads against {_p1(_sh.loc['IR', _uba])} in IR ({mfmt(_co(_uba, IRS).coef)}), "
       f"but the call holds in only {_co(_uba, IRS).loo_holds_in} of the 32 refits", "UBA3263")
_nom = lambda r: int((ab[ab.row == r].p < 0.05).sum())
expect(f"(Ctrl vs SCFA: {_nom(CS)} of {_nfit[CS]} at raw p &lt; 0.05, fewer than the {0.05 * _nfit[CS]:.1f} chance gives)", "Ctrl vs SCFA nominal")
expect(f"(Ctrl vs SCFA+IR: {_nom(CSI)} of {_nfit[CSI]}, against {0.05 * _nfit[CSI]:.1f})", "Ctrl vs SCFA+IR nominal")
expect(f"In the interaction {_nom(INT)} of {_nfit[INT]} taxa have raw p &lt; 0.05, where chance gives about {round(0.05 * _nfit[INT])}",
       "interaction nominal")
if pr.call.any():
    misses.append("the text says the presence model gives no call; it gives some")
expect(f"The presence model gives no call in any comparison (smallest q {sig2(pr.q.min())})", "presence model")
_med = ab.groupby("row").coef.median()
expect(f"({mfmt(_med.min())} to {mfmt(_med.max())} log2)", "typical taxon range")
expect(f"Of the {_nfit[INT]} taxa, {_nom(INT)} have raw p &lt; 0.05 (hollow), where about {round(0.05 * _nfit[INT])} would be expected",
       "forest nominal")
expect(f"at {mfmt(_co(_dun, INT).coef)} log2 (q = {qfmt(_co(_dun, INT).q)})", "forest Duncaniella")
expect(f"The test is against the median taxon ({mfmt(_med[INT])} log2)", "forest median")
_gp = lambda t: not [p.strip() for p in t.split(";") if p.strip() and not p.strip().endswith("__")][-1].startswith("s__")
expect(f"limited to the {int(ab[ab.row == INT].taxon.map(_gp).sum())} taxa named no further than genus", "genus-level forest count")
_sparse = len(seen_all) - _nfit[INT]
expect(f"The {len(untestable)} taxa absent from at least one whole group, and the {_sparse} in fewer than 2 mice of a group",
       "forest scope")
for _w, _why in ((f"(Ctrl vs IR, {mfmt(_co(_dun, CI).coef)} log2, q = {qfmt(_co(_dun, CI).q)})", "finding Duncaniella IR"),
                 (f"(IR vs SCFA+IR, +{_co(_dun, IRS).coef:.2f}, q = {qfmt(_co(_dun, IRS).q)})", "finding Duncaniella combination"),
                 (f"(+{_co(_dun, INT).coef:.2f} log2, q = {qfmt(_co(_dun, INT).q)})", "finding Duncaniella interaction"),
                 (f"{_nom(INT)} of {_nfit[INT]} taxa have a nominal interaction where about {round(0.05 * _nfit[INT])}", "DA finding nominal"),
                 (f"Ctrl vs SCFA has {_nom(CS)} of {_nfit[CS]} taxa at raw p &lt; 0.05 and Ctrl vs SCFA+IR {_nom(CSI)} of {_nfit[CSI]}",
                  "DA finding no call")):
    expect(_w, _why)
for _bad in ("ANCOM", "ALDEx3", "sensitivity check", "LinDA"):
    if _bad in html:
        misses.append(f"the report mentions {_bad}, which it does not use")

# ---- structural zeros: presence prose and figures ----
import check_structural_zeros  # noqa: E402

sz_miss, szdf = check_structural_zeros.check(html, text)
misses += sz_miss
_n = lambda lab, g: int((szdf[szdf.contrast == lab].absent_from == g).sum())
expect(f"{_n(IRS, 'SCFAs+IR')} of the {len(szdf[szdf.contrast == IRS])} against IR and {_n(CSI, 'SCFAs+IR')} of the "
       f"{len(szdf[szdf.contrast == CSI])} against untreated mice are taxa missing from SCFA+IR", "SZ direction combination")
expect(f"{_n(CI, 'Control')} of the {len(szdf[szdf.contrast == CI])} between untreated and IR mice are missing from the untreated ones",
       "SZ direction Ctrl vs IR")
expect(f"{len(szdf[szdf.contrast == CS])} and {len(szdf[szdf.contrast == CSI])} taxa are missing from one group or the other",
       "finding SZ counts")
ht_miss, n_ht = check_structural_zeros.check_heattrees(html, OUT)
misses += ht_miss
if n_ht != 10:
    misses.append(f"{n_ht} heat-tree views, expected 10 (4 pairs and the interaction, x species and genus)")
_nt, _nu = len(seen_all), len(untestable)
expect(f"Every taxon of this section, the {_nt} seen in every group and the {_nu} structural zeros", "dot map scope")
_bc = pd.read_csv(os.path.join(TAB, f"{PRE}_presence_by_cell.tsv"), sep="\t", keep_default_na=False)
_bc = {(r[0], r[1]): r.taxa_present for r in _bc.itertuples(index=False)}
for _a, _b in ((("Control", "None"), ("Control", "IR")), (("SCFAs", "None"), ("SCFAs", "IR"))):
    expect(f"{_bc[_a]:.1f} to {_bc[_b]:.1f}", f"taxa per mouse {_a}->{_b}")
_un = untestable.set_index("taxon"); _cc2 = [c for c in _un.columns if "(n=" in c]
_cell = lambda k: {c.split(" (")[0]: int(_un.loc[[t for t in _un.index if t.endswith(k)][0], c]) for c in _cc2}
if _cell("flavefaciens_B") != {"Control": 4, "SCFAs": 0, "IR": 0, "SCFAs+IR": 4}:
    misses.append(f"R. flavefaciens_B presence differs from the text: {_cell('flavefaciens_B')}")
if _cell("g__COE1;s__") != {"Control": 0, "SCFAs": 3, "IR": 5, "SCFAs+IR": 0}:
    misses.append(f"genus COE1 presence differs from the text: {_cell('g__COE1;s__')}")
if any((_un[_cc2].values == 0).any(axis=1) & (_un[_cc2].values == 8).any(axis=1)):
    misses.append("the text says no taxon is in every mouse of one group and none of another; one is")
expect("No taxon is in every mouse of one group and in none of the other", "no complete separation")


# ---- PICRUSt2 (run_picrust2.sh, picrust2_permanova.R, run_picrust2_maaslin3.R, plot_picrust2_targets.py):
# check_picrust2.py; the LinDA-era block is kept in the scratchpad as reza_check_report_linda.py ----
import check_picrust2  # noqa: E402
_pm_miss, _ko_nom, _ko_ch = check_picrust2.check(html)
misses += _pm_miss
if "LinDA" in html:
    misses.append("the report mentions LinDA, which it does not use")

# ---- presence dot map (plot_presence_dots_factorial.py): first panel of Both together ----
_un = untestable
_ntest = len(seen_all)
_cells = {g: next(c for c in _un.columns if c.startswith(f"{g} (n=")) for g in ("Control", "IR", "SCFAs", "SCFAs+IR")}
for _gp in (False, True):
    _stem = f"{PRE}{'_gplus' if _gp else ''}_presence_dots"
    _sd = pd.read_csv(os.path.join(OUT, "figures", f"{_stem}.tsv"), sep="\t").iloc[0]
    _u = _un[[not _t.split(";")[-1].strip()[3:] or not _t.split(";")[-1].strip().startswith("s__") for _t in _un.taxon]] if _gp else _un
    _want = {f"absent_{g}": int((_u[c] == 0).sum()) for g, c in _cells.items()}
    _want["structural_zeros"] = len(_u)
    if not _gp:
        _want["taxa"] = _ntest + len(_un)
    for _k, _v in _want.items():
        if int(_sd[_k]) != _v:
            misses.append(f"{_stem}: sidecar {_k} = {_sd[_k]}, recounted {_v}")
    if f'src="figures/{_stem}.png"' not in html:
        misses.append(f"{_stem}: not in the report")
        continue
    # rindex: the DA panel, not its Main figures copy.
    _cap = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html[html.rindex(f'src="figures/{_stem}.png"'):].split("</figcaption>")[0]))
    if _gp:
        _w = [f"for the {int(_sd.taxa)} taxa named no further than genus; {int(_sd.structural_zeros)} of them are structural zeros"]
    else:
        _gaps = sorted(((int(_sd[f"absent_{g}"]), g) for g in _cells), reverse=True)
        _w = [f"the {_ntest} seen in every group and the {int(_sd.structural_zeros)} structural zeros: {int(_sd.taxa)} in all",
              "no dot in that column: " + ", ".join(f"{n} in {g}" for n, g in _gaps[:-1]) + f" and {_gaps[-1][0]} in {_gaps[-1][1]}"]
    for _x in _w:
        if _x not in _cap:
            misses.append(f"{_stem}: caption lacks '{_x}'")
if ">Both together</h3>" in html:
    misses.append("the DA section has no 'Both together' part any more")
if "_untestable_heatmap.png" in html:
    misses.append("the per-mouse structural-zero heatmap is still in the report")

# ---- community composition: group means of the species that differ most, shares only ----
_c = counts.loc[counts.index.intersection(tax.index)]
_paths = tax.loc[_c.index].map(lambda t: ";".join([p for p in (x.strip() for x in t.split(";")) if p][:7]))
_c = _c.groupby(_paths).sum()
_meta = pd.read_csv(os.path.join(os.path.dirname(OUT), "metadata.tsv"), sep="\t", index_col=0)
_c = _c[_meta.index.intersection(_c.columns)]
_rel = _c / _c.sum() * 100
_G = ["Control", "SCFAs", "IR", "SCFAs+IR"]
_mean = pd.DataFrame({g: _rel.loc[:, _meta.loc[_rel.columns, "Group"] == g].mean(axis=1) for g in _G})
_mean = _mean[~_mean.index.str.endswith("g__;s__")]
_top = (_mean.max(axis=1) - _mean.min(axis=1)).sort_values(ascending=False).index[:12]
_cs = html[html.index("<h2>Community composition</h2>"):html.index("</section>", html.index("<h2>Community composition</h2>"))]
_rows = re.findall(r"<tr><td>.*?</tr>", _cs)
if len(_rows) != 12:
    misses.append(f"composition table has {len(_rows)} rows, expected 12")
for _r, _t in zip(_rows, _top):
    _want = [("&lt;0.1%" if v < 0.05 else f"{v:.1f}%") for v in _mean.loc[_t, _G]]
    _got = re.findall(r'<td class="n">(.*?)</td>', _r)
    if _got != _want:
        misses.append(f"composition row {_t.split(';')[-1]}: report {_got}, tables {_want}")
_ext = sum(_mean.loc[t, _G].idxmax() == "SCFAs+IR" or _mean.loc[t, _G].idxmin() == "SCFAs+IR" for t in _top)
expect(f"Irradiated SCFAs mice are the extreme group for {_ext} of the 12", "composition extremes")
expect(f"extreme group for {_ext} of the 12 species that differ most", "summary composition extremes")
if re.search(r"\bq\b|\bq =|raw p", re.sub(r"<[^>]+>", " ", _cs)):
    misses.append("Community composition quotes a test result; it precedes the DA methods")

# Composition bars: one toggled view per rank, Kingdom to Species, Genus shown by default.
for _rk in ("Kingdom", "Phylum", "Class", "Order", "Family", "Genus", "Species"):
    _v = f"rk-{_rk[0].lower()}"
    if (f'<div class="view {_v}">' not in _cs or f'taxa_factorial_Greengenes2_{_rk}_groups.png' not in _cs
            or f'value="{_v}"' not in _cs or f'.view.{_v}{{display:block}}' not in html):
        misses.append(f"composition rank panel: {_rk} view missing or not wired")
if 'value="rk-g" checked' not in _cs:
    misses.append("composition rank panel: Genus is not the default view")

# ---- Summary: every number it quotes is one the sections above state ----
_sum = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html[html.index("<h2>Summary</h2>"):]))
_body = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html[:html.index("<h2>Summary</h2>")]))
_q = lambda m, t: sig2(D("beta_permanova", m, t).p_BH)
# (phrase in the Summary, phrase in the section it comes from)
for _n, _m in ((f"q = {_q('jaccard', IRS)} and {_q('bray_curtis', IRS)}", f"Jaccard (q = {_q('jaccard', IRS)}"),
               (f"q = {_q('jaccard', IRS)} and {_q('bray_curtis', IRS)}", f"Bray-Curtis (q = {_q('bray_curtis', IRS)}"),
               (f"q = {sig2(D('alpha', 'chao1', IRS).p_BH)}", f"q = {sig2(D('alpha', 'chao1', IRS).p_BH)}"),
               (f"q = {_q('jaccard', CSI)}", f"q = {_q('jaccard', CSI)}"), (f"q = {_q('bray_curtis', INX)}", f"q = {_q('bray_curtis', INX)}"),
               (f"smallest q {sig2(perm[perm.term == CS].p_BH.min())}", f"smallest q {sig2(perm[perm.term == CS].p_BH.min())}"),
               (f"{mfmt(_co(_dun, CI).coef)} log2", f"{mfmt(_co(_dun, CI).coef)} log2"),
               (f"+{_co(_dun, IRS).coef:.2f}", f"+{_co(_dun, IRS).coef:.2f}"), (f"+{_co(_dun, INT).coef:.2f}", f"+{_co(_dun, INT).coef:.2f}"),
               (f"{_ko_nom:,} KOs at raw p &lt; 0.05 against about {_ko_ch}", f"{_ko_nom:,} KOs"),
               (f"{_ko_nom:,} KOs at raw p &lt; 0.05, where chance would give about {_ko_ch}", f"{_ko_ch} and"),
               ("64.0 to 56.4", "64.0 to 56.4"), ("69.5 to 74.1", "69.5 to 74.1"), ("3.0%", "3.0%"),
               (f"{_co(_uba, IRS).loo_holds_in} of the 32 refits", f"{_co(_uba, IRS).loo_holds_in} of the 32 refits"),
               (f"q = {qfmt(_co(_dun, INT).q)}", f"q = {qfmt(_co(_dun, INT).q)}")):
    if _n not in _sum:
        misses.append(f"Summary: '{_n}' missing")
    if _m not in _body:
        misses.append(f"Summary quotes '{_m}', which no section above states")
expect(f"irradiated SCFAs mice are the extreme group for {_ext} of the 12 species that differ most", "summary composition extremes")
for _c in comparisons.ALL:
    if f"{_c['label']} {_c['description']}" not in _sum:
        misses.append(f"Summary at-a-glance table lacks {_c['label']}")

# ---- section order: each analysis runs explanation, table, main finding, plot, caveats ----
def _order(section, steps):
    _s0 = html.index(section)
    _sec = html[_s0:html.index("</section>", _s0)]
    _p = [_sec.find(t) for t in steps]
    if -1 in _p or _p != sorted(_p):
        misses.append(f"{section}: out of order or missing: {[t for t, q in zip(steps, _p) if q == -1] or 'order'}")


_order("<h2>Alpha diversity</h2>", ["One linear model per metric", "<thead>", "The combination-treated mice are the least rich group",
                                    "diversity_alpha.png", "Three limits apply", 'class="finding'])
_order("<h2>Beta diversity</h2>", ["PCoA: how far apart", "A principal coordinates analysis", "the four groups overlap heavily",
                                   "diversity_beta_pcoa.png", "A PCoA is a picture", "PERMANOVA: do the groups differ",
                                   "PERMANOVA is <code>adonis2", "<th>Comparison</th>", "Combination treatment against standard of care is the one comparison that passes",
                                   "diversity_permanova_r2.png", "PERMANOVA has one blind spot", "PERMDISP: do the groups differ",
                                   "PERMDISP (vegan's", "<th>Tighter group</th>", "Spread is equal in every comparison",
                                   "diversity_dispersion.png", 'class="finding'])
_order("<h2>Community composition</h2>", ["Mean relative abundance in each group", "<th>Species · Greengenes2</th>",
                                          "The same lineages dominate", "taxa_factorial_Greengenes2_Genus_groups.png",
                                          "A group mean can be carried"])
_order("<h2>Differential abundance</h2>", ["MaAsLin3 is given the", "Structural zeros: taxa present", "cannot enter a model of log",
                                           "Absent from first / second", "31 taxa are seen in at least 4 mice",
                                           "_presence_dots.png", "The share column is how much",
                                           "MaAsLin3: abundance in the taxa", "Version 1.5.7", "Typical taxon</th>",
                                           "<strong>Calls.</strong>", "Each pair has one panel",
                                           "_heattree_ctrl_ir.png", "_interaction_forest.png", "_heattree_interaction.png",
                                           'class="finding'])

# ---- navigation bar and Main figures ----
_ids = re.findall(r'<section[^>]*\bid="([^"]+)"', html)
_n0 = html.index('<nav class="toc"')
_nav = re.findall(r'<a href="#([^"]+)"', html[_n0:html.index("</nav>", _n0)])
if _nav != _ids or len(_ids) != len(re.findall(r"<section", html)):
    misses.append(f"navigation bar {_nav} does not match the sections {_ids} (every section needs an id and a link)")
_m0 = re.search(r'<section[^>]*\bid="main-figures"', html).start()
_mf = html[_m0:html.index("</section>", _m0)]
_rest = html.replace(_mf, "")
for _src in re.findall(r'src="(figures/[^"]+)"', _mf):
    if f'src="{_src}"' not in _rest:
        misses.append(f"main figure {_src} is not shown in its own section")
for _sid in re.findall(r'class="see" href="#([^"]+)"', _mf):
    if _sid not in _ids:
        misses.append(f"main figure links to #{_sid}, which is no section")
if re.search(r"\bq\b|\bq =|\bp =|raw p|p &lt;", re.sub(r"<[^>]+>", " ", _mf)):
    misses.append("Main figures quotes a test result; it precedes the methods")
_k = re.findall(r"<b>Figure (\d+)\.</b>", _mf)
if _k != [str(i) for i in range(1, len(_k) + 1)] or not _k:
    misses.append(f"main figures are not numbered 1..n: {_k}")

# ---- every section: at most four findings, and they close it ----
# Sections are the <section> elements; each must open with its <h2>. The Summary alone may add up
# to two red findings ("finding no": easily misread results) after its four green or orange ones,
# with only a heading between the two groups (user, 2026-10-01).
for _m in re.finditer(r"<section[^>]*>(.*?)</section>", html, re.S):
    _sec = _m.group(1)
    _h = re.search(r"<h2>(.*?)</h2>", _sec)
    _name = _h.group(1) if _h else "(section without a heading)"
    if not _sec.strip().startswith("<h2>"):
        misses.append(f"{_name}: something precedes the section heading: "
                      f"{re.sub(r'<[^>]+>', ' ', _sec.strip()[:80])!r}")
    _boxes = list(re.finditer(r'<div class="finding([^"]*)">.*?</div>', _sec, re.S))
    _red = [b for b in _boxes if " no" in b.group(1)] if _name == "Summary" else []
    _other = [b for b in _boxes if b not in _red]
    if len(_other) > 4:
        misses.append(f"{_name}: {len(_other)} findings, at most 4")
    if len(_red) > 2:
        misses.append(f"{_name}: {len(_red)} red findings, at most 2")
    if _red and _other and _red[0].start() < _other[-1].start():
        misses.append(f"{_name}: a red finding comes before a green/orange one")
    if _boxes:
        _after = re.sub(r"\s+", " ", re.sub(r"<script.*?</script>|<[^>]+>", " ", _sec[_boxes[-1].end():], flags=re.S)).strip()
        if _after:
            misses.append(f"{_name}: content after its findings: {_after[:60]!r}")
        _rest = re.sub(r'<script.*?</script>|<div class="finding[^"]*">.*?</div>', "", _sec[_boxes[0].start():], flags=re.S)
        if _red and _other:   # a heading may introduce the red group
            _rest = re.sub(r"<h3[^>]*>.*?</h3>", "", _rest, flags=re.S)
        _between = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", _rest)).strip()
        if _between:
            misses.append(f"{_name}: findings are not together at the end ({_between[:60]!r} between them)")

if misses:
    print("\n".join(misses))
    sys.exit(1)
print(f"report checks pass: {n_fig} figures, all quoted numbers found")
