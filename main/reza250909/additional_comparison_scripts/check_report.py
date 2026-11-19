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

# ---- diversity ----
div = pd.read_csv(os.path.join(TAB, "diversity_factorial.tsv"), sep="\t")
alpha = div[div.analysis == "alpha"].set_index(["metric", "term"])
METRIC = {"Faith PD": "faith_pd", "Chao1": "chao1", "Shannon": "shannon"}
TERM = {"Diet × Radiation": "Diet:Radiation", "Diet": "Diet"}
for r in table_rows("<h2>Alpha diversity</h2>"):
    a = alpha.loc[(METRIC[r[0]], TERM[r[1]])]
    if (r[3], r[4]) != (sig2(a.p_raw), sig2(a.p_BH)):
        misses.append(f"alpha {r[0]} {r[1]}: report ({r[3]}, {r[4]}), table ({sig2(a.p_raw)}, {sig2(a.p_BH)})")
expect(f"smallest q is {sig2(alpha.p_BH.min())}", "alpha smallest q")
# The table must list the lowest q-values, as the text says.
shown = sorted(float(r[4]) for r in table_rows("<h2>Alpha diversity</h2>"))
if shown != sorted(float(sig2(q)) for q in alpha.p_BH.nsmallest(len(shown))):
    misses.append("alpha table does not list the lowest q-values")
sh = alpha.groupby(level="metric").resid_normal_p.first()
expect(f"Shapiro p = {sh['simpson']:.1g} and {sh['evenness']:.2g}", "Shapiro p")

# Group means quoted in the direction column.
av = pd.read_csv(os.path.join(TAB, "diversity_alpha_values.tsv"), sep="\t", keep_default_na=False, na_values=[""])
cm = av.groupby(["metric", "Diet", "Radiation"]).value.mean()
fmt = {"faith_pd": lambda v: f"{v:,.0f}", "chao1": lambda v: f"{v:.0f}", "shannon": lambda v: f"{v:.2f}"}
for m, f in fmt.items():
    for d in ("Control", "SCFAs"):
        expect(f"{f(cm[m, d, 'None'])} → {f(cm[m, d, 'IR'])}", f"alpha {m} {d} IR shift")
for m in ("faith_pd", "chao1"):
    dm = cm[m].groupby(level="Diet").mean()
    expect(f"({fmt[m](dm['Control'])} → {fmt[m](dm['SCFAs'])})", f"alpha {m} diet means")

BETA = {"Jaccard": "jaccard", "Bray-Curtis": "bray_curtis",
        "Unweighted UniFrac · Greengenes2": "unweighted_unifrac",
        "Weighted UniFrac · Greengenes2": "weighted_unifrac"}
perm = div[div.analysis == "beta_permanova"].set_index(["term", "metric"])
term = None
for r in table_rows("PERMANOVA: do the groups differ in location?"):
    if len(r) == 6:
        term, r = r[0], r[1:]
    t = {"Interaction": "Diet:Radiation"}.get(term, term)
    p = perm.loc[(t, BETA[r[0]])]
    want = (sig2(p.p_raw), sig2(p.p_BH), f"{p.effect * 100:.0f}%")
    if (r[1], r[2], r[4]) != want:
        misses.append(f"PERMANOVA {term} {r[0]}: report {(r[1], r[2], r[4])}, table {want}")
    passed = "not" not in r[3]
    if passed != (p.p_BH < 0.05):
        misses.append(f"PERMANOVA {term} {r[0]}: result chip disagrees with q")
eff = lambda t: perm.xs(t, level="term").effect * 100
for t, why in (("Diet", "Diet"), ("Diet:Radiation", "interaction"), ("Residual", "residual")):
    expect(f"{eff(t).min():.0f}–{eff(t).max():.0f}%", f"{why} R2 range")
expect(f"irradiation {eff('Radiation').min():.0f}%", "radiation R2")

DISP = {"Cell (all four groups)": ("beta_dispersion", "Cell"), "Diet": ("beta_dispersion_factorial", "Diet"),
        "Radiation": ("beta_dispersion_factorial", "Radiation"),
        "Interaction": ("beta_dispersion_factorial", "Diet:Radiation")}
disp = div.set_index(["analysis", "term", "metric"])
for r in table_rows("PERMDISP: do the groups differ in spread?"):
    if len(r) == 4:
        term, r = r[0], r[1:]
    q = disp.loc[(*DISP[term], BETA[r[0]])].p_BH
    if r[1] != sig2(q):
        misses.append(f"PERMDISP {term} {r[0]}: report {r[1]}, table {sig2(q)}")
    if q < 0.05:
        misses.append(f"PERMDISP {term} {r[0]}: q < 0.05 but shown as equal spread")

# ---- differential abundance (MaAsLin3: run_maaslin3_rows.R) ----
seen_all, untestable = sz.taxon_lists()
MA = pd.read_csv(os.path.join(TAB, "maaslin3", "MaAsLin3_factorial_Greengenes2_min4_median_rows.tsv"), sep="\t",
                 keep_default_na=False, na_values=["NA"])
for _c in ("call", "robust"):
    MA[_c] = MA[_c].astype(str).str.upper().eq("TRUE")
ab = MA[(MA.model == "abundance") & MA.p.notna()]
pr = MA[(MA.model == "prevalence") & MA.p.notna()]
INT = "Interaction: SCFAs vs Control"
_ver = pd.read_csv(os.path.join(TAB, "maaslin3", "MaAsLin3_factorial_Greengenes2_median_check_verdict.tsv"), sep="\t")
if not _ver["pass"].astype(str).str.upper().eq("TRUE").all() or len(_ver) != 5:
    misses.append("the text says the median check passes in all five comparisons; the verdict file disagrees")
expect(f"MaAsLin3 is given the {len(seen_all) + len(untestable)} taxa seen in at least 4 of the 32", "taxa given to MaAsLin3")
expect(f"{len(seen_all)} of them are seen in at least one mouse of every one of the four groups", "seen-in-every-group count")
_nfit = ab.groupby("row").size()
expect(f"{_nfit.drop(INT).min()} to {_nfit.drop(INT).max()} of them; the interaction, which involves all four groups, tests {_nfit[INT]}",
       "taxa tested per comparison")
_cc = ["n_Control_None", "n_Control_IR", "n_SCFAs_None", "n_SCFAs_IR"]
_i_all = MA[(MA.row == INT) & (MA.model == "abundance")]
_sparse = _i_all[_i_all.p.isna() & (_i_all[_cc] > 0).all(axis=1)]
if len(_sparse) + _nfit[INT] != len(seen_all) or (_sparse[_cc] > 2).any().any():
    misses.append("interaction: the unfitted taxa seen in every group are not all in one or two mice per group")
expect(f"{WORDS[len(_sparse)]} taxa seen in every group sit in only one or two mice per group", "sparse interaction taxa")
expect(f"The other {len(untestable)} taxa are missing from at least one whole group", "untestable count")
# Untestable taxa: which groups they are missing from.
cells_un = [c for c in untestable.columns if "(n=" in c]
absent = untestable[cells_un].eq(0)
one = absent.sum(axis=1) == 1
for g in ("SCFAs+IR", "Control", "SCFAs", "IR"):
    col = next(c for c in cells_un if c.startswith(f"{g} (n="))
    k = int((one & absent[col]).sum())
    phrase = f"{k} are missing only from {g}" if g == "SCFAs+IR" else f"{k} only from {g}"
    expect(phrase, f"untestable missing only from {g}")
expect(f"the other {int((absent.sum(axis=1) == 2).sum())} are missing from two groups", "untestable two-group count")
if (absent.sum(axis=1) > 2).any():
    misses.append("an untestable taxon is missing from more than two groups; caption does not cover it")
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
if "flavefaciens" not in fl.top_taxon:
    misses.append(f"largest single untestable share is {fl.top_taxon}, not flavefaciens_B")

# The MaAsLin3 table: one row per report comparison. The unirradiated diet row and the
# interaction row share the label "SCFAs vs Control", so rows are keyed by question too.
DA_ROWS = [("Does the diet change the microbiome in unirradiated mice?", "SCFAs vs Control", "SCFAs vs Control"),
           ("Does the diet change the microbiome in irradiated mice?", "SCFAs+IR vs IR", "SCFAs+IR vs IR"),
           ("Does radiation change the microbiome within each diet?", "IR vs Control", "IR vs Control"),
           ("Does radiation change the microbiome within each diet?", "SCFAs+IR vs SCFAs", "SCFAs+IR vs SCFAs"),
           ("Does radiation's effect differ between diets?", "SCFAs vs Control", INT)]
da, question = {}, None
for r in table_rows("Typical taxon</th>"):
    if len(r) == 8:
        question, r = r[0], r[1:]
    da[(question, r[0])] = r
_body = html[html.index("<tbody>", html.index("Typical taxon</th>")):html.index("</tbody>", html.index("Typical taxon</th>"))]
_bold = {}
for _tr in re.findall(r"<tr[^>]*>(.*?)</tr>", _body, re.S):
    _tds = re.findall(r"<td[^>]*>(.*?)</td>", _tr)
    _bold[len(_bold)] = any("<b>" in t for t in _tds)
for _k, (q, label, row) in enumerate(DA_ROWS):
    got = da.get((q, label))
    if got is None:
        misses.append(f"DA row {q} / {label}: not found")
        continue
    d = ab[ab.row == row]
    c = d[d.call]
    up = mfmt(c.coef[c.coef > 0].max()) if (c.coef > 0).any() else "—"
    down = mfmt(c.coef[c.coef < 0].min()) if (c.coef < 0).any() else "—"
    status = "robust" if c.robust.any() else ("not robust" if len(c) else "below threshold")
    want = (str(len(d)), f"{len(c)} ({int(c.robust.sum())})", "—" if c.empty else f"{up} / {down}",
            "—" if c.empty else qfmt(d.q.min()), mfmt(d.coef.median()), status)
    if tuple(got[1:7]) != want:
        misses.append(f"DA row {row}: report {tuple(got[1:7])}, tables {want}")
    if _bold.get(_k) != (not c.empty):
        misses.append(f"DA row {row}: bold min q does not match whether there are calls")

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
_robust_feats = set(_calls.feature[_calls.robust])
if _robust_feats != {_dun} or set(_calls.feature) != {_dun, _uba}:
    misses.append(f"calls differ from the text (Duncaniella robust, UBA3263 not): {sorted(set(_calls.feature))}")
_p1 = lambda v: f"{v:.1f}%"
expect(f"from {_p1(_sh.loc['Control', _dun])} of reads on average to {_p1(_sh.loc['IR', _dun])} "
       f"({mfmt(_co(_dun, 'IR vs Control').coef)} log2)", "Duncaniella on the control diet")
expect(f"({_p1(_sh.loc['SCFAs', _dun])} unirradiated, {_p1(_sh.loc['SCFAs+IR', _dun])}", "Duncaniella on SCFAs")
expect(f"Its interaction passes ({mfmt(_co(_dun, INT).coef)})", "Duncaniella interaction")
expect(f"irradiated control-diet mice ({mfmt(_co(_dun, 'SCFAs+IR vs IR').coef)})", "Duncaniella SCFAs+IR vs IR")
expect(f"{_p1(_sh.loc['SCFAs+IR', _uba])} of reads against {_p1(_sh.loc['IR', _uba])} in IR "
       f"({mfmt(_co(_uba, 'SCFAs+IR vs IR').coef)}) and {_p1(_sh.loc['SCFAs', _uba])} in unirradiated SCFAs mice "
       f"({mfmt(_co(_uba, 'SCFAs+IR vs SCFAs').coef)})", "UBA3263 shares")
expect(f"hold in only {_co(_uba, 'SCFAs+IR vs IR').loo_holds_in} and {_co(_uba, 'SCFAs+IR vs SCFAs').loo_holds_in} of the 32 refits",
       "UBA3263 refits")
_d0 = ab[ab.row == "SCFAs vs Control"]
expect(f"{int((_d0.p < 0.05).sum())} of {len(_d0)} have raw p &lt; 0.05, fewer than the {0.05 * len(_d0):.1f} chance gives",
       "unirradiated diet nominal")
_di = ab[ab.row == INT]
_nom = int((_di.p < 0.05).sum())
expect(f"In the interaction {_nom} of {len(_di)} taxa have raw p &lt; 0.05, where chance gives about {round(0.05 * len(_di))}",
       "interaction nominal")
if pr.call.any():
    misses.append("the text says the presence model gives no call; it gives some")
expect(f"The presence model gives no call in any comparison (smallest q {sig2(pr.q.min())})", "presence model")
_med = ab.groupby("row").coef.median()
expect(f"({mfmt(_med.min())} to {mfmt(_med.max())} log2)", "typical taxon range")
# Forest captions.
expect(f"Of the {len(_di)} taxa, {_nom} have raw p &lt; 0.05 (hollow), where about {round(0.05 * len(_di))} would be expected",
       "forest nominal")
expect(f"at {mfmt(_co(_dun, INT).coef)} log2 (q = {qfmt(_co(_dun, INT).q)})", "forest Duncaniella")
expect(f"The test is against the median taxon ({mfmt(_med[INT])} log2)", "forest median")
_gp = lambda t: not [p.strip() for p in t.split(";") if p.strip() and not p.strip().endswith("__")][-1].startswith("s__")
expect(f"limited to the {int(_di.taxon.map(_gp).sum())} taxa named no further than genus", "genus-level forest count")
expect(f"The {len(untestable)} taxa absent from at least one whole group, and the {len(_sparse)} too sparse to", "forest scope")
# Synthesis quotes.
for _w, _why in ((f"(+{_co(_dun, INT).coef:.2f} log2, q = {qfmt(_co(_dun, INT).q)})", "Duncaniella interaction, finding and summary"),
                 (f"(+{_co(_dun, 'SCFAs+IR vs IR').coef:.2f}, q = {qfmt(_co(_dun, 'SCFAs+IR vs IR').q)})", "Duncaniella diet under IR, finding"),
                 (f"{_nom} of {len(_di)} taxa have a nominal interaction where about {round(0.05 * len(_di))}", "DA finding nominal"),
                 (f"{_nom} of {len(_di)} taxa nominal where about {round(0.05 * len(_di))} are expected by chance", "six-ways MaAsLin3 row"),
                 (f"{_nom} of {len(_di)} taxa have a nominal interaction in MaAsLin3 where about {round(0.05 * len(_di))}", "key finding nominal")):
    expect(_w, _why)
for _bad in ("ANCOM", "ALDEx3", "sensitivity check", "LinDA"):
    if _bad in html:
        misses.append(f"the report mentions {_bad}, which it does not use")

# ---- structural zeros: presence table and finding ----
import check_structural_zeros  # noqa: E402

sz_miss, szdf = check_structural_zeros.check(html, text)
misses += sz_miss
for label, other in (("SCFAs+IR vs IR", "IR"), ("SCFAs+IR vs SCFAs", "unirradiated SCFAs mice")):
    d = szdf[szdf.contrast == label]
    expect(f"{int((d.absent_from == 'SCFAs+IR').sum())} of the {len(d)} against {other}", f"direction {label}")

fig_miss, n_views = check_structural_zeros.check_figures(html, os.path.join(os.path.dirname(THIS_DIR), "comparison-Diet-x-Radiation-factorial"))
misses += fig_miss
# The barplot/cladogram panels are shelved (shelved/both_together_barplot_cladogram.html);
# heat trees draw the structural zeros instead. Either kind of view counts.
ht_miss, n_ht = check_structural_zeros.check_heattrees(html, os.path.join(os.path.dirname(THIS_DIR), "comparison-Diet-x-Radiation-factorial"))
misses += ht_miss
n_views += n_ht
if n_ht and n_ht != 10:
    misses.append(f"{n_ht} heat-tree views, expected 10 (4 contrasts and the interaction, x species and genus)")
if n_views == 0:
    misses.append("no view draws structural zeros")

# ---- structural zeros: descriptive only (no presence statistics since 2026-10-01) ----
_nt, _nu = len(seen_all), len(untestable)
expect(f"Every taxon of this section, the {_nt} seen in every group and the {_nu} structural zeros", "dot map scope")
# Taxa per mouse by group: a count, written by structural_zeros.py.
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
_irc = szdf[szdf.contrast == "IR vs Control"]
expect(f"{int((_irc.absent_from == 'Control').sum())} of the {len(_irc)} between irradiated and unirradiated control mice", "IR vs Control direction")
expect(f"{len(szdf[szdf.contrast == 'SCFAs vs Control'])} taxa are missing from one diet or the other", "finding diet structural zeros")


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

# ---- Summary key findings: each number is one the sections above quote ----
_kf = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html[html.index("Key findings</h3>"):]))
_body = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html[:html.index("<h2>Summary</h2>")]))
for _n in ("q = 0.17", "q = 0.076", f"{_nom} of {len(_di)}", f"{_ko_nom:,} KOs at raw p &lt; 0.05, where chance would give about {_ko_ch}",
           "56.4 against 64.0", "69.5 to 74.1", "3.0%"):
    if _n not in _kf:
        misses.append(f"key findings: '{_n}' missing")
for _n in ("q = 0.17", "q = 0.076", f"{_nom} of {len(_di)}", "64.0 to 56.4", "69.5 to 74.1", "3.0% (2.0–3.4%)"):
    if _n not in _body:
        misses.append(f"key findings quote '{_n}', which no section above states")
expect(f"irradiated SCFAs mice have the highest or lowest share for {_ext}.", "key finding composition extremes")
expect(f"irradiated control-diet mice ({mfmt(_co(_dun, 'SCFAs+IR vs IR').coef)} log2, robust)", "key finding SCFAs+IR Duncaniella")

# ---- section order: each analysis runs explanation, table, main finding, plot, caveats ----
def _order(section, steps):
    _s0 = html.index(section)
    _sec = html[_s0:html.index("</section>", _s0)]
    _p = [_sec.find(t) for t in steps]
    if -1 in _p or _p != sorted(_p):
        misses.append(f"{section}: out of order or missing: {[t for t, q in zip(steps, _p) if q == -1] or 'order'}")


_order("<h2>Alpha diversity</h2>", ["Two-way ANOVA on", "<thead>", "None survives multiple-testing correction",
                                    "diversity_alpha.png", "Three limits apply", 'class="finding'])
_order("<h2>Beta diversity</h2>", ["PCoA: how far apart", "A principal coordinates analysis", "the four groups overlap heavily",
                                   "diversity_beta_pcoa.png", "A PCoA is a picture", "PERMANOVA: do the groups differ",
                                   "PERMANOVA is <code>adonis2", "<th>Term</th>", "No term passes on any metric",
                                   "diversity_permanova_r2.png", "PERMANOVA has one blind spot", "PERMDISP: do the groups differ",
                                   "PERMDISP (vegan's", "<th>Grouping</th>", "Spread is equal in every row",
                                   "diversity_dispersion.png", 'class="finding'])
_order("<h2>Community composition</h2>", ["Mean relative abundance in each group", "<th>Species · Greengenes2</th>",
                                          "The same lineages dominate", "taxa_factorial_Greengenes2_Genus_groups.png",
                                          "A group mean can be carried"])
_order("<h2>Differential abundance</h2>", ["MaAsLin3 is given the", "Structural zeros: taxa present", "cannot enter a model of log",
                                           "Absent from first / second", "31 taxa are seen in at least 4 mice",
                                           "_presence_dots.png", "The share column is how much",
                                           "MaAsLin3: abundance in the taxa", "Version 1.5.7", "Typical taxon</th>",
                                           "<strong>Calls.</strong>", "Each row of the MaAsLin3 table has one panel",
                                           "_heattree_DietSCFAs.png", "_interaction_forest.png", "_heattree_interaction.png",
                                           'class="finding'])

# ---- navigation bar and Main figures ----
_ids = re.findall(r'<section[^>]*\bid="([^"]+)"', html)
_nav = re.findall(r'<a href="#([^"]+)"', html[html.index('<nav class="toc"'):html.index("</nav>")])
if _nav != _ids or len(_ids) != len(re.findall(r"<section", html)):
    misses.append(f"navigation bar {_nav} does not match the sections {_ids} (every section needs an id and a link)")
_mf = html[html.index('<section id="main-figures">'):html.index("</section>", html.index('<section id="main-figures">'))]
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
