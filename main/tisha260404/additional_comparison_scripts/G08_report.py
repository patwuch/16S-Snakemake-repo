#!/usr/bin/env python3
"""Build the grouped report (report.html, report-standalone.html, report_figures.zip) from the
tables and figures steps 1-7 wrote, for tisha260404 or tisha260707. Every number in the report
is read from those tables here; the only hand-written text is the study's design.html and
caveats.html in comparison-groups/ and the fixed method text below.

Settings come from run_groups/env.sh: GROUPS_STUDY_DIR, GROUPS_TITLE, GROUPS_LABELS
("name=label;..."), plus --comparison specs as in G01_split.py.

    python3 G08_report.py --comparison SPEC [--comparison SPEC ...]
(host python3 with pandas)
"""
import argparse
import base64
import html
import math
import os
import re
import zipfile

import pandas as pd

S = os.environ["GROUPS_STUDY_DIR"]
C = os.path.join(S, "comparison-groups")
TITLE = os.environ["GROUPS_TITLE"]
STUDY = os.path.basename(S)
LABELS = dict(p.split("=", 1) for p in os.environ["GROUPS_LABELS"].split(";"))
ALPHA_NAMES = {"shannon": "Shannon", "simpson": "Simpson", "evenness": "Pielou's evenness",
               "chao1": "Chao1", "faith_pd": "Faith's PD"}
BETA_NAMES = {"jaccard": "Jaccard", "bray_curtis": "Bray-Curtis",
              "unweighted_unifrac": "Unweighted UniFrac", "weighted_unifrac": "Weighted UniFrac"}
DB_NAMES = {"MetaCyc": "MetaCyc pathways", "EC": "Enzymes (EC)", "KO": "KEGG orthologs (KO)"}
METABOLITES = [("acetate", "Acetate"), ("formate", "Formate"), ("propionate", "Propionate"), ("butyrate", "Butyrate")]
RANKS = ["Phylum", "Class", "Order", "Family", "Genus", "Species"]
esc = html.escape


def read(cmp, name):
    t = pd.read_csv(os.path.join(C, cmp, "tables", name), sep="\t", quoting=3)
    if name == "picrust2_beta.tsv":   # q across the three databases
        t["permanova_q"], t["permdisp_q"] = bh(t.permanova_p), bh(t.permdisp_p)
    return t


def bh(p):
    p = pd.Series(p, dtype=float).reset_index(drop=True)
    order = p.sort_values(ascending=False).index
    q = (p[order] * len(p) / (len(p) - pd.Series(range(len(p))))).cummin().clip(upper=1)
    return q.reindex(p.index).values


def p_(p):
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return "–"
    return f"{p:.2g}" if p >= 0.001 else f"{p:.1e}"


def q_(q):
    s = p_(q)
    return f"<b>{s}</b>" if q is not None and not (isinstance(q, float) and math.isnan(q)) and q < 0.05 else s


def span(lo, hi, f):
    a, b = f(lo), f(hi)
    return a if a == b else f"{a}–{b}"


def pct(x):
    return f"{100 * x:.0f}"


def num(x, d=3):
    return f"{x:.{d}g}"


def chip(kind, text):
    return f'<span class="chip {kind}">{esc(text)}</span>'


def taxon_label(taxon):
    r = [p.strip() for p in taxon.split(";") if p.strip() and not p.strip().endswith("__")]
    name = r[-1][3:]
    if r[-1].startswith("s__"):
        return f'<em class="taxon">{esc(name)}</em>'
    rank = {"g": "genus", "f": "family", "o": "order", "c": "class", "p": "phylum"}.get(r[-1][0], "higher rank")
    tail = "no species call" if rank == "genus" else f"{rank} only"
    return f'<em class="taxon">{esc(name)}</em> ({tail})'


def fig(cmp, name, caption, alt):
    return (f'<figure><img src="{cmp}/figures/{name}.png" alt="{esc(alt)}">'
            f"<figcaption>{caption}</figcaption></figure>")


def table(head, rows, cls="", numeric=()):
    th = "".join(f'<th class="n">{h}</th>' if i in numeric else f"<th>{h}</th>" for i, h in enumerate(head))
    body = "".join("<tr>" + "".join(f'<td class="n">{c}</td>' if i in numeric else f"<td>{c}</td>"
                                    for i, c in enumerate(r)) + "</tr>" for r in rows)
    return f'<div class="scroll"><table class="{cls}"><thead><tr>{th}</tr></thead><tbody>{body}</tbody></table></div>'


class Comparison:
    def __init__(self, spec):
        self.name, self.column, levels, self.subset = spec.split("|")
        self.levels = levels.split(",")
        self.label = LABELS[self.name]
        self.meta = pd.read_csv(os.path.join(C, self.name, "metadata.tsv"), sep="\t")
        self.n = {lv: int((self.meta.Group == lv).sum()) for lv in self.levels}
        n1, n2 = self.n.values()
        splits = math.comb(n1 + n2, n1) // (2 if n1 == n2 else 1)
        self.min_perm_p = 1 / splits
        self.vs = f"{self.levels[0]} vs {self.levels[1]}"   # reference first, treated (positive) second


def toggle(panel_id, title, comps, body):
    """A panel whose views are the comparisons; the first is shown."""
    seg = "".join(
        f'<input type="radio" name="{panel_id}" id="{panel_id}-{c.name}" value="{c.name}"{" checked" if i == 0 else ""}>'
        f'<label for="{panel_id}-{c.name}">{esc(c.label)}</label>' for i, c in enumerate(comps))
    views = "".join(f'<div class="view {c.name}"><div class="view-label print-only">{esc(c.label)}</div>{body(c)}</div>'
                    for c in comps)
    return (f'<div class="panel cmp"><div class="panel-head"><span class="panel-title">{esc(title)}</span>'
            f'<span class="seg">{seg}</span></div>{views}</div>')


def finding(kind, claim, chip_text, bullets):
    lis = "".join(f"<li>{b}</li>" for b in bullets)
    return f'<div class="finding {kind} col"><h3>{claim} {chip(kind, chip_text)}</h3><ul>{lis}</ul></div>'


# ---------------------------------------------------------------- sections
def design(comps):
    rows = []
    for c in comps:
        m = c.meta.copy()
        m["TumourVolume"] = pd.to_numeric(m.TumourVolume)
        for lv in c.levels:
            g = m[m.Group == lv]
            cages = ", ".join(f"{k} ({v})" for k, v in g.Cage.value_counts().sort_index().items())
            rows.append([esc(c.label), esc(lv), str(len(g)), cages,
                         f"{g.TumourVolume.min():.0f}–{g.TumourVolume.max():.0f}"])
    read_html = lambda f: open(os.path.join(C, f)).read()
    return (f'<section id="design" class="col"><h2>The design</h2>{read_html("design.html")}'
            + table(["Comparison", "Group", "Mice", "Cages (mice)", "Tumour volume (mm³)"], rows, numeric=(2,))
            + '<div class="note"><b>Methods</b><p>Each comparison is a plain test of two groups, with nothing else '
              "in the model: no adjustment for cage, treatment, tumour size or sequencing depth, and no "
              "leave-one-out or other robustness checks. Greengenes2 taxonomy throughout. q is the "
              "Benjamini-Hochberg adjusted p-value; a result passes at q &lt; 0.05 (bold).</p></div>"
            + f'<div class="note"><b>Read with care</b>{read_html("caveats.html")}</div></section>')


def alpha(comps, depth_note):
    def body(c):
        a = read(c.name, "alpha.tsv")
        l1, l2 = c.levels
        rows = [[ALPHA_NAMES[r.metric], num(r[f"mean_{l1}"]), num(r[f"mean_{l2}"]), num(r.difference),
                 f"{num(r.ci_low)} to {num(r.ci_high)}", p_(r.p), q_(r.q)] for _, r in a.iterrows()]
        return (fig(c.name, "alpha", f"Each point is one mouse. Welch t-test, {c.vs}; q across the five metrics.",
                    f"Alpha diversity, {c.label}")
                + table(["Metric", f"Mean {l1}", f"Mean {l2}", f"Difference ({l2} − {l1})", "95% CI", "p",
                         "q (pass &lt; 0.05)"], [[esc(x) if i == 0 else x for i, x in enumerate(r)] for r in rows],
                        numeric=(1, 2, 3, 5, 6)))
    out = ['<section id="alpha"><h2>Alpha diversity</h2><div class="col">'
           "<p>Diversity within each mouse: Shannon, Simpson and Pielou's evenness (how evenly reads spread "
           "across taxa), Chao1 (estimated richness) and Faith's phylogenetic diversity. Each metric is compared "
           f"between the two groups with a Welch t-test. {depth_note}</p></div>",
           toggle("alpha", "Alpha diversity by group", comps, body), "<h3>Findings</h3>"]
    for c in comps:
        a = read(c.name, "alpha.tsv")
        passed = a[a.q < 0.05]
        top = a.loc[a.p.idxmin()]
        l1, l2 = c.levels
        b = [f"Smallest p: {ALPHA_NAMES[top.metric]}, {num(top[f'mean_{l2}'])} in {esc(l2)} against "
             f"{num(top[f'mean_{l1}'])} in {esc(l1)} (p = {p_(top.p)}, q = {p_(top.q)})."]
        if len(passed):
            names = ", ".join(ALPHA_NAMES[m] for m in passed.metric)
            out.append(finding("ok", f"{esc(c.label)}: {names} differ between groups", "q < 0.05", b))
        else:
            raw = a[a.p < 0.05]
            if len(raw):
                b.append("Raw p &lt; 0.05 for " + ", ".join(ALPHA_NAMES[m] for m in raw.metric)
                         + ", which does not survive correction across the five metrics.")
                way = "higher" if (raw.difference > 0).all() else "lower" if (raw.difference < 0).all() else "different"
                names = " and ".join(ALPHA_NAMES[m] for m in raw.metric)
                out.append(finding("warn", f"{esc(c.label)}: {names} {way} in {esc(l2)}, short of correction", "trend only", b))
            else:
                out.append(finding("no", f"{esc(c.label)}: no alpha metric differs between groups", "not significant", b))
    return "".join(out) + "</section>"


def beta(comps):
    def body(c):
        b = read(c.name, "beta.tsv")
        rows = [[BETA_NAMES[r.metric], f"{100 * r.permanova_R2:.0f}%", p_(r.permanova_p), q_(r.permanova_q),
                 p_(r.permdisp_p), q_(r.permdisp_q)] for r in b.itertuples()]
        note = ""
        if c.min_perm_p > 0.001:
            note = (f"<p class=\"col\">With {c.n[c.levels[0]]} and {c.n[c.levels[1]]} mice there are only "
                    f"{round(1 / c.min_perm_p)} ways to split them, so the PERMANOVA p-value cannot be smaller "
                    f"than {c.min_perm_p:.3f}.</p>")
        return (fig(c.name, "beta_pcoa", "First two principal coordinates of each distance; each point is one mouse. The box under each panel gives "
                    "that metric's PERMANOVA and PERMDISP on the full distance matrix (table below): bold green marks a "
                    "PERMANOVA q below 0.05, bold orange a PERMDISP q below 0.05, everything else is plain. Shaded ellipses are 95% normal-data ellipses for each group; they picture the spread and are not a test. A group of fewer than three mice gets none.",
                    f"Beta diversity PCoA, {c.label}")
                + table(["Distance", "PERMANOVA R²", "p", "q (pass &lt; 0.05)", "PERMDISP p", "q (pass &lt; 0.05)"],
                        rows, numeric=(1, 2, 3, 4, 5)) + note
                + fig(c.name, "beta_permanova_r2", f"How much of the variation in distances the grouping explains "
                      f"(PERMANOVA R²), per metric; a filled bar has q below 0.05.", f"PERMANOVA R², {c.label}"))
    out = ['<section id="beta"><h2>Beta diversity</h2><div class="col">'
           "<p>Differences in community make-up between mice. Jaccard counts shared taxa; Bray-Curtis also weighs "
           "their abundance; the UniFrac distances add how related the taxa are. PERMANOVA asks whether the two "
           "groups differ in average composition (R² is the share of variation the grouping accounts for); "
           "PERMDISP asks whether one group is more variable than the other. Both use 9,999 free permutations; "
           "q is across the four distances.</p></div>",
           toggle("beta", "Composition and spread by group", comps, body), "<h3>Findings</h3>"]
    for c in comps:
        b = read(c.name, "beta.tsv")
        r2 = span(b.permanova_R2.min(), b.permanova_R2.max(), pct) + "%"
        bl = [f"PERMANOVA: the grouping accounts for {r2} of the variation (p = {span(b.permanova_p.min(), b.permanova_p.max(), p_)})."]
        if (b.permanova_q < 0.05).any():
            names = ", ".join(BETA_NAMES[m] for m in b.metric[b.permanova_q < 0.05])
            out.append(finding("ok", f"{esc(c.label)}: composition differs between groups ({names})", "q < 0.05", bl))
        else:
            raw = b[b.permanova_p < 0.05]
            if len(raw):
                bl.append("Raw p &lt; 0.05 for " + ", ".join(BETA_NAMES[m] for m in raw.metric)
                          + ", which does not survive correction across the four distances.")
                names = " and ".join(BETA_NAMES[m] for m in raw.metric)
                out.append(finding("warn", f"{esc(c.label)}: composition differs on {names}, short of correction",
                                   "trend only", bl))
            else:
                out.append(finding("no", f"{esc(c.label)}: composition does not differ between groups", "not significant", bl))
        spread = spread_finding(c, b, "metric", BETA_NAMES, b.permdisp_q)
        if spread:
            out.append(spread)
    return "".join(out) + "</section>"


def spread_finding(c, b, key, names, q):
    """A finding when PERMDISP passes: which group varies more, per distance or database."""
    hit = b[q < 0.05]
    if not len(hit):
        return ""
    l1, l2 = c.levels
    bl = [f"{names[r[key]]}: mean distance to the group centre {r.spread_2:.2f} in {esc(l2)} against "
          f"{r.spread_1:.2f} in {esc(l1)} (PERMDISP p = {p_(r.permdisp_p)}, q = {p_(qq)})."
          for (_, r), qq in zip(hit.iterrows(), q[q < 0.05])]
    more = l2 if (hit.spread_2 > hit.spread_1).all() else l1 if (hit.spread_1 > hit.spread_2).all() else None
    small = min(c.n.values())
    if small < 3:
        bl.append(f"One group has {small} mice, so its spread rests on {small} distances.")
    if not (b.permanova_p < 0.05).any():
        bl.append("Average composition does not differ (PERMANOVA above): the groups differ in how variable they are, "
                  "not in where they sit.")
    claim = f"{esc(c.label)}: {esc(more)} mice vary more than {esc(l1 if more == l2 else l2)} mice" if more \
        else f"{esc(c.label)}: spread differs between groups"
    return finding("ok", claim, "q < 0.05", bl)


def composition(comps):
    def body(c):
        parts = []
        for rank in ("Genus", "Phylum"):
            parts.append(fig(c.name, f"taxa_{rank}_groups", f"Mean relative abundance per group, {rank.lower()} level.",
                             f"{rank} bars per group"))
        parts.append(fig(c.name, "taxa_Genus_samples", "Each mouse, genus level, ordered by tumour volume within each group.",
                         "Genus bars per mouse"))
        return "".join(parts)
    return ('<section id="composition"><h2>Community composition</h2><div class="col"><p>Relative abundance of the most '
            "abundant taxa, as group means and per mouse. Genus and phylum are shown; bars for every rank from "
            "phylum to species are in <code>report_figures.zip</code>. Descriptive, not tested.</p></div>"
            + toggle("comp", "Relative abundance", comps, body) + "</section>")


def maaslin_summary(rows_file, c):
    s = read(c.name, rows_file.replace("_rows", "_summary"))
    return s.set_index("model")


def differential(comps):
    def body(c):
        z = read(c.name, "structural_zeros.tsv")
        if len(z):
            zt = table(["Taxon", "Found in", "Mice carrying it", f"Mean share in carriers"],
                       [[taxon_label(r.taxon), esc(r.present_in), f"{r.carriers} of {r.of}",
                         f"{r.mean_share_pct_in_carriers:.2g}%"] for r in z.itertuples()], numeric=(2, 3))
        else:
            zt = "<p>No taxon is missing from a whole group while present in at least half of the other.</p>"
        s = maaslin_summary("maaslin3_taxa_rows.tsv", c)
        st = table(["Model", "Taxa fitted", "q &lt; 0.05", "Raw p &lt; 0.05", "Expected by chance", "Smallest q"],
                   [[m, int(s.loc[m, "fitted"]), int(s.loc[m, "calls"]), int(s.loc[m, "raw_p_below_05"]),
                     s.loc[m, "expected_by_chance"], q_(s.loc[m, "min_q"])] for m in ("abundance", "prevalence")],
                   numeric=(1, 2, 3, 4, 5))
        return (f'<h3 class="figq">Taxa missing from a whole group</h3>{zt}'
                + fig(c.name, "presence_dots_gplus", "Which taxa each group carries, taxa named no further than genus: dot "
                      "size is the share of the group's mice with the taxon (no dot: none), shade its mean share of reads. "
                      "Rows are clustered on presence.", "Presence dot map")
                + f'<h3 class="figq">MaAsLin3, taxon by taxon</h3>{st}'
                + fig(c.name, "taxa_volcano", f"Each point is one taxon: its {c.vs} coefficient against −log10 p. "
                      "Amber: raw p &lt; 0.05; blue: q &lt; 0.05.", "MaAsLin3 volcano")
                + fig(c.name, "taxa_top", f"The 15 taxa with the smallest p in the abundance model, {c.vs}: "
                      "log2 change in share of reads with 95% confidence interval. Red: higher in "
                      f"{esc(c.levels[1])}; blue: lower. A filled dot would mark q &lt; 0.05.", "MaAsLin3 top taxa")
                + fig(c.name, "taxa_heattree", f"Heat tree: every taxon MaAsLin3 fitted, placed in its taxonomy. "
                      f"Each tip is coloured by its {c.vs} abundance coefficient (log2 change in share of reads; "
                      f"towards {esc(c.levels[1])}'s colour: higher in {esc(c.levels[1])}). Pale nodes are the ranks "
                      "above, which carry no estimate of their own. Dashed rings mark the taxa missing from a whole "
                      "group (table above), drawn in the colour of the group that has them. Dotted rings mark raw "
                      "p &lt; 0.05 that does not survive correction; a solid ring would mark q &lt; 0.05. Ringed "
                      "taxa are named in the list beside the tree, under a legend of the node types.",
                      "MaAsLin3 heat tree"))
    out = ['<section id="da"><h2>Differential abundance</h2><div class="col">'
           "<p>Single taxa (Greengenes2, species level). First, taxa found in no mouse of one group but in at least "
           "half of the other: described, not tested. Then MaAsLin3 (version 1.5.7), formula <code>~ Group</code>: "
           "each taxon's reads as a share of the mouse's total, log2-transformed, compared between groups over the "
           "mice that carry it (abundance model), and whether mice carry it at all (prevalence model). A taxon "
           "enters the abundance model when at least two mice of each group carry it. q corrects across taxa within "
           "each model.</p></div>", toggle("da", "Single taxa by group", comps, body), "<h3>Findings</h3>"]
    for c in comps:
        s = maaslin_summary("maaslin3_taxa_rows.tsv", c)
        rows = read(c.name, "maaslin3_taxa_rows.tsv")
        z = read(c.name, "structural_zeros.tsv")
        top = rows[(rows.model == "abundance") & rows.p.notna()].sort_values("p").iloc[0]
        direction = "higher" if top.coef > 0 else "lower"
        bl = [f"Smallest p: {taxon_label(top.taxon)}, {direction} in {esc(c.levels[1])} "
              f"({top.coef:+.2f} log2, p = {p_(top.p)}, q = {p_(top.q)}).",
              f"Raw p &lt; 0.05: {int(s.loc['abundance', 'raw_p_below_05'])} of {int(s.loc['abundance', 'fitted'])} taxa "
              f"(abundance), {int(s.loc['abundance', 'expected_by_chance'] + 0.5)} expected by chance.",
              f"{len(z)} taxa missing from a whole group (described, not tested)."]
        calls = int(s.calls.sum())
        if calls:
            out.append(finding("ok", f"{esc(c.label)}: {calls} taxa differ between groups", "q < 0.05", bl))
        elif s.loc["abundance", "raw_p_below_05"] > 2 * s.loc["abundance", "expected_by_chance"]:
            out.append(finding("warn", f"{esc(c.label)}: more taxa lean between groups than chance gives, none passes "
                                       "correction", "trend only", bl))
        else:
            out.append(finding("no", f"{esc(c.label)}: no taxon differs between groups", "not significant", bl))
    return "".join(out) + "</section>"


def picrust(comps):
    def body(c):
        b = read(c.name, "picrust2_beta.tsv")
        bt = table(["Database", "Features", "PERMANOVA R²", "p", "q (pass &lt; 0.05)", "PERMDISP p", "q (pass &lt; 0.05)"],
                   [[DB_NAMES[r.database], f"{r.features:,}", f"{100 * r.permanova_R2:.0f}%", p_(r.permanova_p),
                     q_(r.permanova_q), p_(r.permdisp_p), q_(r.permdisp_q)] for r in b.itertuples()],
                   numeric=(1, 2, 3, 4, 5, 6))
        ft = []
        for db in DB_NAMES:
            s = read(c.name, f"maaslin3_picrust2_{db}_summary.tsv").set_index("model").loc["abundance"]
            ft.append([DB_NAMES[db], f"{int(s.fitted):,}", int(s.calls), int(s.raw_p_below_05),
                       f"{s.expected_by_chance:.0f}", q_(s.min_q)])
        ft = table(["Database", "Features fitted", "q &lt; 0.05", "Raw p &lt; 0.05", "Expected by chance", "Smallest q"],
                   ft, numeric=(1, 2, 3, 4, 5))
        mseg = "".join(f'<input type="radio" name="m-{c.name}" id="m-{c.name}-{k}" value="m{k}"{" checked" if i == 0 else ""}>'
                       f'<label for="m-{c.name}-{k}">{h}</label>' for i, (k, h) in enumerate(METABOLITES))
        mviews = ""
        for k, h in METABOLITES:
            t = read(c.name, f"PICRUSt2_{k}_results.tsv")
            fitted = t[t.p.notna()]
            mviews += (f'<div class="view mview m{k}"><div class="view-label print-only">{h}</div>'
                       + fig(c.name, f"picrust2_{k}", f"{h}: each curated feature's {c.vs} coefficient (log2 change in "
                             "share of the predicted total, 95% CI); p and q at the right, q from the whole database. "
                             f"{len(fitted)} of {len(t)} listed features fitted; values in "
                             f"<code>{c.name}/tables/PICRUSt2_{k}_results.tsv</code>.", f"{h} features") + "</div>")
        return (f'<h3 class="figq">Whole predicted profile</h3>{bt}'
                + fig(c.name, "picrust2_pcoa", "Bray-Curtis between mice's predicted profiles, first two principal coordinates. Shaded ellipses are 95% normal-data ellipses for each group; they picture the spread and are not a test. A group of fewer than three mice gets none.",
                      "PICRUSt2 PCoA")
                + f'<h3 class="figq">Feature by feature (MaAsLin3, abundance model)</h3>{ft}'
                + fig(c.name, "picrust2_volcano", f"Each point is one predicted feature: its {c.vs} coefficient against "
                      "−log10 p. Amber: raw p &lt; 0.05; blue: q &lt; 0.05.", "PICRUSt2 volcano")
                + f'<h3 class="figq">Short-chain fatty acid and formate metabolism</h3>'
                + f'<div class="panel mp"><div class="panel-head"><span class="panel-title">Curated features</span>'
                  f'<span class="seg">{mseg}</span></div>{mviews}</div>')
    out = ['<section id="picrust2"><h2>Predicted function (PICRUSt2)</h2><div class="col">'
           "<p>PICRUSt2 (2.6.3, SEPP placement) predicts which genes each mouse's bacteria carry from the sequenced "
           "genomes closest to them, read as MetaCyc pathways, enzymes (EC) and KEGG orthologs (KO). These are "
           "predictions from 16S, not measured genes or metabolites. The whole predicted profile is compared with "
           "PERMANOVA and PERMDISP on Bray-Curtis distances (9,999 free permutations); each feature with MaAsLin3 "
           "<code>~ Group</code>, as for the taxa, with q across the features of each database. The curated "
           "acetate, formate, propionate and butyrate lists are the ones used in the tumour-volume report, fixed "
           "before any result was read.</p></div>", toggle("pic", "Predicted function by group", comps, body),
           "<h3>Findings</h3>"]
    for c in comps:
        b = read(c.name, "picrust2_beta.tsv")
        sums = {db: read(c.name, f"maaslin3_picrust2_{db}_summary.tsv").set_index("model").loc["abundance"] for db in DB_NAMES}
        calls = sum(int(s.calls) for s in sums.values())
        excess = [db for db, s in sums.items() if s.raw_p_below_05 > 2 * s.expected_by_chance]
        bl = [f"Whole profile: the grouping accounts for {span(b.permanova_R2.min(), b.permanova_R2.max(), pct)}% "
              f"of the variation (PERMANOVA p = {span(b.permanova_p.min(), b.permanova_p.max(), p_)}).",
              "Per feature: " + "; ".join(f"{db} {int(s.raw_p_below_05)} raw p &lt; 0.05 against {s.expected_by_chance:.0f} "
                                          f"by chance, smallest q {p_(s.min_q)}" for db, s in sums.items()) + "."]
        if excess:
            bl.append(f"More features reach raw p &lt; 0.05 than chance gives in {', '.join(excess)}, but none passes "
                      "correction. Predicted features share genes, so they are not independent and this excess is not a test.")
        scfa = []
        for k, h in METABOLITES:
            t = read(c.name, f"PICRUSt2_{k}_results.tsv")
            raw = t[(t.p < 0.05)]
            if len(raw):
                scfa.append(f"{h}: {len(raw)} of {int(t.p.notna().sum())} raw p &lt; 0.05")
        bl.append("Curated lists: " + ("; ".join(scfa) if scfa else "no feature reaches raw p &lt; 0.05")
                  + (", none passes correction." if not any(read(c.name, f"PICRUSt2_{k}_results.tsv").call.any()
                                                          for k, _ in METABOLITES) else "."))
        if calls:
            out.append(finding("ok", f"{esc(c.label)}: {calls} predicted features differ between groups", "q < 0.05", bl))
        elif excess:
            out.append(finding("warn", f"{esc(c.label)}: many predicted features lean between groups, none passes correction",
                               "trend only", bl))
        else:
            out.append(finding("no", f"{esc(c.label)}: predicted function does not differ between groups", "not significant", bl))
        spread = spread_finding(c, b, "database", DB_NAMES, pd.Series(b.permdisp_q))
        if spread:
            out.append(spread.replace(": ", ", predicted function: ", 1))
    return "".join(out) + "</section>"


def summary(comps):
    rows = []
    for c in comps:
        a = read(c.name, "alpha.tsv")
        b = read(c.name, "beta.tsv")
        t = maaslin_summary("maaslin3_taxa_rows.tsv", c)
        pb = read(c.name, "picrust2_beta.tsv")
        pc = sum(int(read(c.name, f"maaslin3_picrust2_{db}_summary.tsv").calls.sum()) for db in DB_NAMES)
        ta = t.loc["abundance"]
        pic = [read(c.name, f"maaslin3_picrust2_{db}_summary.tsv").set_index("model").loc["abundance"] for db in DB_NAMES]
        pic_lean = any(x.raw_p_below_05 > 2 * x.expected_by_chance for x in pic)

        def status(ok, lean=False):
            return chip("ok", "passes") if ok else chip("warn", "trend only") if lean else chip("no", "not significant")
        rows += [
            [f"<b>{esc(c.label)}</b><br><span class=\"sub\">{' vs '.join(f'{lv} ({c.n[lv]})' for lv in c.levels)}</span>",
             "Alpha diversity", f"smallest p {p_(a.p.min())}, q {p_(a.q.min())}", status((a.q < 0.05).any(), (a.p < 0.05).any())],
            ["", "Beta diversity", f"R² {span(b.permanova_R2.min(), b.permanova_R2.max(), pct)}%, smallest p "
                                   f"{p_(b.permanova_p.min())}, q {p_(b.permanova_q.min())}",
             status((b.permanova_q < 0.05).any(), (b.permanova_p < 0.05).any())],
            ["", "Spread (PERMDISP)", f"taxa smallest q {p_(b.permdisp_q.min())}; predicted function smallest q "
                                      f"{p_(pb.permdisp_q.min())}",
             status((b.permdisp_q < 0.05).any() or (pb.permdisp_q < 0.05).any())],
            ["", "Single taxa (MaAsLin3)", f"{int(t.calls.sum())} taxa with q &lt; 0.05; {int(ta.raw_p_below_05)} raw p &lt; 0.05 "
                                           f"against {ta.expected_by_chance:.0f} by chance",
             status(t.calls.sum() > 0, ta.raw_p_below_05 > 2 * ta.expected_by_chance)],
            ["", "Predicted function", f"R² {span(pb.permanova_R2.min(), pb.permanova_R2.max(), pct)}%, "
                                       f"smallest q {p_(pb.permanova_q.min())}; {pc} features with q &lt; 0.05",
             status(pc > 0 or (pb.permanova_q < 0.05).any(), pic_lean)]]
    return ('<section id="summary"><h2>Summary</h2>'
            + table(["Comparison", "Analysis", "Result", "Status"], rows, cls="summary")
            + '<p class="col">"Trend only" means raw p &lt; 0.05, or far more raw hits than chance, without passing '
              'correction. "Not significant" means the test could not tell the groups apart in these mice; it is '
              "not evidence that they are the same. See <i>Read with care</i> under the design for what each "
              "comparison can and cannot separate.</p></section>")


CSS_EXTRA = """
.panel.cmp>.view{display:none}
.panel.cmp .mview{display:none}
nav.top{position:sticky;top:0;z-index:5;background:var(--paper);border-bottom:1px solid var(--rule);
  display:flex;flex-wrap:wrap;gap:4px 18px;padding:10px 0;font-family:var(--mono);font-size:.76rem}
nav.top a{text-decoration:none;color:var(--ink-soft)}
.print-only{display:none}
@media print{.print-only{display:block}}
"""


def view_css(comps):
    rules = [f'.panel.cmp:has(>.panel-head input[value="{c.name}"]:checked)>.view.{c.name}{{display:block}}' for c in comps]
    rules += [f'.panel.mp:has(input[value="m{k}"]:checked) .mview.m{k}{{display:block}}' for k, _ in METABOLITES]
    return "\n".join(rules)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--comparison", action="append", required=True)
    a = ap.parse_args()
    comps = [Comparison(s) for s in a.comparison]
    base = open(os.path.join(S, "comparison-tumour", "report.html")).read()
    css = re.search(r"<style>(.*?)</style>", base, re.S).group(1)
    depth = open(os.path.join(C, "depth_note.html")).read().strip()
    n = len(pd.read_csv(os.path.join(C, "metadata_groups.tsv"), sep="\t"))
    body = (design(comps) + alpha(comps, depth) + beta(comps) + composition(comps) + differential(comps)
            + picrust(comps) + summary(comps))
    nav = "".join(f'<a href="#{i}">{t}</a>' for i, t in [("design", "Design"), ("alpha", "Alpha"), ("beta", "Beta"),
                                                          ("composition", "Composition"), ("da", "Differential abundance"),
                                                          ("picrust2", "PICRUSt2"), ("summary", "Summary")])
    groups = " · ".join(f"{c.label}: {' vs '.join(c.levels)}" for c in comps)
    page = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{TITLE}: grouped analysis</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link href="https://fonts.googleapis.com/css2?family=Spectral:wght@400;600&family=Source+Sans+3:wght@400;600&family=IBM+Plex+Mono:wght@400;500&display=swap" rel="stylesheet">
<style>{css}{CSS_EXTRA}{view_css(comps)}</style></head>
<body><div class="wrap">
<header><p class="eyebrow">{STUDY} · grouped analysis</p>
<h1>{TITLE}: Gut Microbiome by Tumour-Volume Group and by Treatment</h1>
<p class="lede">Two separate two-group comparisons, each tested on its own: {esc(groups)}. Plain tests, as requested;
a companion to the tumour-volume report, which uses each mouse's measured volume instead of groups.</p>
<div class="meta"><span>Samples<b>{n}</b></span><span>Comparisons<b>{len(comps)}</b></span>
<span>Database<b>Greengenes2</b></span><span>Built<b>{pd.Timestamp.now():%Y-%m-%d}</b></span></div></header>
<nav class="top">{nav}</nav>
{body}
<footer>{STUDY}/comparison-groups · runners in additional_comparison_scripts/run_groups · tables in
comparison-groups/&lt;comparison&gt;/tables</footer>
</div></body></html>
"""
    # Shared numbered contents block, section ids and numbers (scripts/report_contents.py).
    import sys
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(S)), "scripts"))
    import report_contents
    spec = os.path.join(C, "main_figures.tsv")
    page = report_contents.build(page, spec if os.path.exists(spec) else None)
    out = os.path.join(C, "report.html")
    open(out, "w").write(page)
    figs = sorted(set(re.findall(r'src="([^"]+\.png)"', page)))
    missing = [f for f in figs if not os.path.exists(os.path.join(C, f))]
    if missing:
        raise SystemExit(f"missing figures: {missing}")

    def inline(m):
        with open(os.path.join(C, m.group(1)), "rb") as f:
            return f'src="data:image/png;base64,{base64.b64encode(f.read()).decode()}"'
    open(os.path.join(C, "report-standalone.html"), "w").write(re.sub(r'src="([^"]+\.png)"', inline, page))
    with zipfile.ZipFile(os.path.join(C, "report_figures.zip"), "w", zipfile.ZIP_DEFLATED) as z:
        for c in comps:
            d = os.path.join(C, c.name, "figures")
            for f in sorted(os.listdir(d)):
                z.write(os.path.join(d, f), f"{c.name}/{f}")
    print(f"  wrote report.html ({len(figs)} figures), report-standalone.html, report_figures.zip")


if __name__ == "__main__":
    main()
