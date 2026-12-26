#!/usr/bin/env python3
"""Shared contents block for the project reports (user, 2026-11-25).

Every report has the same eight numbered sections; this keeps a numbered, two-level
contents block under the title in step with the page's own headings, using shared
names (no result chips: structure only). Idempotent: run it on a report.html as often
as needed; it rewrites only what it owns.

  1 Design   2 Main figures   3 Alpha diversity   4 Beta diversity   5 Community composition
  6 Differential abundance   7 Predicted function   8 Summary

What it does to the page:
  * gives every <section> its standard id and number (data-no; the number is drawn before
    the section heading by CSS, so heading text is untouched);
  * adds an empty Main figures section after the design if the report has none;
  * puts an empty anchor (<a class="toc-anchor">) before each subsection heading the
    contents links to; headings themselves are not edited;
  * writes the contents block after </header>, a sticky section bar if the page has no
    navigation of its own, and their styles, each between <!-- report-contents:... --> markers.

Subsections are found by their heading text and listed under the shared names below;
headings that match none are left out of the contents. In Differential abundance, the
per-comparison headings after MaAsLin3 are listed under "By comparison".

Main figures: if main_figures.tsv sits beside the report (or --main-figures names one), section 2
is built from it: one numbered figure per row, with a link to the section that shows it again.
Columns (tab-separated, with a header):
  figure   image path(s) relative to the report; several, separated by " | ", sit side by side
  label    a label per image (same " | " split), or empty
  alt      alt text
  caption  caption HTML, without test results (Main figures precede the methods)
  section  id of the section that shows the figure with its methods (design, alpha, beta, ...)
Without the file, section 2 keeps an empty placeholder.

Usage (host python3, standard library only):
    python3 report_contents.py REPORT.html [--main-figures SPEC.tsv] [--check]
--check exits 1 if the page is not up to date, without writing.
"""
import argparse
import csv
import os
import re
import sys

# (h2 text, id, number, contents name)
SECTIONS = [
    ("The design", "design", "1", "Design"),
    ("Main figures", "main-figures", "2", "Main figures"),
    ("Alpha diversity", "alpha", "3", "Alpha diversity"),
    ("Beta diversity", "beta", "4", "Beta diversity"),
    ("Community composition", "composition", "5", "Community composition"),
    ("Differential abundance", "da", "6", "Differential abundance"),
    ("Predicted function (PICRUSt2)", "picrust2", "7", "Predicted function"),
    ("Summary", "summary", "8", "Summary"),
]
BY_H2 = {h: (i, n, name) for h, i, n, name in SECTIONS}
# Shared subsection names: (name, heading pattern). First match only.
SUBS = {
    "beta": [("PCoA", r"PCoA"), ("PERMANOVA", r"PERMANOVA"), ("PERMDISP", r"PERMDISP|^Spread")],
    "da": [("Structural zeros", r"Structural zeros|[Mm]issing from a whole group"), ("MaAsLin3", r"MaAsLin3"),
           ("Both together", r"^Both together$")],
    "picrust2": [("Coverage", r"[Cc]overage"), ("Whole profile", r"Whole[- ]profile|Whole predicted profile"),
                 ("Per feature", r"Per-feature|Feature by feature"), ("Targeted metabolites", r"Short-chain fatty acid|Inosine and isoferulic")],
    "summary": [("At a glance", r"at a glance|asked \w+ ways|Asked \w+ ways"), ("Key findings", r"^Key findings$"),
                ("Not established", r"^Not established$")],
}
SKIP = re.compile(r"^(Findings|What the three databases show together)$")
PLACEHOLDER = ('<section id="main-figures">\n<h2>Main figures</h2>\n<div class="col">\n'
               '<p>No main figures selected yet.</p>\n</div>\n</section>\n')
M = lambda k: (f"<!-- report-contents:{k} -->", f"<!-- /report-contents:{k} -->")
STYLE = """<style>
section[data-no] > h2::before{content:attr(data-no) "\\2002";color:var(--ink-faint,#6f7d87);font-weight:400}
.toc-anchor{display:block;position:relative;top:-64px;visibility:hidden}
nav.contents{margin:18px 0 26px;padding:14px 18px;border:1px solid var(--rule,#cdd6dd);border-radius:6px;
  background:var(--surface,#eef2f5);max-width:820px}
nav.contents .contents-title{margin:0 0 6px;font-weight:600;letter-spacing:.02em}
nav.contents ol{list-style:none;margin:0;padding:0}
nav.contents li{margin:3px 0}
nav.contents ol ol{margin:2px 0 4px 2.2em;font-size:.92em}
nav.contents .sep{color:var(--ink-faint,#6f7d87)}
nav.contents .no{display:inline-block;min-width:2.2em;color:var(--ink-faint,#6f7d87)}
nav.contents a{text-decoration:none}
nav.contents a:hover{text-decoration:underline}
nav.toc.rc{position:sticky;top:0;z-index:20;background:var(--paper,#fbfcfd);border-bottom:1px solid var(--rule,#cdd6dd);
  padding:6px 0;margin:0 0 12px;display:flex;flex-wrap:wrap;gap:4px 14px;font-size:.9em}
nav.toc.rc a{text-decoration:none}
section[id]{scroll-margin-top:48px}
.chip.plain{background:transparent;color:var(--ink-soft,#4a565f);box-shadow:inset 0 0 0 1px var(--rule,#cdd6dd)}
figure.mainfig{margin:40px 0}
figure.mainfig img{max-width:100%;height:auto}
figure.mainfig .see{font-family:var(--mono,monospace);font-size:.76rem;white-space:nowrap}
.mainpair{display:flex;gap:16px;flex-wrap:wrap;align-items:flex-start}
.mainpair > div{flex:1 1 300px;min-width:0}
.mainpair .mainlabel{display:block;font-size:.85em;color:var(--ink-faint,#6f7d87);margin:0 0 4px}
@media print{nav.toc.rc{display:none}}
</style>"""


def h3s(sec):
    """(start offset, text) of the section's h3 headings that are not inside a finding box."""
    boxes = [m.span() for m in re.finditer(r'<div class="finding[^"]*">.*?</div>', sec, re.S)]
    out = []
    for m in re.finditer(r"<h3[^>]*>(.*?)</h3>", sec, re.S):
        if any(a <= m.start() < b for a, b in boxes):
            continue
        t = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", m.group(1))).strip()
        out.append((m.start(), t))
    return out


def main_figures(spec):
    """Section 2 from main_figures.tsv (see the module docstring)."""
    names = {i: n for h, i, nn, n in SECTIONS}
    with open(spec) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    out = ['<section id="main-figures" data-no="2">', "<h2>Main figures</h2>",
           "<!-- report-contents:main-figures: built from main_figures.tsv; edit that file, not this section -->",
           '<div class="col">', "<p>The figures selected for the body of the text, in the order the sections below "
           "present them. Each is shown again, with its methods, tests and alternative views, in the section it links "
           "to.</p>", "</div>"]
    for k, r in enumerate(rows, start=1):
        imgs = [x.strip() for x in r["figure"].split(" | ")]
        labels = [x.strip() for x in (r.get("label") or "").split(" | ")] if (r.get("label") or "").strip() else []
        if r["section"] not in names:
            raise SystemExit(f"report_contents: main figure {k} links to unknown section {r['section']}")
        if len(imgs) == 1:
            body = f'  <img src="{imgs[0]}" alt="{r["alt"]}">'
        else:
            body = '  <div class="mainpair">' + "".join(
                f'<div>{f"<span class=mainlabel>{labels[i]}</span>" if labels else ""}<img src="{im}" alt="{r["alt"]}"></div>'
                for i, im in enumerate(imgs)) + "</div>"
        out += ['<figure class="mainfig">', body,
                f'  <figcaption><b>Figure {k}.</b> {r["caption"]} <a class="see" href="#{r["section"]}">→ '
                f'{names[r["section"]]}</a></figcaption>', "</figure>"]
    out.append("</section>")
    return "\n".join(out) + "\n"


def build(html, spec=None):
    # Remove everything this script owns, then rebuild it from the page.
    for k in ("style", "contents", "nav"):
        a, b = M(k)
        html = re.sub(re.escape(a) + r".*?" + re.escape(b) + r"\n?", "", html, flags=re.S)
    html = re.sub(r'<a class="toc-anchor" id="[^"]*"></a>\n?', "", html)

    # Standard ids and numbers on every section.
    def fix(m):
        tag, body = m.group(1), m.group(2)
        h = re.search(r"<h2>(.*?)</h2>", body)
        if not h or h.group(1) not in BY_H2:
            raise SystemExit(f"report_contents: unknown section heading {h.group(1) if h else '(none)'}")
        sid, no, _ = BY_H2[h.group(1)]
        t = re.sub(r'\s+(id|data-no)="[^"]*"', "", tag)
        t = t[:-1] + f' id="{sid}" data-no="{no}">'
        return t + body
    html = re.sub(r"(<section\b[^>]*>)(.*?</section>)", fix, html, flags=re.S)

    if spec:
        new = main_figures(spec)
        m = re.search(r'<section[^>]*id="main-figures"[^>]*>.*?</section>\n?', html, re.S)
        if m:
            html = html[:m.start()] + new + html[m.end():]
        else:
            d = re.search(r'<section[^>]*id="design"[^>]*>.*?</section>\n?', html, re.S)
            html = html[:d.end()] + "\n" + new + html[d.end():]
    if 'id="main-figures"' not in html:
        d = re.search(r'<section[^>]*id="design"[^>]*>.*?</section>\n?', html, re.S)
        if not d:
            raise SystemExit("report_contents: no design section to place Main figures after")
        html = html[:d.end()] + "\n" + PLACEHOLDER.replace('<section id="main-figures">',
                                                           '<section id="main-figures" data-no="2">') + html[d.end():]

    # Contents entries and the anchors they link to (inserted back to front).
    items, inserts = [], []
    for m in re.finditer(r'<section[^>]*id="([^"]+)" data-no="(\d)"[^>]*>(.*?)</section>', html, re.S):
        sid, no, sec = m.group(1), m.group(2), m.group(3)
        name = next(n for h, i, nn, n in SECTIONS if i == sid)
        base = m.start(3)
        subs, used, comps, after_maaslin = [], set(), [], False
        for off, text in h3s(sec):
            if SKIP.match(text):
                continue
            hit = next(((n, p) for n, p in SUBS.get(sid, []) if n not in used and re.search(p, text)), None)
            if hit:
                used.add(hit[0])
                aid = f"{sid}-{re.sub(r'[^a-z0-9]+', '-', hit[0].lower()).strip('-')}"
                subs.append((hit[0], aid, []))
                inserts.append((base + off, aid))
                after_maaslin = after_maaslin or hit[0] == "MaAsLin3"
            elif (sid == "da" and after_maaslin and not any(re.search(p, text) for _, p in SUBS["da"])
                  and text.split(":")[0].strip() not in [c[0] for c in comps]):
                label = text.split(":")[0].strip()
                aid = f"da-{re.sub(r'[^a-z0-9]+', '-', label.lower()).strip('-')}"
                comps.append((label, aid))
                inserts.append((base + off, aid))
        if comps:
            subs.append(("By comparison", None, comps))
        items.append((no, sid, name, subs))
    for pos, aid in sorted(inserts, reverse=True):
        html = html[:pos] + f'<a class="toc-anchor" id="{aid}"></a>\n' + html[pos:]

    lines = ['<nav class="contents" aria-label="Contents">', '<p class="contents-title">Contents</p>', "<ol>"]
    for no, sid, name, subs in items:
        lines.append(f'<li><span class="no">{no}</span><a href="#{sid}">{name}</a>')
        if subs:
            lines.append("<ol>")
            for k, (sname, aid, comps) in enumerate(subs, start=1):
                if comps:
                    # One line: the heading links to the first comparison, then each comparison.
                    head = (f'<a href="#{comps[0][1]}">{sname}</a>: '
                            + '<span class="sep"> · </span>'.join(f'<a href="#{a}">{c}</a>' for c, a in comps))
                else:
                    head = f'<a href="#{aid}">{sname}</a>'
                lines.append(f'<li><span class="no">{no}.{k}</span>{head}</li>')
            lines.append("</ol>")
        lines.append("</li>")
    lines += ["</ol>", "</nav>"]
    a, b = M("contents")
    block = a + "\n" + "\n".join(lines) + "\n" + b + "\n"
    if not re.search(r"<nav class=\"(toc|top)\b", html):
        na, nb = M("nav")
        block += (na + '\n<nav class="toc rc" aria-label="Sections">'
                  + "".join(f'<a href="#{sid}">{name}</a>' for no, sid, name, _ in items) + "</nav>\n" + nb + "\n")
    i = html.index("</header>") + len("</header>")
    html = html[:i] + "\n" + block + html[i:].lstrip("\n")
    sa, sb = M("style")
    # Styles in <head> where the page has one, else just before <header>.
    j = html.index("</head>") if "</head>" in html else html.index("<header")
    html = html[:j] + sa + "\n" + STYLE + "\n" + sb + "\n" + html[j:]
    return html


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("report")
    ap.add_argument("--main-figures", default=None)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    spec = a.main_figures or os.path.join(os.path.dirname(os.path.abspath(a.report)), "main_figures.tsv")
    old = open(a.report).read()
    new = build(old, spec if os.path.exists(spec) else None)
    if a.check:
        sys.exit(0 if new == old else 1)
    if new != old:
        open(a.report, "w").write(new)
        print(f"report_contents: updated {a.report}")
    else:
        print(f"report_contents: {a.report} up to date")


if __name__ == "__main__":
    main()
