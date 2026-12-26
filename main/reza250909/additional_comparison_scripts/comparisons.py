"""The report's five comparisons, read from comparisons.tsv (shared with the R scripts).

A pair "<ref> vs <treat>" puts the treated group on the positive side; the
interaction is the Diet x Radiation term (positive: radiation raises a feature
more on SCFAs than on the control diet).
"""
import csv
import os

_HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(_HERE, "comparisons.tsv")) as fh:
    ALL = [dict(r) for r in csv.DictReader(fh, delimiter="\t")]
PAIRS = [c for c in ALL if c["key"] != "interaction"]
INTERACTION = next(c for c in ALL if c["key"] == "interaction")
LABELS = [c["label"] for c in ALL]
BY_LABEL = {c["label"]: c for c in ALL}


def question(c):
    """Section heading for one comparison, e.g. 'Ctrl vs IR: untreated vs standard of care'."""
    return f"{c['label']}: {c['description']}"
