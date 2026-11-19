"""Sum ASV counts onto their taxonomy path at a fixed rank.

Moved here from plot_untestable_heatmap.py (now in retired/), which F03a, F03b and D04a imported it from."""

LEVEL = 7


def collapse(table, tax):
    """Sum ASV counts onto their first LEVEL taxonomy ranks, as collapse_to_level() does."""
    def path(t):
        if not isinstance(t, str):
            return None
        parts = [p.strip() for p in t.split(";") if p.strip()]
        return ";".join(parts[:LEVEL]) if parts else None
    paths = tax.reindex(table.index).map(path)
    return table[paths.notna()].groupby(paths[paths.notna()]).sum()
