"""95% normal-data ellipse for one group on a PCoA panel (shared by the grouped and
tumour-volume figures). Like ggplot2's stat_ellipse(type = "norm"): the group's
covariance scaled to the chi-square 95% quantile with 2 df. Groups under 3 points get
none, since two points cannot define a spread in two directions."""
import numpy as np
from matplotlib.patches import Ellipse

CHI2_95_2DF = 5.991464547107979


def ellipse(ax, x, y, color):
    x, y = np.asarray(x, float), np.asarray(y, float)
    if len(x) < 3:
        return
    vals, vecs = np.linalg.eigh(np.cov(x, y))
    vals = np.clip(vals, 0, None)
    angle = np.degrees(np.arctan2(vecs[1, 1], vecs[0, 1]))
    w, h = 2 * np.sqrt(CHI2_95_2DF * vals[::-1])
    ax.add_patch(Ellipse((x.mean(), y.mean()), w, h, angle=angle, facecolor=color, alpha=0.10,
                         edgecolor=color, lw=1.1, zorder=1))
    ax.update_datalim(Ellipse((x.mean(), y.mean()), w, h, angle=angle).get_verts())
    ax.autoscale_view()
