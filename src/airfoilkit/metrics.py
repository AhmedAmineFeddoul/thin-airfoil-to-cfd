"""Comparison metrics, computed the same way for every model and the data.

a0       lift slope [1/deg], least-squares line through cl(alpha) on [-2, 8] deg
aL0      zero-lift angle [deg] from that line
x_ac     aerodynamic centre, x_ac/c = -m0/a0 + 0.25 with m0 = d(cm_c/4)/d(alpha) on the same range
cm_ac    moment about the a.c. = cm_c/4 at zero lift (independent of the reference point there)
cl_max   largest cl in the polar, and the angle where it occurs
cd_min   smallest cd in the polar
"""
from __future__ import annotations

import numpy as np


def linear_metrics(alpha, cl, cm=None, lo=-2.0, hi=8.0):
    alpha, cl = np.asarray(alpha, float), np.asarray(cl, float)
    m = (alpha >= lo - 1e-9) & (alpha <= hi + 1e-9) & np.isfinite(cl)
    a0, b = np.polyfit(alpha[m], cl[m], 1)
    out = {"a0_per_deg": a0, "aL0_deg": -b / a0, "n_fit": int(m.sum())}
    if cm is not None:
        cm = np.asarray(cm, float)
        mm = m & np.isfinite(cm)
        m0, c0 = np.polyfit(alpha[mm], cm[mm], 1)
        out["x_ac"] = -m0 / a0 + 0.25
        out["cm_ac"] = m0 * out["aL0_deg"] + c0
    return out


def stall_metrics(alpha, cl):
    alpha, cl = np.asarray(alpha, float), np.asarray(cl, float)
    i = int(np.nanargmax(cl))
    return {"cl_max": float(cl[i]), "alpha_clmax_deg": float(alpha[i])}


def pct_err(model, ref):
    return 100.0 * (model - ref) / abs(ref) if ref not in (0, None) and np.isfinite(ref) else np.nan
