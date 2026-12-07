"""D6: grain-induced change of the mean S and T profiles at t_end (plan §3).
Dimensional: S in g/kg, T in K. D6b (sorted background potential energy) is
deferred to step 1 (it needs the 3-D snapshots; they exist)."""
import numpy as np


def anomaly(p, field):
    """(depth, grain - control) of mean_S or mean_T at t_end, 0.3 <= depth <= 20 d, finite rows."""
    s = p.run.scales
    scale = s['S_ref_g_kg'] if field == 'mean_S' else s['DeltaT_K']
    diff = (p.row('grain', field, p.t_end) - p.row('control', field, p.t_end)) * scale
    keep = (p.depth >= .3) & (p.depth <= 20) & np.isfinite(diff)
    return p.depth[keep], diff[keep]


def max_abs_change(p, field):
    return float(np.max(np.abs(anomaly(p, field)[1])))
