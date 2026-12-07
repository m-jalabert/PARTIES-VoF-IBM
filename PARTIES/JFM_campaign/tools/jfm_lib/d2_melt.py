"""D2: excess ice loss (grain - area-scaled control), enhancement %, melt rates (plan §3).

Volumes in d^3; `excess_gv` in grain volumes. Interval-mean rates use ten
equal intervals of [0, t_end] (slopes of volume loss, not point derivatives),
as in P1b.
"""
import numpy as np

from .io import VG
from .pairing import interp


def melt(p, n_intervals=10):
    s = p.run.scales
    area = p.run.area
    edges = np.linspace(0, p.t_end, n_intervals + 1)
    retreat = interp(p.t, p.melt_grain, edges) / area * s['d_m'] * 1e6
    retreat_c = interp(p.t, p.melt_control, edges) / area * s['d_m'] * 1e6
    rate = np.diff(retreat) / (np.diff(edges) * s['t_s'])
    rate_c = np.diff(retreat_c) / (np.diff(edges) * s['t_s'])
    valid = p.t >= .1
    enh = 100 * p.melt_excess[valid] / p.melt_control[valid]
    return dict(edges=edges, mid=.5 * (edges[:-1] + edges[1:]), rate_um_s=rate, rate_control_um_s=rate_c,
                t_enh=p.t[valid], enhancement_pct=enh,
                net_ice_loss_d3=float(p.melt_grain[-1]), control_loss_d3=float(p.melt_control[-1]),
                additional_loss_d3=float(p.melt_excess[-1]), additional_loss_grain_volumes=float(p.melt_excess[-1] / VG),
                enhancement_percent=float(enh[-1]),
                equivalent_retreat_um=float(p.melt_grain[-1] / area * s['d_m'] * 1e6),
                additional_retreat_nm=float(p.melt_excess[-1] / area * s['d_m'] * 1e9),
                interval_mean_rate_first_um_s=float(rate[0]), interval_mean_rate_last_um_s=float(rate[-1]),
                late_rate_enhancement_pct=float(100 * (rate[-1] - rate_c[-1]) / rate_c[-1]))


def excess_rate(p):
    """Excess melt rate d(Delta V_I)/dt in d^3 per unit time (central differences on the profile times)."""
    return np.gradient(p.melt_excess, p.t)
