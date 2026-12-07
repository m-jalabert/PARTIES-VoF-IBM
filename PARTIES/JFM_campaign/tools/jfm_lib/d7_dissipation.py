"""D7: viscous dissipation integral (liquid-weighted, from the profiles) and its
cumulative, per grain volume (plan §3)."""
import numpy as np

from .io import VG


def dissipation(p):
    e = p.eps_grain / VG
    cum = np.r_[0, np.cumsum(.5 * (e[1:] + e[:-1]) * np.diff(p.t))]
    return dict(t=p.t, eps_per_Vg=e, cumulative=cum, accumulated=float(cum[-1]),
                control_peak=float(p.eps_control.max() / VG))
