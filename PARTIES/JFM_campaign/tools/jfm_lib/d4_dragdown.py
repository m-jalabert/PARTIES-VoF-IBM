"""D4: meltwater excess below planes, M_D/V_g, against time and grain depth (plan §3)."""
import numpy as np

from .io import VG
from .pairing import PLANES


def on_depth(p, D, z):
    return np.interp(z, p.grain_depth, p.penetration[D])


def dragdown(p):
    """Peak of M_D and the grain depth / time of the peak, for every plane."""
    out = {}
    for D in PLANES:
        m = p.penetration[D]
        i = int(np.argmax(m))
        out[D] = dict(peak_gv=float(m[i]), t_peak=float(p.t[i]), grain_depth_at_peak=float(p.grain_depth[i]),
                      final_gv=float(m[-1]))
    return out


def compare(pairs, n=1200):
    """P1b 24/32 comparison: curves on a common grain-depth axis 2 d .. shared final depth;
    difference = max |a - b| / max |a| (a = first pair)."""
    z = np.linspace(2, min(p.grain_depth[-1] for p in pairs), n)
    out = {}
    for D in PLANES:
        v = [on_depth(p, D, z) for p in pairs]
        out[D] = dict(z=z, curves=v, peaks=[float(x.max()) for x in v],
                      diff_pct=float(np.max(np.abs(v[1] - v[0])) / np.max(np.abs(v[0])) * 100))
    return out


def final_profile(p):
    """Excess meltwater per unit depth at t_end, in V_g per d."""
    h = np.median(np.diff(p.y))
    return p.depth, p.tracer_diff[-1] / (VG * h)
