"""D1: grain depth, speed, w/w_SN against depth, and the drag coefficient (plan §3).

Units: lengths d, speeds U_ref, times d/U_ref, fluid density rho_0 = 1.
Quasi-steady drag: buoyant weight = drag, (rho_s - 1) V_g g = C_D (1/2) w^2 (pi/4),
with (rho_s - 1) g = Ga^2 / Re^2 in these units, gives C_D = (4/3) Ga^2 / Re_p^2,
Re_p = w Re. The acceleration term rho_s dw/dt is reported as a fraction of the
buoyant weight (`accel_fraction`); added mass and density anomalies of the
fluid are not included (they are part of what C_D absorbs).
"""
import numpy as np

from .pairing import interp


def schiller_naumann(re):
    re = np.asarray(re, float)
    return 24.0 / re * (1 + 0.15 * re ** 0.687)


def settling(run, t_end):
    """Final state at t_end (interpolated) and the drag coefficient there."""
    s = run.scales
    gt, gz, gw = run.grain()
    qt = np.r_[gt[gt < t_end], t_end]
    zz, ww = interp(gt, gz, qt), interp(gt, gw, qt)
    w_end = float(ww[-1])
    re_p = w_end * s['Re']
    cd = 4.0 / 3.0 * s['Ga'] ** 2 / re_p ** 2
    # dw/dt over the last 0.5 time units (a straight-line fit; the motion is near terminal)
    sel = (gt > t_end - 0.5) & (gt <= t_end)
    dwdt = float(np.polyfit(gt[sel], gw[sel], 1)[0]) if sel.sum() > 2 else float('nan')
    weight = s['Ga'] ** 2 / s['Re'] ** 2          # (rho_s - 1) g
    return dict(t=qt, depth=zz, speed=ww,
                final_depth_d=float(zz[-1]), final_speed_U=w_end, max_speed_U=float(ww.max()),
                final_speed_mm_s=w_end * s['U_m_s'] * 1000, final_depth_mm=float(zz[-1]) * s['d_m'] * 1000,
                max_speed_mm_s=float(ww.max()) * s['U_m_s'] * 1000,
                w_over_wSN=w_end / s['w_SN'], Re_p=re_p, C_D=cd, C_D_SN=float(schiller_naumann(re_p)),
                C_D_over_SN=cd / float(schiller_naumann(re_p)),
                accel_fraction=s['rho_s'] * dwdt / weight)


def speed_vs_depth(run, z):
    gt, gz, gw = run.grain()
    return np.interp(z, gz, gw)


def speed_difference_percent(pairs):
    """Max |w_a - w_b| over depth 2 d .. common final depth, over max speed (P1b definition)."""
    z = np.linspace(2, min(p.grain_depth[-1] for p in pairs), 1200)
    sp = [speed_vs_depth(p.run, z) for p in pairs]
    return float(100 * np.max(abs(sp[0] - sp[1])) / max(v.max() for v in sp))
