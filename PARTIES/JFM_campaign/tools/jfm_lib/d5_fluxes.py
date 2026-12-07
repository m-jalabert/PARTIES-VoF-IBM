"""D5: horizontally averaged advective covariance fluxes <v'q'> of T, S, c at the
times the grain passes given depths, and wake-window integrals (plan §3).

Fields in ecco_profiles.csv: flux_vT, flux_vS, flux_vtracer (dimensionless).
"""
import numpy as np

FIELDS = {'T': 'flux_vT', 'S': 'flux_vS', 'c': 'flux_vtracer'}
WAKE = (-1.5, 6.0)     # (y - y_p)/d window: 1.5 d below to 6 d above the grain centre


def profile_at_depth(run, field, depth):
    """(y - y_p, flux) when the grain centre is `depth` d below the interface."""
    from .pairing import interp
    tm = run.time_at_depth(depth)
    P = run.profiles()
    f = interp(P['t'], P[field], tm)[0]
    return P['y'] - (run.y_interface - depth), f, tm


def wake_integral(run, field, depth, window=WAKE):
    yr, f, _ = profile_at_depth(run, field, depth)
    sel = (yr >= window[0]) & (yr <= window[1]) & np.isfinite(f)
    return float(np.trapezoid(f[sel], yr[sel]))


def compare_publication(runs, field, depth):
    """P1b definition (figure 03): b on its own grid, a interpolated onto it; rows more than
    2 d below the interface and above y = 3.5; max |a - b| / max(max|a|, max|b|)."""
    a_run, b_run = runs
    ya, fa, _ = profile_at_depth(a_run, field, depth)
    yb, fb, _ = profile_at_depth(b_run, field, depth)
    # profile_at_depth returns y - y_p; restore absolute y for the masks (same y_p for both)
    yp = b_run.y_interface - depth
    Ya, Yb = ya + (a_run.y_interface - depth), yb + yp
    a = np.interp(Yb, Ya, fa)
    valid = (b_run.y_interface - Yb > 2) & (Yb > 3.5) & np.isfinite(a) & np.isfinite(fb)
    return float(np.max(np.abs(a[valid] - fb[valid])) / max(np.max(abs(a[valid])), np.max(abs(fb[valid]))) * 100)


def worst_difference(runs, depths=(4, 8, 12, 16), fields=('flux_vT', 'flux_vS', 'flux_vtracer')):
    """P1b figure-06 definition: both profiles on the second run's grid, common normaliser."""
    from .pairing import interp
    out = []
    yy = runs[1].profiles()['y']
    for dep in depths:
        for field in fields:
            vals = []
            for r in runs:
                P = r.profiles()
                f = interp(P['t'], P[field], r.time_at_depth(dep))[0]
                vals.append(np.interp(yy, P['y'], f))
            mask = (runs[1].y_interface - yy > 2) & (yy > 3.5) & np.isfinite(vals[0]) & np.isfinite(vals[1])
            den = max(np.max(abs(v[mask])) for v in vals)
            out.append(100 * np.max(abs(vals[0][mask] - vals[1][mask])) / den)
    return float(max(out)), out
