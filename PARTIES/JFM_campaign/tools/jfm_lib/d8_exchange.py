"""D8: near-grain exchange on the shell r = 0.75 d (plan §3; definition approved in 0c).

The grain is no-flux for S and c (cut cells), so the net flux through a closed
shell is only the storage change: a classical Sherwood number is identically
zero. D8 therefore measures, in the grain frame, on the shell of radius R:
  - content: meltwater in the fluid annulus 0.5 < r < R, M = int c dV / V_g;
  - net flux  N = oint F.n dA, F = (u - U_p) c - grad(c) / Pe_c  (outward > 0);
    the budget dM/dt = -N / V_g is criterion C5;
  - gross exchange F+ = oint max(F'.n, 0) dA and F- = oint min(F'.n, 0) dA, with
    F' = (u - U_p)(q - q_far) - grad(q) / Pe the flux of the anomaly. The shell
    volume flux is ~0 (checked: |oint (u - U_p).n| ~ 1e-5), so N is unchanged,
    but the throughput of the uniform background (large for S and T) no longer
    counts as exchange;
  - exchange Sherwood Sh_ex = F+ Pe d / (A_shell |c_shell - c_far|), with c_far
    the control's horizontal mean at the grain depth and time.
The same F+, F- are reported for S (Pe_S) and T (Pe_T). The grain conducts heat
(conductivity_s = vol_heat_cap_s = 1: thermally transparent), so for T a shell
flux is not a surface Nusselt number; it is reported as an exchange only.

Geometry: crop cell centres; u, v, w on the left faces (x_c - h/2 etc.).
Angular quadrature: Fibonacci sphere (equal weights); radial: Gauss-Legendre.
Interpolation: trilinear.
"""
import numpy as np
from scipy.interpolate import RegularGridInterpolator

from .io import VG
from .pairing import interp

R_SHELL = 0.75


def fibonacci(n):
    i = np.arange(n) + .5
    phi = np.arccos(1 - 2 * i / n)
    th = np.pi * (1 + 5 ** .5) * i
    return np.column_stack([np.cos(th) * np.sin(phi), np.cos(phi), np.sin(th) * np.sin(phi)])  # (x, y, z)


def _local_axes(fr, L):
    X = fr['X']
    xl = (fr['xc'][fr['ix']] - X[0] + L[0] / 2) % L[0] - L[0] / 2
    zl = (fr['zc'][fr['iz']] - X[2] + L[2] / 2) % L[2] - L[2] / 2
    yc = fr['yc']
    hy = yc[1] - yc[0]
    assert np.allclose(np.diff(yc), hy), 'D8 assumes a uniform y grid'
    yl = yc[0] + fr['jy'] * hy - X[1]          # rows outside the domain (NaN data) keep their coordinate
    assert np.all(np.diff(xl) > 0) and np.all(np.diff(zl) > 0) and np.all(np.diff(yl) > 0)
    return xl, yl, zl


def _interp(a, zl, yl, xl):
    return RegularGridInterpolator((zl, yl, xl), a, bounds_error=True)


def exchange(run, n_ang=4000, n_rad=8, R=R_SHELL, frames=None):
    s = run.scales
    pe = dict(c=s['Pe_c'], S=s['Pe_S'], T=s['Pe_T'])
    d = run.deck
    L = [float(d['xmax']) - float(d['xmin']), None, float(d['zmax']) - float(d['zmin'])]
    m = run.mobile()
    ctrl = run.control().profiles()
    n = fibonacci(n_ang)
    A = 4 * np.pi * R ** 2
    w_s = A / n_ang
    gx, gw = np.polynomial.legendre.leggauss(n_rad)
    r_n = 0.5 + (R - 0.5) * (gx + 1) / 2
    w_r = gw * (R - 0.5) / 2
    rows = []
    for k, fr in enumerate(run.crop_frames(fields=('T', 'S', 'c', 'u', 'v', 'w'))):
        if frames is not None and k not in frames:
            continue
        xl, yl, zl = _local_axes(fr, L)
        h = float(xl[1] - xl[0])
        # work in a window of R + 4 cells about the grain (gradients, face shifts and trilinear stencils fit)
        win = lambda a: np.flatnonzero(np.abs(a) <= R + 4 * h)
        sx, sy, sz = win(xl), win(yl), win(zl)
        xl, yl, zl = xl[sx], yl[sy], zl[sz]
        for f in ('T', 'S', 'c', 'u', 'v', 'w'):
            fr[f] = fr[f][np.ix_(sz, sy, sx)]
        t = fr['time']
        U = np.array([np.interp(t, m[:, 0], m[:, j]) for j in (5, 6, 7)])
        P = n * R                                       # shell points (x, y, z) relative to the grain
        q = lambda pts: np.column_stack([pts[:, 2], pts[:, 1], pts[:, 0]])
        vel = np.column_stack([_interp(fr['u'], zl, yl, xl - h / 2)(q(P)),
                               _interp(fr['v'], zl, yl - h / 2, xl)(q(P)),
                               _interp(fr['w'], zl - h / 2, yl, xl)(q(P))]) - U
        un = (vel * n).sum(1)
        row = dict(t=t, output=fr['output'], depth=run.y_interface - fr['X'][1], Up=U.tolist(),
                   shell_volume_flux=float(un.sum() * w_s))
        for f in ('c', 'S', 'T'):
            a = fr[f]
            fld = {'c': 'mean_tracer', 'S': 'mean_S', 'T': 'mean_T'}[f]
            far = interp(ctrl['t'], ctrl[fld], t)[0]
            row[f'{f}_far'] = float(np.interp(fr['X'][1], ctrl['y'], far))
            gz_, gy_, gx_ = np.gradient(a, h)
            val = _interp(a, zl, yl, xl)(q(P))
            grad = np.column_stack([_interp(g, zl, yl, xl)(q(P)) for g in (gx_, gy_, gz_)])
            Fn = un * val - (grad * n).sum(1) / pe[f]
            Fa = un * (val - row[f'{f}_far']) - (grad * n).sum(1) / pe[f]
            row[f'{f}_valid'] = bool(np.all(np.isfinite(Fn)))
            row[f'{f}_net'] = float(Fn.sum() * w_s)
            row[f'{f}_gross_out'] = float(np.clip(Fa, 0, None).sum() * w_s)
            row[f'{f}_gross_in'] = float(np.clip(Fa, None, 0).sum() * w_s)
            row[f'{f}_adv_net'] = float((un * val).sum() * w_s)
            row[f'{f}_shell_mean'] = float(val.mean())
            # annulus content 0.5 < r < R (fluid only for c, S; T conducts through the grain)
            cont = 0.0
            for rr, wr in zip(r_n, w_r):
                cont += wr * rr ** 2 * (4 * np.pi / n_ang) * _interp(a, zl, yl, xl)(q(n * rr)).sum()
            row[f'{f}_annulus'] = float(cont / VG)
            dc = abs(row[f'{f}_shell_mean'] - row[f'{f}_far'])
            row[f'{f}_Sh_ex'] = float(row[f'{f}_gross_out'] * pe[f] / (A * dc)) if dc > 0 else float('nan')
        rows.append(row)
    return rows


def budget(rows, f='c', min_depth=1.5):
    """C5: per frame interval, Delta M (annulus content, V_g) against -int N dt / V_g (trapezoid).
    Returns the intervals with both ends at grain depth >= min_depth (shell clear of the ice)."""
    out = []
    for a, b in zip(rows[:-1], rows[1:]):
        if min(a['depth'], b['depth']) < min_depth:
            continue
        dt = b['t'] - a['t']
        dM = b[f'{f}_annulus'] - a[f'{f}_annulus']
        flux = -.5 * (a[f'{f}_net'] + b[f'{f}_net']) * dt / VG
        out.append(dict(t0=a['t'], t1=b['t'], dM=dM, minus_flux=flux))
    return out
