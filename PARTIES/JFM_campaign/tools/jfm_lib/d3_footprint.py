"""D3: ice-loss footprint (plan §3; definition approved in 0c).

    delta_h(x, z, t) = [h_I(t) - h_I(t0)]_grain - [h_I(t) - h_I(t0)]_control-mean

h_I is the ice thickness map of the reduced product (sum over y of the ice
fraction). Each run is referenced to its own t0 (default t0 = 0), which
removes the set-up offset above the grain found in 0b. The control is a
horizontally uniform strip; its mean thickness change is taken from its
profiles (ice_volume / area, every 10 steps), so it is known at every map time
without interpolating its sparse 3-D outputs.

Sign: delta_h < 0 where the grain run lost MORE ice. `loss = -delta_h` is the
extra ice loss (d). Its box integral equals -(excess ice loss) of D2 exactly
(criterion C4).

Footprint radius r50: radius of the disc about the release point (x, z of the
grain at t = 0, periodic distances) that holds 50% of the box-integrated extra
loss. For a box-filling (uniform) loss r50 = sqrt(A / (2 pi)) (3.19 d for the
8 x 8 d box): r50 close to that value means the footprint is not localised.
"""
import numpy as np

from .pairing import interp


def control_dh(p, times, t0=0.0):
    C = p.ctrl.profiles()
    ice = C['ice_volume'].sum(1) / p.ctrl.area
    return interp(C['t'], ice, times) - interp(C['t'], ice, t0)[0]


def footprint(p, t0=0.0):
    m = p.run.ice_map()
    t, h = m['time'], m['h']
    keep = t <= p.t_end + 1e-9
    t, h = t[keep], h[keep]
    i0 = int(np.argmin(abs(t - t0)))
    assert abs(t[i0] - t0) < 0.051, f'no ice map within 0.05 of t0 = {t0}'
    dh = h - h[i0] - (control_dh(p, t, t[i0]))[:, None, None]
    xc, zc = m['xc'], m['zc']
    X0 = m['grain_x'][0]
    Lx = float(p.run.deck['xmax']) - float(p.run.deck['xmin'])
    Lz = float(p.run.deck['zmax']) - float(p.run.deck['zmin'])
    dx = np.abs(xc[:, None] - X0[0]).ravel()
    dz = np.abs(zc[:, None] - X0[2]).ravel()
    dx, dz = np.minimum(dx, Lx - dx), np.minimum(dz, Lz - dz)
    r = np.hypot(dz[:, None], dx[None, :])          # [z, x]
    cell = (xc[1] - xc[0]) * (zc[1] - zc[0])
    return dict(t=t, t0=float(t[i0]), dh=dh, loss=-dh, xc=xc, zc=zc, r=r, cell=cell,
                release=X0, area=Lx * Lz, output=m['output'][keep])


def integral(F, n):
    """Box integral of the extra loss at frame n (d^3)."""
    return float(F['loss'][n].sum() * F['cell'])


def radial(F, n, dr=None):
    """Azimuthal mean of the extra loss in annuli about the release point."""
    dr = dr or float(F['xc'][1] - F['xc'][0])
    rmax = np.sqrt(F['area']) / 2
    edges = np.arange(0, rmax + dr, dr)
    k = np.digitize(F['r'].ravel(), edges) - 1
    L = F['loss'][n].ravel()
    prof = np.array([L[k == i].mean() if np.any(k == i) else np.nan for i in range(len(edges) - 1)])
    return .5 * (edges[1:] + edges[:-1]), prof


def r50(F, n, frac=0.5):
    """Footprint radius holding `frac` of the box-integrated extra loss (NaN if the total <= 0)."""
    r, L = F['r'].ravel(), F['loss'][n].ravel() * F['cell']
    o = np.argsort(r, kind='stable')
    cum = np.cumsum(L[o])
    tot = cum[-1]
    if tot <= 0:
        return float('nan')
    i = int(np.argmax(cum >= frac * tot))
    return float(r[o][i])


def r50_uniform(F, frac=0.5):
    return float(np.sqrt(frac * F['area'] / np.pi))


def centre_ratio(F, n, radius=0.5):
    """Mean extra loss within `radius` of the release point over the box mean."""
    L = F['loss'][n]
    return float(L[F['r'] < radius].mean() / L.mean())


def local_rate_ratio(p, ta, tb, radius=0.5):
    """Melt (thinning) rate above the release point over the box mean, grain run only, ta..tb."""
    m = p.run.ice_map()
    t, h = m['time'], m['h']
    a, b = int(np.argmin(abs(t - ta))), int(np.argmin(abs(t - tb)))
    F = footprint(p)
    thin = h[a] - h[b]
    return float(thin[F['r'] < radius].mean() / thin.mean()), float(t[a]), float(t[b])
