#!/usr/bin/env python3
"""C4: ice-thickness maps against the profile ice_volume, and the map-derived
excess ice loss against the publication value. Also writes the two QA figures
and their figdata.

    python check_maps.py
"""
import json
import sys
from pathlib import Path

import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
STEP = HERE.parent
sys.path.insert(0, str(STEP.parents[1] / 'tools'))
from registry import find  # noqa: E402

PKG = STEP.parents[2] / 'testcases/ECCO_TESTS/StageB3_scenarios/P1b_shelf/media/cut_pair_24_32'
PAIRS = {'24': ('R0_n24', 'R0_n24_ctrl'), '32': ('R0_n32', 'R0_n32_ctrl')}
TEND = 8.3


def red(case):
    return Path(find(case)[0]['paths']['project'])


def profile_ice(path):
    """Box-integrated ice volume per profile time (sum over the y rows)."""
    names = path.open().readline().strip().split(',')
    a = np.loadtxt(path, delimiter=',', skiprows=1)
    ny = len(np.unique(a[:, names.index('y')]))
    a = a.reshape(-1, ny, len(names))
    return a[:, 0, 0], a[:, :, names.index('ice_volume')].sum(axis=1)


def main():
    pub = json.loads((PKG / 'publication_summary.json').read_text())
    rep, fig_data = dict(criterion='C4'), {}
    for k, (case, ctrl) in PAIRS.items():
        r, c = red(case), red(ctrl)
        with h5py.File(r / 'ice_thickness.h5', 'r') as h:
            H, t = h['h_ice'][:], h['time'][:]
            dx, dz = h.attrs['dx'], h.attrs['dz']
            xc, zc = h['grid/xc'][:], h['grid/zc'][:]
            gx = h['grain_x'][:]
        vol_map = H.sum(axis=(1, 2)) * dx * dz
        tp, vp = profile_ice(r / 'timeseries' / 'ecco_profiles.csv')
        idx = np.searchsorted(tp, t)
        exact = np.abs(tp[np.minimum(idx, len(tp) - 1)] - t) < 1e-10
        vref = np.where(exact, vp[np.minimum(idx, len(tp) - 1)], np.interp(t, tp, vp))
        rel = np.abs(vol_map - vref) / vref
        # control: area-scaled strip loss from its profiles (strip outputs are every 2.0 only)
        tc, vc = profile_ice(c / 'run' / 'ecco_profiles.csv')
        with h5py.File(c / 'ice_thickness.h5', 'r') as h:
            area_c = h['h_ice'].shape[1] * h['h_ice'].shape[2] * dx * dz   # same cell size as the grain run
        area_g = H.shape[1] * H.shape[2] * dx * dz
        n = int(np.argmin(np.abs(t - TEND)))
        loss_g = vol_map[0] - vol_map[n]
        loss_c = (np.interp(t[0], tc, vc) - np.interp(t[n], tc, vc)) * area_g / area_c
        excess = loss_g - loss_c
        ref = pub['melting'][k]['additional_loss_d3']
        # footprint: grain thickness change minus the control's mean thickness change (d)
        dh_c = (np.interp(t[n], tc, vc) - np.interp(t[0], tc, vc)) / area_c
        foot = (H[n] - H[0]) - dh_c
        fig_data[k] = dict(foot=foot, xc=xc, zc=zc, grain=gx[n], t=t[n])
        rep[case] = dict(outputs=len(t), outputs_with_exact_profile_row=int(exact.sum()),
                         max_rel_ice_volume_mismatch=float(rel.max()),
                         time_compared=float(t[n]), map_excess_ice_loss_d3=float(excess),
                         publication_excess_ice_loss_d3=ref, rel_diff=float(abs(excess - ref) / ref),
                         footprint_integral_d3=float(-foot.sum() * dx * dz))
    rep['c4a_pass'] = all(rep[p[0]]['max_rel_ice_volume_mismatch'] <= 1e-8 for p in PAIRS.values())
    rep['c4b_pass'] = all(rep[p[0]]['rel_diff'] <= 5e-3 for p in PAIRS.values())
    rep['pass'] = rep['c4a_pass'] and rep['c4b_pass']
    (STEP / 'results' / 'check_maps.json').write_text(json.dumps(rep, indent=1))
    print(json.dumps(rep, indent=1))

    (STEP / 'figdata').mkdir(exist_ok=True); (STEP / 'figures').mkdir(exist_ok=True)
    np.savez_compressed(STEP / 'figdata' / 'qa_ice_map.npz',
                        **{f'{k}_{q}': v[q] for k, v in fig_data.items() for q in ('foot', 'xc', 'zc', 'grain', 't')})
    fig, axs = plt.subplots(1, 2, figsize=(9, 4), constrained_layout=True)
    vmax = max(np.abs(-v['foot'] * 1e3).max() for v in fig_data.values())
    for ax, (k, v) in zip(axs, fig_data.items()):
        im = ax.pcolormesh(v['xc'], v['zc'], -v['foot'] * 1e3, cmap='RdBu_r', vmin=-vmax, vmax=vmax, shading='nearest')
        ax.plot(v['grain'][0], v['grain'][2], 'k+', ms=10)
        ax.set_aspect('equal'); ax.set_xlabel('x / d'); ax.set_ylabel('z / d')
        ax.set_title(f'{k}/d, t* = {v["t"]:.3f}: extra ice loss (grain - control)')
    fig.colorbar(im, ax=axs, label=r'$-\delta h_I$ / $10^{-3}$ d')
    fig.savefig(STEP / 'figures' / 'qa_ice_map.png', dpi=150)
    sys.exit(0 if rep['pass'] else 1)


if __name__ == '__main__':
    main()
