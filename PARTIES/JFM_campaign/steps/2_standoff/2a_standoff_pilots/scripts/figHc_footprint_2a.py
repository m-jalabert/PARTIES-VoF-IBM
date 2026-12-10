#!/usr/bin/env python3
"""H-c (2a): extra ice loss over the control's mean thinning (%), at t* = 2 and at D16, for
g = 0.25, 0.35 (R0) and 3 d; shared colour scale per row; circle at the grain radius about
the release point. Reads figdata/2a_metrics.npz (analyse_2a.py)."""
import numpy as np

from _setup import STEP

NAME = 'figHc_footprint_2a'
KEYS = (('H025', r'$g=0.25\,d$'), ('R0', r'$g=0.35\,d$'), ('H300', r'$g=3\,d$'))


def plot():
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
    from jfm_lib import jfmfig as J
    f = np.load(STEP / 'figdata' / '2a_metrics.npz')
    cmap = LinearSegmentedColormap.from_list('bwv', ['#0072B2', '#FFFFFF', '#D55E00'])
    fig, ax = plt.subplots(2, 3, figsize=(J.WIDTH['full'], J.WIDTH['full'] * 0.66), constrained_layout=True)
    for i, tag in enumerate(('t2', 'D16')):
        E = {k: 100 * f[f'{k}_loss_{tag}'] / f[f'{k}_thin_{tag}'] for k, _ in KEYS}
        lim = max(np.percentile(np.abs(v), 99.5) for v in E.values())
        norm = TwoSlopeNorm(0, -lim, lim)
        for j, (k, lab) in enumerate(KEYS):
            a = ax[i, j]
            im = a.pcolormesh(f[f'{k}_xc'], f[f'{k}_zc'], E[k], cmap=cmap, norm=norm, shading='auto', rasterized=True)
            X0 = f[f'{k}_release']
            a.add_patch(plt.Circle((X0[0], X0[2]), 0.5, fill=False, lw=.6, color='k'))
            a.set_aspect('equal'); a.set_xticks([0, 4, 8]); a.set_yticks([0, 4, 8])
            a.set_title(f"{lab}, {'$t^*=2$' if tag == 't2' else 'D16'}", fontsize=8)
            if j == 0:
                a.set_ylabel(r'$z/d$')
            if i == 1:
                a.set_xlabel(r'$x/d$')
        fig.colorbar(im, ax=ax[i, :], shrink=.9, label=r'extra loss / control thinning (%)')
    J.label(ax.ravel())
    return J.save(fig, STEP / 'figures' / NAME)


if __name__ == '__main__':
    print(plot())
