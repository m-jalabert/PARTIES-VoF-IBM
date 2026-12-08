#!/usr/bin/env python3
"""QA figure: one grain-following crop frame (meltwater tracer c and salinity S
on the crop's mid z-plane) for 24/d and 32/d at the same output, from the
reduced products only. figdata/qa_crop.npz + figures/qa_crop.png."""
import sys
from pathlib import Path

import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

STEP = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(STEP.parents[2] / 'tools'))
from registry import find  # noqa: E402

OUTPUT = 40          # t* ~ 4.0, grain ~ 8 d below the interface


def frame(case):
    red = Path(find(case)[0]['paths']['reduced'])
    with h5py.File(red / 'grain_crop.h5', 'r') as h:
        i = list(h['output'][:]).index(OUTPUT)
        mid = h['c'].shape[1] // 2
        out = dict(c=h['c'][i, mid], S=h['S'][i, mid], cs=h['C_S'][i, mid],
                   x=h['grid/xc'][:][h['ix'][i]], y=h['grid/yc'][:][np.clip(h['jy'][i], 0, len(h['grid/yc']) - 1)],
                   t=float(h['time'][i]), grain=h['grain_x'][i])
    return out


def main():
    d = {k: frame(c) for k, c in (('24', 'R0_n24'), ('32', 'R0_n32'))}
    (STEP / 'figdata').mkdir(exist_ok=True)
    np.savez_compressed(STEP / 'figdata' / 'qa_crop.npz', **{f'{k}_{q}': v[q] for k, v in d.items() for q in v})
    fig, axs = plt.subplots(1, 4, figsize=(11, 5.5), constrained_layout=True)
    for j, (k, v) in enumerate(d.items()):
        x, y = v['x'] - v['grain'][0], v['y'] - v['grain'][1]
        for m, (q, cmap, lab) in enumerate((('c', 'viridis', 'meltwater tracer c'), ('S', 'cividis', 'S (dimensionless)'))):
            ax = axs[2 * j + m]
            im = ax.pcolormesh(x, y, v[q], cmap=cmap, shading='nearest')
            ax.contour(x, y, v['cs'], [0.5], colors='w', linewidths=0.8)
            ax.set_aspect('equal'); ax.set_xlabel('x - x_p (d)')
            ax.set_title(f'{k}/d: {q}, t* = {v["t"]:.2f}', fontsize=9)
            fig.colorbar(im, ax=ax, shrink=0.6, label=lab)
    axs[0].set_ylabel('y - y_p (d)')
    fig.savefig(STEP / 'figures' / 'qa_crop.png', dpi=130)


if __name__ == '__main__':
    main()
