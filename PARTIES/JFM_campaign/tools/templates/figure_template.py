#!/usr/bin/env python3
"""TEMPLATE for one paper figure (copy to steps/<N>_<step>/<id>_<slug>/scripts/figNN_<topic>_<group>.py).
Examples: steps/0_infrastructure/0c_analysis_lib/scripts/fig02_footprint_R0.py, fig04_..., fig06_...

Rules (plan §6.3, 0c results/jfm_guidelines.md): drawn at print width (J.figure 'full' /
'two_thirds' / 'half'); jfm.mplstyle only (no font or size overrides below 8 pt); 24/d and 32/d
via J.res_line; colours AND line styles distinguish series; panel labels via J.label;
J.save writes the vector PDF + PNG preview and checks fonts and size.
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STEP = HERE.parent
sys.path.insert(0, str(STEP.parents[2] / 'tools'))
NAME = 'figNN_<topic>_<group>'


def make_figdata():
    from jfm_lib import Pair  # noqa: F401
    out = {}                                           # arrays needed to redraw the figure, nothing else
    np.savez_compressed(STEP / 'figdata' / f'{NAME}.npz', **out)


def plot():
    from jfm_lib import jfmfig as J
    f = np.load(STEP / 'figdata' / f'{NAME}.npz')  # noqa: F841
    fig, ax = J.figure('full', aspect=0.4, ncols=2)
    J.label(ax)
    return J.save(fig, STEP / 'figures' / NAME)


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('--plot-only', action='store_true')
    if not a.parse_args().plot_only:
        make_figdata()
    print(plot())
