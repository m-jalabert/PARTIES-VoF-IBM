#!/usr/bin/env python3
"""TEMPLATE (copy to steps/<N>_<step>/<id>_<slug>/scripts/analyze_<group>.py). Plan §6.3, P6.

Order: figdata first (from reduced products only, through jfm_lib), then the
figures (from figdata only), then the ledger (from jfm_lib / figdata).

    python analyze_<group>.py [--plot-only]
"""
import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
STEP = HERE.parent                                     # steps/<N>_<step>/<id>_<slug>
sys.path.insert(0, str(STEP.parents[2] / 'tools'))
from jfm_lib import Pair  # noqa: E402
from jfm_lib import d2_melt as d2, d4_dragdown as d4  # noqa: E402,F401
from jfm_lib.ledger import Ledger  # noqa: E402

SUBSTEP = '<id>'                                       # e.g. '2a'
CASES = ['<case>_n24']                                 # registered cases (registry.py --find)


def figdata():
    out = {}
    for case in CASES:
        p = Pair(case)                                 # grain - matched control, ends at D16
        out[f'{case}__t'] = p.t
        out[f'{case}__excess_gv'] = p.melt_excess / (np.pi / 6)
    np.savez_compressed(STEP / 'figdata' / 'figXX_<topic>_<group>.npz', **out)


def figures():
    from jfm_lib import jfmfig as J
    f = np.load(STEP / 'figdata' / 'figXX_<topic>_<group>.npz')
    fig, ax = J.figure('full', aspect=0.4)
    for case in CASES:
        ax.plot(f[f'{case}__t'], f[f'{case}__excess_gv'], label=case)
    ax.set_xlabel(r'$t^*$')
    ax.legend()
    J.save(fig, STEP / 'figures' / 'figXX_<topic>_<group>')


def ledger():
    L = Ledger(SUBSTEP)
    for case in CASES:
        p = Pair(case)
        L.add(f'<GROUPVALUE>.melt.excess_ice_loss.{case.split("_")[-1]}', float(p.melt_excess[-1]), unit='d^3',
              definition='grain - area-scaled control ice-volume loss at D16',
              source=f'steps/<N>_<step>/<id>_<slug>/scripts/{Path(__file__).name}')
    L.write()


if __name__ == '__main__':
    a = argparse.ArgumentParser()
    a.add_argument('--plot-only', action='store_true')
    if not a.parse_args().plot_only:
        figdata()
    figures()
    ledger()
