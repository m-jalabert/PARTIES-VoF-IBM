"""Shared set-up of the 3a scripts: the dense end of group C (C04, C06) with R0 = C08.
As in 2a/2b, profiles and ice maps come from the RAW runs (JFM_ALLOW_RAW=1); reductions and the
Granite archive are the user's (2026-12-11). The early near-ice plane (O5) comes from raw via
near_plane_raw.py (2b's script, same rows and float32 cast as jfm_reduce.py); R0's from its reduced product."""
import os
import sys
from pathlib import Path

import numpy as np

os.environ['JFM_ALLOW_RAW'] = '1'
STEP = Path(__file__).resolve().parents[1]
TOOLS = STEP.parents[2] / 'tools'
sys.path.insert(0, str(TOOLS))
SCRATCH = Path('/anvil/scratch/x-mjalabert/JFM_campaign/steps/3_concentration/3a_dense')
REF = 'R0_n24'
CTRL = 'R1_n24_ctrl'
CASES = {'C04': 'C04_n24', 'C06': 'C06_n24'}
L = {'C04': 4.0, 'C06': 6.0, 'R0': 8.0}
ORDER = ('C04', 'C06', 'R0')
NEW = ('C04', 'C06')
PLANES = (2, 4, 8)
CORE_R = 1.6
SCORES_2B = STEP.parents[1] / '2_standoff' / '2b_standoff_sweep' / 'results' / 'scores.json'


def nA(k):
    return 1.0 / L[k] ** 2


def return_flow(k):
    """Cell-mean return velocity / grain speed through a horizontal plane at the grain's equator."""
    a = np.pi / 4 * nA(k)
    return a / (1 - a)


def pairs(t_end=None):
    from jfm_lib import Pair
    out = {'R0': Pair(REF, t_end=t_end)}
    for k, c in CASES.items():
        out[k] = Pair(c, control=CTRL, t_end=t_end)
    return out


def near_plane(key):
    import h5py
    from jfm_lib import Run
    if key == 'R0':
        return Run(REF).near_plane(fields=('v',))
    r = Run(CASES[key])
    p = Path(r.row['paths']['reduced']) / 'near_ice_plane.h5'
    if not p.exists():
        p = SCRATCH / 'work' / f"{CASES[key]}_{r.row['jobid']}" / 'near_ice_plane_early.h5'
    with h5py.File(p, 'r') as f:
        return dict(v=f['v'][:], time=f['time'][:], rows_y=f['rows_y'][:], xc=f['grid/xc'][:],
                    zc=f['grid/zc'][:], grain_x=f['grain_x'][:])
