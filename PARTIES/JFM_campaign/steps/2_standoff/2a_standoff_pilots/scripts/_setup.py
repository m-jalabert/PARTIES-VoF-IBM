"""Shared set-up of the 2a scripts. Like Step 1, 2a reads the RAW runs for profiles and ice
maps (JFM_ALLOW_RAW=1, no REDUCED_OK before the Granite archive); the near-ice plane exists
only in the reduced product, so `near_plane()` reads it from reduced/ directly (its exact
equality with raw is checked by jfm_reduce.py --verify)."""
import os
import sys
from pathlib import Path

os.environ['JFM_ALLOW_RAW'] = '1'
STEP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STEP.parents[2] / 'tools'))
REF = 'R0_n24'                        # cut24 (reduced, REDUCED_OK), its own strip control
CASES = {'H025': 'H025_n24', 'H300': 'H300_n24'}
CTRL = 'R1_n24_ctrl'                  # the reference strip (checked by deck diff, README State)
GAP = {'H025': 0.25, 'R0': 0.35, 'H300': 3.0}
T_EQ = 7.66                           # H300's D16 time: the equal-time comparison
PLANES = (2, 4, 8)
CORE_R = 1.6                          # 1a: suppressed core r < 1.6 d


def pairs(t_end=None):
    from jfm_lib import Pair
    out = {'R0': Pair(REF, t_end=t_end)}
    for k, c in CASES.items():
        out[k] = Pair(c, control=CTRL, t_end=t_end)
    return out


def near_plane(key):
    """Reduced near-ice plane of a run (R0 through jfm_lib, H runs from their reduced folder)."""
    import h5py
    import numpy as np
    from jfm_lib import Run
    if key == 'R0':
        return Run(REF).near_plane(fields=('v',))
    r = Run(CASES[key])
    p = Path(r.row['paths']['reduced']) / 'near_ice_plane.h5'
    with h5py.File(p, 'r') as f:
        return dict(v=f['v'][:], time=f['time'][:], rows_y=f['rows_y'][:], xc=f['grid/xc'][:],
                    zc=f['grid/zc'][:], grain_x=f['grain_x'][:])
