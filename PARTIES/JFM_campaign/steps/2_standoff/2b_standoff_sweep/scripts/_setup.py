"""Shared set-up of the 2b scripts: the six-point standoff sweep (2a + 2b + R0).
Like 2a, profiles and ice maps come from the RAW runs (JFM_ALLOW_RAW=1). Reductions and the Granite
archive are done by the user (2026-12-11). The near-ice plane (O5 suction) is read from reduced/
where it exists (R0, H025, H300) and otherwise from raw via near_plane_raw.py (same rows, same
float32 cast as jfm_reduce.py; checked identical on H025)."""
import os
import sys
from pathlib import Path

os.environ['JFM_ALLOW_RAW'] = '1'
STEP = Path(__file__).resolve().parents[1]
TOOLS = STEP.parents[2] / 'tools'
sys.path.insert(0, str(TOOLS))
SCRATCH = Path('/anvil/scratch/x-mjalabert/JFM_campaign/steps/2_standoff/2b_standoff_sweep')
REF = 'R0_n24'
CTRL = 'R1_n24_ctrl'
CASES = {'H025': 'H025_n24', 'H075': 'H075_n24', 'H150': 'H150_n24', 'H200': 'H200_n24', 'H300': 'H300_n24'}
GAP = {'H025': 0.25, 'R0': 0.35, 'H075': 0.75, 'H150': 1.5, 'H200': 2.0, 'H300': 3.0}
ORDER = ('H025', 'R0', 'H075', 'H150', 'H200', 'H300')
NEW = ('H075', 'H150', 'H200')
DELTA_S = 3.225806451612903           # delta_S / d (case.json groups)
T_EQ = 7.66                           # equal-time comparison (H300's run end), all runs reach it
PLANES = (2, 4, 8)
CORE_R = 1.6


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
