"""Shared set-up of the 1c scripts. Like 1a/1b, 1c reads the RAW runs for the time series
(JFM_ALLOW_RAW=1; the reductions exist but have no REDUCED_OK until the Granite archive).
D8 needs the grain crops, which exist only in a reduced product: `crop_run()` points a Run
at its reduced folder on scratch (verified bit-exact against raw by jfm_reduce.py --verify;
only the archived-sha256 check is pending)."""
import os
import sys
from pathlib import Path

import numpy as np

os.environ['JFM_ALLOW_RAW'] = '1'
STEP = Path(__file__).resolve().parents[1]
ROOT = STEP.parents[2]
sys.path.insert(0, str(ROOT / 'tools'))

CASES = dict(R0_24='R0_n24', R0_32='R0_n32', R2='R2_n24', R3='R3_n32', R6='R6_n24')
PLANES = (2, 4, 8)        # C3
D_WALL = 12.0             # C7: R6 is scored up to 12 d; 12-16 d is the wall effect
SETTLE_FROM = 4.0         # C2: mean speed over grain depth 4 d .. end
SH_WINDOW = {16.0: (12.0, 16.0), 12.0: (8.0, 12.0)}   # C6: Sh_ex mean over this depth window (0c used 12 d..D16)


def crop_run(case):
    from jfm_lib import Run
    r = Run(case)
    if r.is_raw:
        r.root, r.is_raw = Path(r.row['paths']['reduced']), False
        assert (r.root / 'grain_crop.h5').exists(), r.root
    return r


def pair(key, depth=16.0):
    """Grain - control pair ending at the given grain depth (D16 by default)."""
    from jfm_lib import Pair, Run
    r = Run(CASES[key])
    return Pair(r) if depth == 16.0 else Pair(r, t_end=r.time_at_depth(depth))


def metrics(p, sh_rows, depth_end):
    """The scored quantities of one pair ending at depth_end (C2-C6)."""
    from jfm_lib import d2_melt as d2
    from jfm_lib import d4_dragdown as d4
    from jfm_lib.d1_settling import speed_vs_depth
    z = np.linspace(SETTLE_FROM, depth_end, 1200)
    dd = d4.dragdown(p)
    lo, hi = SH_WINDOW[depth_end]
    sh = [r['c_Sh_ex'] for r in sh_rows if lo <= r['depth'] <= hi]
    return dict(t_end=p.t_end, w_mean=float(speed_vs_depth(p.run, z).mean()),
                **{f'M{D}': dd[D]['peak_gv'] for D in PLANES},
                ice=float(p.melt_excess[-1]), late_enh=d2.melt(p)['late_rate_enhancement_pct'],
                sh=float(np.mean(sh)), sh_std=float(np.std(sh)), sh_n=len(sh))


def diffs(m, ref):
    """Relative differences (%) of m from ref; late enhancement in percentage points."""
    out = {'settling': 100 * (m['w_mean'] / ref['w_mean'] - 1)}
    out.update({f'dragdown.D{D}': 100 * (m[f'M{D}'] / ref[f'M{D}'] - 1) for D in PLANES})
    out['ice_loss'] = 100 * (m['ice'] / ref['ice'] - 1)
    out['late_enh'] = m['late_enh'] - ref['late_enh']
    out['sh'] = 100 * (m['sh'] / ref['sh'] - 1)
    return out


SCREENS = {'settling': 1.0, 'dragdown.D2': 3.0, 'dragdown.D4': 3.0, 'dragdown.D8': 3.0,
           'ice_loss': 5.0, 'late_enh': 0.5, 'sh': 10.0}
