#!/usr/bin/env python3
"""D8 on every crop frame of R0_n24 and R0_n32 -> figdata/d8_exchange_R0.npz (+ JSON rows in results/).
Reads reduced products only. ~minutes on a login node."""
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / 'tools'))
from jfm_lib import Run  # noqa: E402
from jfm_lib import d8_exchange as d8  # noqa: E402

out = {}
for case in ('R0_n24', 'R0_n32'):
    rows = d8.exchange(Run(case))
    (HERE.parent / 'results' / f'd8_rows_{case}.json').write_text(json.dumps(rows, indent=0, default=float))
    keys = [k for k in rows[0] if not isinstance(rows[0][k], (list, bool))]
    for k in keys:
        out[f'{case}__{k}'] = np.array([r[k] for r in rows], float)
    out[f'{case}__valid'] = np.array([r['c_valid'] and r['S_valid'] and r['T_valid'] for r in rows])
    print(case, len(rows), 'frames')
np.savez_compressed(HERE.parent / 'figdata' / 'd8_exchange_R0.npz', **out)
