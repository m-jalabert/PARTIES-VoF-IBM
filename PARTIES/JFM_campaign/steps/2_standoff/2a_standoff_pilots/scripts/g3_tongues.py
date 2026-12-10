#!/usr/bin/env python3
"""2a gate G3: no ice tongue (local ice growth) after release.

    python g3_tongues.py H025_n24 R1_n24 H300_n24

From the raw ice-thickness cache (jfm_icemap_raw.py): at t* = 0.25/0.3, 0.5, 1, 2, 4,
the largest positive anomaly of h_I above its lateral median (a tongue would be
a local thickening) and the largest growth h_I(t) - h_I(0). A growth at the
grain column that only recovers the t = 0 dip (grain cells masked by the
C_S >= 0.05 cutoff where the grain overlaps the interface tail) is not a tongue.
Writes ../results/g3_tongues.json.
"""
import json, sys
from pathlib import Path
import h5py, numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / 'tools'))
from jfm_lib.io import raw_icemap_path  # noqa: E402
from registry import find  # noqa: E402
out = {}
for c in sys.argv[1:]:
    with h5py.File(raw_icemap_path(find(c)[0])) as f:
        h = f['h_ice'][:]; t = f['time'][:]
    rec = {'t0_dip_below_median_d': float(h[0].min() - np.median(h[0]))}
    for T in (0.25, 0.5, 1, 2, 4):
        i = int(np.argmin(abs(t - T)))
        rec[f't{T}'] = dict(t=float(t[i]), max_growth_d=float((h[i] - h[0]).max()),
                            max_anomaly_above_median_d=float((h[i] - np.median(h[i])).max()))
    out[c] = rec
    print(c, json.dumps(rec))
(HERE.parent / 'results' / 'g3_tongues.json').write_text(json.dumps(out, indent=1) + '\n')
