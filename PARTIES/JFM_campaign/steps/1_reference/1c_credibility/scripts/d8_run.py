#!/usr/bin/env python3
"""D8 on every crop frame of R2, R3 and R6 -> results/d8_rows_<case>.json (R0 rows are 0c's).
Reads the reduced grain crops on scratch (see _setup.crop_run). Login node, 1 core.

    python d8_run.py [case ...]
"""
import json
import sys
import time

from _setup import CASES, STEP, crop_run
from jfm_lib import d8_exchange as d8

for case in sys.argv[1:] or [CASES[k] for k in ('R2', 'R3', 'R6')]:
    t0 = time.time()
    rows = d8.exchange(crop_run(case))
    (STEP / 'results' / f'd8_rows_{case}.json').write_text(json.dumps(rows, indent=0, default=float))
    print(case, len(rows), 'frames', f'{time.time() - t0:.0f} s', flush=True)
