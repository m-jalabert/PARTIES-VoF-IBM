"""Shared set-up of the 1a scripts. 1a reads the RAW runs (user, 2026-12-08: do not wait
for REDUCED_OK; the reductions are held until the Granite archive gives their sha256).
jfm_lib.io falls back to the raw scratch folder only for runs without REDUCED_OK."""
import os
import sys
from pathlib import Path

os.environ['JFM_ALLOW_RAW'] = '1'
STEP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STEP.parents[2] / 'tools'))
T_END = 30.0          # R1 runs to t* = 30 (persistence); not the D16 rule
CASE = 'R1_n24'
