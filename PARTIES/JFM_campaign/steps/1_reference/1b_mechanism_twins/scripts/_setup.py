"""Shared set-up of the 1b scripts. Like 1a, 1b reads the RAW runs (user, 2026-12-08:
do not wait for REDUCED_OK). jfm_lib.io falls back to the raw scratch folder only for
runs without REDUCED_OK; a reduced product is preferred once it exists."""
import os
import sys
from pathlib import Path

os.environ['JFM_ALLOW_RAW'] = '1'
STEP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(STEP.parents[2] / 'tools'))
REF, MELT_OFF, PASSIVE = 'R0_n24', 'R4_n24', 'R5_n24'
PASSIVE_CTRL = 'R1_n24_ctrl'   # R5's strip deck equals the reference strip (buoyancy is off in strips)
PLANES = (2, 4, 8)            # the planes scored in O1/O2


def pairs():
    """Reference, melting-off and passive pairs, each ending at its own D16 time."""
    from jfm_lib import Pair
    return dict(R0=Pair(REF), R4=Pair(MELT_OFF), R5=Pair(PASSIVE, control=PASSIVE_CTRL))


def heat_into_ice(run):
    """Cumulative heat that has crossed the initial interface plane y = y_i upwards, in T d^3:
    sum over rows y > y_i of T_integral(t) minus its value at t = 0. Exact in R4, where the box
    conserves T (no latent sink, adiabatic walls) and the ice conducts heat (kappa_ice_ratio_T = 1)."""
    P = run.profiles()
    up = P['y'] > run.y_interface
    q = P['T_integral'][:, up].sum(1)
    return P['t'], q - q[0]
