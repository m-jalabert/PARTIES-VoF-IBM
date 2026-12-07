"""JFM campaign analysis library (sub-step 0c).

Reads reduced products only (`io.Run`), pairs a grain run with its control
(`pairing.Pair`), and computes the plan §3 diagnostics D1-D9 (`d1_settling`
... `d9_health`). Figures use `jfmfig` + `jfm.mplstyle`; numbers go to the
ledger through `ledger.Ledger`.
"""
from .io import Run, VG  # noqa: F401
from .pairing import Pair, interp  # noqa: F401
