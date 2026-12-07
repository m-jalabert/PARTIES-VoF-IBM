"""Salt-inventory drift (part of D9, as plotted in P1b figure 06)."""
import numpy as np


def drift(p):
    return dict(max_relative_drift=float(np.max(abs(p.salt_grain))),
                control_max_relative_drift=float(np.max(abs(p.salt_control))))
