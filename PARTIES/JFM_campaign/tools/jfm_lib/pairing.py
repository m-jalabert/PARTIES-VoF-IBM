"""Grain run - matched control, at equal time (plan §3). Ported from
P1b `plot_publication_curves.derive()` with the same arithmetic, so the
publication numbers come out unchanged (0c criterion C1).

    p = Pair('R0_n24')                 # ends at D16 (campaign rule)
    p = Pair('R0_n24', t_end=8.3)      # the P1b publication end time
    p.t, p.melt_excess, p.penetration[4], ...

The control is area-scaled to the grain box. Times past the end of either run
are refused (no extrapolation).
"""
import numpy as np

from .io import Run, VG

D_END = 16.0                   # campaign end state: grain centre 16 d below the interface
PLANES = (2, 4, 6, 8, 12)      # D4 drag-down planes (d below the interface)


def interp(t, values, q):
    """Linear interpolation in time; refuses extrapolation. values (nt,) or (nt, ny)."""
    q = np.atleast_1d(q)
    assert q.min() >= t[0] - 1e-10 and q.max() <= t[-1] + 1e-10, 'Extrapolation forbidden'
    if values.ndim == 1:
        return np.interp(q, t, values)
    return np.column_stack([np.interp(q, t, values[:, j]) for j in range(values.shape[1])])


class Pair:
    def __init__(self, case, t_end=None, control=None):
        self.run = case if isinstance(case, Run) else Run(case)
        self.ctrl = control if isinstance(control, Run) else (Run(control) if control else self.run.control())
        self.t_end = float(t_end) if t_end is not None else self.run.time_at_depth(D_END)
        self.end_rule = 'D16' if t_end is None else f't*={t_end:g}'
        self._derive()

    def _derive(self):
        G, C = self.run.profiles(), self.ctrl.profiles()
        t = G['t']
        t = np.r_[t[t < self.t_end], self.t_end]
        y = G['y']
        assert np.allclose(y, C['y']), 'grain run and control have different y grids'
        self.scale = self.run.area / self.ctrl.area
        self.t, self.y = t, y
        self.depth = self.run.y_interface - y
        sc = self.run.scales
        self.ms = t * sc['t_s'] * 1000
        for label, P, factor in [('grain', G, 1), ('control', C, self.scale)]:
            ice = P['ice_volume'].sum(1)
            setattr(self, 'melt_' + label, factor * (ice[0] - interp(P['t'], ice, t)))
            salt = P['salt_inventory'].sum(1)
            setattr(self, 'salt_' + label, interp(P['t'], salt / salt[0] - 1, t))
            eps = P['epsilon_integral'].sum(1)
            setattr(self, 'eps_' + label, factor * interp(P['t'], eps, t))
        self.melt_excess = self.melt_grain - self.melt_control
        self.tracer_diff = (interp(G['t'], G['tracer_fluid_integral'], t)
                            - self.scale * interp(C['t'], C['tracer_fluid_integral'], t))
        self.penetration = {D: self.tracer_diff[:, self.depth > D].sum(1) / VG for D in PLANES}
        gt, gz, _ = self.run.grain()
        self.grain_depth = interp(gt, gz, t)

    def row(self, which, field, time):
        """Profile `field` of the grain run ('grain') or control ('control') at `time`."""
        P = (self.run if which == 'grain' else self.ctrl).profiles()
        return interp(P['t'], P[field], time)[0]
