"""Readers for the reduced products (plan §6.5). Sub-step 0c.

Every analysis opens runs through `Run(case)`. It finds the run with
`registry.find()` and reads only its reduced product (the folder holding
`REDUCED_OK`); it never opens a raw `Data_*.h5`.

Raw fallback (opt-in, 1a, user 2026-12-08): with `JFM_ALLOW_RAW=1` in the
environment (or `io.ALLOW_RAW = True`, or `Run(case, raw=True)`), a run with no
`REDUCED_OK` is read from its raw scratch folder instead. Time series are read
in place; `ice_map()` reads the cache written by `tools/jfm_icemap_raw.py`
(same definition and code as `jfm_reduce.py`). A reduced product is always
preferred when it exists. `r.is_raw` says which was used.

    from jfm_lib.io import Run
    r = Run('R0_n24')          # or an alias: Run('cut24')
    P = r.profiles()           # dict: t (nt,), y (ny,), and every profile field (nt, ny)
    m = r.mobile()             # mobile.dat (t, id, x, y, z, u, v, w)
    c = r.control()            # the matched strip control, Run('R0_n24_ctrl')

Layouts. Reduced products of grain runs keep time series in `timeseries/` and
the inputs in `provenance/`; a strip control is kept whole in `run/`.
Gridded products are `[t, z, y, x]` (x, z periodic); u, v, w are stored on
the left cell faces: u[i] at x_c[i] - h/2 (checked in 0c from the discrete
divergence of a snapshot: 1e-6 against 3 for the other convention).
"""
import json
import os
import sys
from functools import cached_property
from pathlib import Path

import numpy as np

TOOLS = Path(__file__).resolve().parents[1]
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))
from registry import find  # noqa: E402

VG = np.pi / 6            # grain volume in d^3
SA_M = 34.85             # mixed-layer salinity = salinity scale (jfm_case.py)
ALLOW_RAW = os.environ.get('JFM_ALLOW_RAW', '') == '1'


def raw_icemap_path(row):
    """Cache of the raw ice map: <step scratch>/work/<case>_<jobid>/ice_thickness.h5."""
    run = Path(row['paths']['scratch'])
    return run.parents[1] / 'work' / run.name / 'ice_thickness.h5'


def parse_deck(path):
    """key = value pairs of a parties.inp (comments '#' and '//' removed); values stay strings."""
    out = {}
    for line in Path(path).read_text().splitlines():
        line = line.split('#')[0].split('//')[0].strip()
        if '=' in line:
            k, v = line.split('=', 1)
            out[k.strip()] = v.strip()
    return out


class Run:
    """One reduced run. `case` is a campaign case or an alias (e.g. cut24)."""

    def __init__(self, case, raw=None):
        allow = ALLOW_RAW if raw is None else raw
        found = find(case)
        rows = [r for r in found if (Path(r['paths']['reduced']) / 'REDUCED_OK').exists()]
        self.is_raw = False
        if not rows and allow:
            rows = [r for r in found if r.get('status') == 'done'
                    and (Path(r['paths']['scratch']) / 'ecco_profiles.csv').exists()]
            self.is_raw = bool(rows)
        if not rows:
            raise FileNotFoundError(f'{case}: no registered run with REDUCED_OK'
                                    + ('' if not allow else ' nor a finished raw run'))
        self.row = rows[0]
        self.case, self.jobid = self.row['case'], self.row['jobid']
        self.root = Path(self.row['paths']['scratch' if self.is_raw else 'reduced'])

    def __repr__(self):
        return f'Run({self.case}_{self.jobid}{", raw" if self.is_raw else ""})'

    # -- files -----------------------------------------------------------
    def path(self, name):
        for sub in ('timeseries', 'provenance', 'run', '.'):
            p = self.root / sub / name
            if p.exists():
                return p
        raise FileNotFoundError(f'{self}: {name} not in the reduced product')

    @property
    def is_control(self):
        return self.case.endswith('_ctrl')

    def control(self):
        """The matched control: `ctrl=<case>` in the registry notes, else `<case>_ctrl`."""
        names = [w[5:].strip(';,') for w in self.row.get('notes', '').split() if w.startswith('ctrl=')]
        return Run(names[0] if names else self.case + '_ctrl')

    @cached_property
    def deck(self):
        return parse_deck(self.path('parties.inp'))

    @cached_property
    def case_json(self):
        return json.loads(self.path('case.json').read_text())

    @property
    def area(self):
        d = self.deck
        return (float(d['xmax']) - float(d['xmin'])) * (float(d['zmax']) - float(d['zmin']))

    @property
    def y_interface(self):
        d = self.deck
        return float(d['vof_slab_x0']) * float(d['ymax'])

    @cached_property
    def scales(self):
        """Dimensional scales; the deck and case.json give the same Re (checked)."""
        c = self.case_json
        s = c['scaling']
        if 'physical' in c:      # P1b schema (cut pair, 0b)
            out = dict(d_m=c['physical']['d_m'], U_m_s=s['U_ref_m_s'], t_s=s['t_ref_s'],
                       S_ref_g_kg=s['S_ref_g_kg'], DeltaT_K=s['DeltaT_K'], T_ref_C=s['T_ref_C'],
                       Re=float(self.deck['Re']), Ga=s.get('Ga'), rho_s=s.get('rho_s'),
                       w_SN=s.get('w_s_over_Uref'))
        else:                    # campaign schema (tools/jfm_case.py): T_ref = CT_b, DeltaT = CT_M - CT_b, S_ref = SA_M
            g, te, pa = c['groups'], c['three_equation'], c['parameters']
            out = dict(d_m=pa['d_mm'] * 1e-3, U_m_s=s['U_ref_mm_s'] * 1e-3, t_s=s['t_ref_ms'] * 1e-3,
                       S_ref_g_kg=SA_M, DeltaT_K=pa['CT_M_C'] - te['CT_interface'], T_ref_C=te['CT_interface'],
                       Re=float(self.deck['Re']), Ga=g.get('Ga'), rho_s=g.get('rho_s'),
                       w_SN=g.get('w_s_over_Uref'))
            s = dict(Re=g['Re'])
        pe = [float(x) for x in self.deck['Pe'].strip('{}').split(',')]
        out.update(Pe_T=pe[0], Pe_S=pe[1], Pe_c=pe[2])
        assert abs(out['Re'] - s['Re']) <= 1e-12 * s['Re'], 'deck Re differs from case.json'
        return out

    # -- time series -----------------------------------------------------
    def profiles(self):
        """ecco_profiles.csv as arrays [nt, ny]; refuses partial output blocks."""
        if not hasattr(self, '_prof'):
            p = self.path('ecco_profiles.csv')
            names = p.open().readline().strip().split(',')
            a = np.loadtxt(p, delimiter=',', skiprows=1)
            ny = int(float(self.deck['NYM']))
            assert len(a) % ny == 0, f'{self}: partial profile block'
            a = a.reshape(-1, ny, len(names))
            t, y = a[:, 0, 0], a[0, :, 2]
            assert np.all(np.diff(t) > 0) and np.all(np.diff(y) > 0)
            assert np.all(a[:, :, 0] == t[:, None])
            assert np.allclose(a[:, :, 2], y[None, :], rtol=0, atol=1e-12)
            out = dict(t=t, y=y)
            for j, f in enumerate(names[3:], 3):
                out[f] = a[:, :, j]
            self._prof = out
        return self._prof

    def mobile(self):
        """mobile.dat: columns t, id, x, y, z, u, v, w (empty for a control)."""
        return np.loadtxt(self.path('mobile.dat'), delimiter=',', ndmin=2)

    def grain(self):
        """Grain time, depth below the initial interface (d) and downward speed (U)."""
        m = self.mobile()
        return m[:, 0], self.y_interface - m[:, 3], -m[:, 6]

    def time_at_depth(self, depth):
        t, z, _ = self.grain()
        assert np.all(np.diff(z) >= -1e-8), 'grain rises: depth is not a time coordinate'
        assert z[0] <= depth <= z[-1], f'{self}: depth {depth} d not reached'
        return float(np.interp(depth, z, t))

    # -- gridded products --------------------------------------------------
    def h5(self, name):
        import h5py
        if self.is_raw and name in ('near_ice_plane.h5', 'grain_crop.h5', 'midplanes.h5'):
            raise FileNotFoundError(f'{self}: {name} exists only in a reduced product')
        return h5py.File(self.root / name, 'r')

    def ice_map(self):
        """h_I(x,z) at every output: dict time, output, h [nt,nz,nx], xc, zc, grain_x."""
        import h5py
        p = raw_icemap_path(self.row) if self.is_raw else self.root / 'ice_thickness.h5'
        if not p.exists():
            raise FileNotFoundError(f'{self}: {p} missing (run tools/jfm_icemap_raw.py)')
        with h5py.File(p, 'r') as f:
            return dict(time=f['time'][:], output=f['output'][:], h=f['h_ice'][:],
                        xc=f['grid/xc'][:], zc=f['grid/zc'][:],
                        grain_x=f['grain_x'][:] if 'grain_x' in f else None)

    def near_plane(self, fields=('T', 'S', 'c', 'v')):
        """Two cell rows bracketing 0.25 d below the interface: arrays [nt, nz, 2, nx]."""
        with self.h5('near_ice_plane.h5') as f:
            out = {k: f[k][:] for k in fields}
            out.update(time=f['time'][:], rows_y=f['rows_y'][:], xc=f['grid/xc'][:], zc=f['grid/zc'][:],
                       grain_x=f['grain_x'][:])
        return out

    def crop_frames(self, fields=('T', 'S', 'c', 'u', 'v', 'w', 'vfc')):
        """Yield the grain-following crop one frame at a time (float64)."""
        with self.h5('grain_crop.h5') as f:
            g = dict(xc=f['grid/xc'][:], yc=f['grid/yc'][:], zc=f['grid/zc'][:])
            for n in range(len(f['time'])):
                fr = dict(time=float(f['time'][n]), output=int(f['output'][n]), X=f['grain_x'][n],
                          ix=f['ix'][n], jy=f['jy'][n], iz=f['iz'][n], **g)
                for k in fields:
                    fr[k] = f[k][n].astype(np.float64)
                yield fr

    def snapshot(self, tag, fields=('T', 'S', 'c')):
        """Full-box snapshot: tag in t0, D04, D08, D16."""
        p = next((self.root / 'snapshots').glob(f'snap_{tag}_Data_*.h5'))
        with self.h5(p.relative_to(self.root)) as f:
            return {k: f[k][:] for k in fields}
