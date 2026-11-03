#!/usr/bin/env python3
"""Read-only: repaired 24/d production run against the unrepaired October 5 run.

  python scripts/analyze_repair24.py --run <run_repair24_dir> --out <file.json>

Both runs are 8 x 22 x 8 d at 24 cells/d from the same snapshot deck; each is
subtracted from its own strip control (the two strips are bit-identical).
Transport is compared at matched grain depth on fluid cells:
tracer_fluid_integral for the repaired run, liquid_volume * mean_tracer for the
October run (fluid-only below the band; split_interior_tracer.py).  Also the
support content, settling, net melt and the solver's salt audit.
"""
import argparse
import json
from pathlib import Path

import numpy as np

import analyze_p1b as A
from compare_p2 import grain
from salt_advection_budget import audit

ROOT = A.ROOT
OCT = ROOT / 'run_p1b_yang_21021157'
CTRL = {'repair': ROOT / 'run_strip24r_21682448', 'october': ROOT / 'run_strip24_yang_21019101'}
DEPTHS = (2, 4, 6, 8, 12)
SCALE = 64.0 / (4 / 24) ** 2


def fluid(s):
    return s['tracer_fluid_integral'] if 'tracer_fluid_integral' in s else s['liquid_volume'] * s['mean_tracer']


def excess(run, ctrl, t_end):
    t, y, s = A.profiles(run); tc, yc, sc = A.profiles(ctrl)
    assert np.allclose(y, yc)
    keep = t <= min(t_end, tc[-1]) + 1e-9
    t = t[keep]; z = A.Y_INT - y
    out = dict(t=t)
    for kind, f, fc in (('fluid', fluid(s), fluid(sc)), ('all', s['tracer_integral'], sc['tracer_integral'])):
        d = f[keep] - SCALE * A.at_times(tc, fc, t)
        out[kind] = {dd: d[:, z > dd].sum(1) / A.VG for dd in DEPTHS}
    if 'tracer_support_integral' in s:
        out['support'] = s['tracer_support_integral'][keep].sum(1) / A.VG
        d = (s['liquid_volume'] * s['mean_tracer'])[keep] - SCALE * A.at_times(tc, fluid(sc), t)
        out['fluid_lv'] = {dd: d[:, z > dd].sum(1) / A.VG for dd in DEPTHS}
    melt = s['ice_volume'][0].sum() - s['ice_volume'][keep].sum(1)
    cmelt = SCALE * (sc['ice_volume'][0].sum() - sc['ice_volume'].sum(1))
    out['melt'] = melt; out['ctrl_melt'] = np.interp(t, tc, cmelt)
    return out


def at_depth(ex, g, series, zq):
    zt = np.interp(ex['t'], g['t'], g['z'])
    return np.interp(zq, zt, series)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--run', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args()
    G = {'repair': grain(a.run), 'october': grain(OCT)}
    t_end = float(G['repair']['t'][-1])
    E = {'repair': excess(a.run, CTRL['repair'], t_end), 'october': excess(OCT, CTRL['october'], t_end)}
    zhi = min(float(np.interp(t_end, g['t'], g['z'])) for g in G.values())
    zq = np.linspace(1., zhi, 800)
    res = dict(run=str(a.run), october=str(OCT), t_end=t_end, depth_window=[1., zhi], transport={}, support={})
    for kind in ('fluid', 'all'):
        for dd in DEPTHS:
            r = at_depth(E['repair'], G['repair'], E['repair'][kind][dd], zq)
            o = at_depth(E['october'], G['october'], E['october'][kind][dd], zq)
            res['transport'].setdefault(kind, {})[str(dd)] = dict(
                repair_peak=float(r.max()), october_peak=float(o.max()),
                repair_final=float(E['repair'][kind][dd][-1]), october_final=float(np.interp(
                    t_end, E['october']['t'], E['october'][kind][dd])),
                max_abs_difference=float(np.abs(r - o).max()))
    # consistency of the two fluid definitions on the repaired run
    res['fluid_definitions_max_abs_diff_gv'] = max(
        float(np.abs(E['repair']['fluid'][dd] - E['repair']['fluid_lv'][dd]).max()) for dd in DEPTHS)
    sup = E['repair']['support']; tt = E['repair']['t']
    res['support'] = {f'{q:g}': float(np.interp(q, tt, sup)) for q in (.1, .5, 1, 2, 4, 6, 8, t_end)}
    res['support']['max'] = float(np.abs(sup).max())
    # settling at matched depth
    w = {k: np.interp(zq, g['z'], g['w']) for k, g in G.items()}
    res['settling'] = dict(max_rel_difference=float(np.abs(w['repair'] - w['october']).max() / w['october'].max()),
                           repair_w_at={f'{d:g}': float(np.interp(d, zq, w['repair'])) for d in (2, 4, 6) if d <= zhi},
                           october_w_at={f'{d:g}': float(np.interp(d, zq, w['october'])) for d in (2, 4, 6) if d <= zhi},
                           repair_final_depth=float(G['repair']['z'][-1]))
    res['net_melt'] = {k: dict(final_d3=float(E[k]['melt'][-1]), control_d3=float(E[k]['ctrl_melt'][-1]))
                       for k in E}
    au = audit(a.run)
    res['salt_audit'] = dict(t=float(au['t'][-1]), rel=float(au['dq'][-1] / au['q0']), dq=float(au['dq'][-1]),
                             phase=float(au['phase'][-1]), salt=float(au['salt'][-1]))
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(json.dumps(res, indent=1) + '\n')
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
