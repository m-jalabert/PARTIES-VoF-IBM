#!/usr/bin/env python3
"""2a: all figure data and scores (O1-O4, go/no-go) for H025, R0 and H300.

    python analyse_2a.py           -> figdata/2a_metrics.npz, results/scores.json
"""
import json

import numpy as np

from _setup import CORE_R, GAP, PLANES, STEP, T_EQ, near_plane, pairs


def footprint_stats(p, F, k):
    from jfm_lib import d3_footprint as d3
    thin = -float(d3.control_dh(p, F['t'][k:k + 1], F['t0'])[0])
    r, prof = d3.radial(F, k)
    L = F['loss'][k]
    core = float(L[F['r'] < CORE_R].sum() * F['cell'])
    tot = d3.integral(F, k)
    return dict(t=float(F['t'][k]), core_pct=100 * float(prof[0]) / thin, ring_pct=100 * float(np.nanmax(prof)) / thin,
                r_ring=float(r[np.nanargmax(prof)]), r50=d3.r50(F, k), core_loss_d3=core, ring_loss_d3=tot - core,
                total_loss_d3=tot, r=r, prof=prof / thin * 100)


def main():
    from jfm_lib import VG
    from jfm_lib import d1_settling as d1
    from jfm_lib import d2_melt as d2
    from jfm_lib import d3_footprint as d3
    from jfm_lib import d4_dragdown as d4
    P16, PEQ = pairs(), pairs(t_end=T_EQ)
    fd, sc = {}, {}
    for k, p in P16.items():
        m = d2.melt(p)
        fd[f'{k}_t'], fd[f'{k}_depth'] = p.t, p.grain_depth
        fd[f'{k}_excess_gv'] = p.melt_excess / VG
        fd[f'{k}_t_enh'], fd[f'{k}_enh'] = m['t_enh'], m['enhancement_pct']
        for D in PLANES:
            fd[f'{k}_M{D}'] = p.penetration[D]
        F = d3.footprint(p)
        kk = {'t2': int(np.argmin(abs(F['t'] - 2.0))), 'D16': len(F['t']) - 1}
        fs = {}
        for tag, n in kk.items():
            s = footprint_stats(p, F, n)
            fd[f'{k}_loss_{tag}'] = F['loss'][n]
            fd[f'{k}_thin_{tag}'] = -float(d3.control_dh(p, F['t'][n:n + 1], F['t0'])[0])
            fd[f'{k}_rad_r_{tag}'], fd[f'{k}_rad_{tag}'] = s.pop('r'), s.pop('prof')
            fs[tag] = s
        fd[f'{k}_xc'], fd[f'{k}_zc'], fd[f'{k}_release'] = F['xc'], F['zc'], F['release']
        st = d1.settling(p.run, p.t_end)
        gt, gz, gw = p.run.grain()
        fd[f'{k}_grain_depth'], fd[f'{k}_grain_w'] = gz, gw
        dd = d4.dragdown(p)
        e_eq = PEQ[k].melt_excess[-1]
        # O4 early suction: max upward v on the near-ice plane (0.25 d below the interface), t* < 2
        NP = near_plane(k)
        early = NP['time'] < 2.0 + 1e-9
        vmax = NP['v'][early].mean(axis=2).reshape(early.sum(), -1).max(axis=1)
        fd[f'{k}_suction_t'], fd[f'{k}_suction_vmax'] = NP['time'][early], vmax
        sc[k] = dict(gap_d=GAP[k], t_D16=p.t_end,
                     excess_ice_loss_gv_D16=float(p.melt_excess[-1] / VG), enhancement_pct_D16=m['enhancement_percent'],
                     excess_ice_loss_gv_teq=float(e_eq / VG), late_rate_enh_pct=m['late_rate_enhancement_pct'],
                     footprint=fs, dragdown={D: dd[D] for D in PLANES},
                     final_speed_U=st['final_speed_U'], settling={a: float(b) for a, b in st.items() if __import__('numpy').ndim(b) == 0},
                     suction_peak_v=float(vmax.max()), suction_t_peak=float(NP['time'][early][int(vmax.argmax())]))
    # ratios to R0 and the declared go/no-go
    r0 = sc['R0']
    for k in ('H025', 'H300'):
        s = sc[k]
        s['ratio_R0'] = dict(
            ice_D16=s['excess_ice_loss_gv_D16'] / r0['excess_ice_loss_gv_D16'],
            ice_teq=s['excess_ice_loss_gv_teq'] / r0['excess_ice_loss_gv_teq'],
            core_D16=s['footprint']['D16']['core_loss_d3'] / r0['footprint']['D16']['core_loss_d3'],
            ring_D16=s['footprint']['D16']['ring_loss_d3'] / r0['footprint']['D16']['ring_loss_d3'],
            **{f'M{D}': s['dragdown'][D]['peak_gv'] / r0['dragdown'][D]['peak_gv'] for D in PLANES},
            speed_D16=s['final_speed_U'] / r0['final_speed_U'], suction=s['suction_peak_v'] / r0['suction_peak_v'])
    R = {k: sc[k]['ratio_R0'] for k in ('H025', 'H300')}
    ice_move = {k: bool(max(abs(R[k]['ice_D16'] - 1), abs(R[k]['ice_teq'] - 1)) > 0.10) for k in R}
    dd_move = bool(max(abs(R['H300']['M4'] - 1), abs(R['H300']['M8'] - 1)) > 0.20)
    moved = {'H025': ice_move['H025'], 'H300': ice_move['H300'] or dd_move}
    decision = 'GO' if all(moved.values()) else ('MIXED' if any(moved.values()) else 'NO-GO')
    sc['go_nogo'] = dict(ice_moves=ice_move, dragdown_H300_moves=dd_move, end_moves=moved, decision=decision,
                         rule='GO if E_H025 or E_H300 differs from 1 by >10 % (D16 or t*=7.66), or H300 M4/M8 ratio by >20 %; '
                              'MIXED (only one end moves) -> reduced 2b on that side')
    sc['go_nogo']['which_side'] = [k for k, v in moved.items() if v]
    np.savez_compressed(STEP / 'figdata' / '2a_metrics.npz', **fd)
    (STEP / 'results' / 'scores.json').write_text(json.dumps(sc, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else float(o)) + '\n')
    for k in ('H025', 'R0', 'H300'):
        s = sc[k]
        print(f"{k:5s} gap {s['gap_d']:.2f}  dVI/Vg D16 {s['excess_ice_loss_gv_D16']:.5f} (enh {s['enhancement_pct_D16']:.2f} %)"
              f"  teq {s['excess_ice_loss_gv_teq']:.5f}  core {s['footprint']['D16']['core_pct']:.1f} %"
              f"  ring {s['footprint']['D16']['ring_pct']:.1f} %  r50 {s['footprint']['D16']['r50']:.2f}"
              f"  M2/4/8 {' '.join('%.3f' % s['dragdown'][D]['peak_gv'] for D in PLANES)}"
              f"  w {s['final_speed_U']:.3f}  suction {s['suction_peak_v']:.3g}@{s['suction_t_peak']:.2f}")
    print(json.dumps(R, indent=1))
    print(json.dumps(sc['go_nogo'], indent=1))


if __name__ == '__main__':
    main()
