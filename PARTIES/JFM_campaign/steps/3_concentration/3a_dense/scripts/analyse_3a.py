#!/usr/bin/env python3
"""3a: figure data and the declared scores (G3, O1-O5) for the dense end of group C:
C04, C06 and R0 = C08 (all 24/d, dt 0.005; control R1_n24_ctrl, area-scaled; R0 its own strip).

    python analyse_3a.py           -> figdata/3a_metrics.npz, results/scores.json
"""
import json

import numpy as np

from _setup import CORE_R, L, NEW, ORDER, PLANES, SCORES_2B, STEP, nA, near_plane, pairs, return_flow


def footprint_stats(p, F, k):
    from jfm_lib import d3_footprint as d3
    thin = -float(d3.control_dh(p, F['t'][k:k + 1], F['t0'])[0])
    r, prof = d3.radial(F, k)
    Lk = F['loss'][k]
    core = float(Lk[F['r'] < CORE_R].sum() * F['cell'])
    tot = d3.integral(F, k)
    # the extra loss in the outermost strip of the cell (r > L/2 - 0.5 d, corners included), per unit area,
    # over the cell mean: a footprint still non-zero at the cell edge overlaps its neighbours'
    Lh = np.sqrt(F['area']) / 2
    edge = F['r'] > Lh - 0.5
    return dict(t=float(F['t'][k]), core_pct=100 * float(prof[0]) / thin, ring_pct=100 * float(np.nanmax(prof)) / thin,
                r_ring=float(r[np.nanargmax(prof)]), core_loss_d3=core, ring_loss_d3=tot - core,
                total_loss_d3=tot, edge_over_mean=float(Lk[edge].mean() / Lk.mean()),
                edge_pct=100 * float(Lk[edge].mean()) / thin,
                r50=d3.r50(F, k), r50_uniform=d3.r50_uniform(F), r=r, prof=prof / thin * 100)


def main():
    from jfm_lib import VG
    from jfm_lib import d1_settling as d1
    from jfm_lib import d2_melt as d2
    from jfm_lib import d3_footprint as d3
    from jfm_lib import d4_dragdown as d4
    P16 = pairs()
    fd, sc = {}, {}
    for k in ORDER:
        p = P16[k]
        m = d2.melt(p)
        fd[f'{k}_t'], fd[f'{k}_depth'] = p.t, p.grain_depth
        fd[f'{k}_excess_gv'] = p.melt_excess / VG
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
        fd[f'{k}_grain_t'], fd[f'{k}_grain_depth'], fd[f'{k}_grain_w'] = gt, gz, gw
        dd = d4.dragdown(p)
        NP = near_plane(k)
        early = NP['time'] < 2.0 + 1e-9
        vr = NP['v'][early].mean(axis=2)                       # [t, z, x], rows averaged as in 2b
        vmax = vr.reshape(early.sum(), -1).max(axis=1)
        vup = np.clip(vr, 0, None).reshape(early.sum(), -1).mean(axis=1)   # cell mean of the upward part
        vmean = vr.reshape(early.sum(), -1).mean(axis=1)
        fd[f'{k}_suction_t'], fd[f'{k}_suction_vmax'], fd[f'{k}_suction_vup'] = NP['time'][early], vmax, vup
        sc[k] = dict(L_d=L[k], nA_d2=nA(k), return_flow=return_flow(k), t_D16=p.t_end,
                     excess_ice_loss_gv_D16=float(p.melt_excess[-1] / VG), enhancement_pct_D16=m['enhancement_percent'],
                     footprint=fs, dragdown={D: dd[D] for D in PLANES}, final_speed_U=st['final_speed_U'],
                     suction_peak_v=float(vmax.max()), suction_t_peak=float(NP['time'][early][int(vmax.argmax())]),
                     upwelling_peak_v=float(vup.max()), plane_mean_v_maxabs=float(np.abs(vmean).max()))
    r0 = sc['R0']
    zr, wr = fd['R0_grain_depth'], fd['R0_grain_w']
    o = np.argsort(zr)
    for k in ORDER:
        s = sc[k]
        z, w = fd[f'{k}_grain_depth'], fd[f'{k}_grain_w']
        sel = (z >= 6) & (z <= 16)
        rat = w[sel] / np.interp(z[sel], zr[o], wr[o])
        fd[f'{k}_wratio_depth'], fd[f'{k}_wratio'] = z[sel], rat
        s['settling'] = dict(ratio_mean_6_16=float(rat.mean()), ratio_min_6_16=float(rat.min()),
                             ratio_max_6_16=float(rat.max()))
        s['ratio_R0'] = dict(
            ice_D16=s['excess_ice_loss_gv_D16'] / r0['excess_ice_loss_gv_D16'],
            **{f'core_{t}': s['footprint'][t]['core_loss_d3'] / r0['footprint'][t]['core_loss_d3'] for t in ('t2', 'D16')},
            **{f'ring_{t}': s['footprint'][t]['ring_loss_d3'] / r0['footprint'][t]['ring_loss_d3'] for t in ('t2', 'D16')},
            **{f'M{D}': s['dragdown'][D]['peak_gv'] / r0['dragdown'][D]['peak_gv'] for D in PLANES},
            speed_D16=s['final_speed_U'] / r0['final_speed_U'], suction=s['suction_peak_v'] / r0['suction_peak_v'],
            upwelling=s['upwelling_peak_v'] / r0['upwelling_peak_v'])
    # declared readings
    for k in NEW:
        s, r = sc[k], sc[k]['ratio_R0']
        slow = 1 - s['settling']['ratio_mean_6_16']
        Ms = [r[f'M{D}'] for D in PLANES]
        s['reading'] = dict(
            O1='hindered' if slow > 0.02 else 'not hindered',
            O1_slowdown=slow, O1_return_flow_floor=s['return_flow'] - r0['return_flow'],
            O2=('sub-linear' if min(Ms) < 0.8 else 'linear' if max(abs(x - 1) for x in Ms) <= 0.2 else 'super-linear'),
            O3=('linear' if abs(r['ice_D16'] - 1) <= 0.1 else 'saturating' if r['ice_D16'] < 0.9 else 'amplifying'))
    # G3: R0 re-scored here reproduces the 2b scores
    b = json.loads(SCORES_2B.read_text())['R0']
    g3 = {'excess_ice_loss_gv_D16': (r0['excess_ice_loss_gv_D16'], b['excess_ice_loss_gv_D16']),
          'core_loss_d3_D16': (r0['footprint']['D16']['core_loss_d3'], b['footprint']['D16']['core_loss_d3']),
          'ring_loss_d3_D16': (r0['footprint']['D16']['ring_loss_d3'], b['footprint']['D16']['ring_loss_d3']),
          **{f'M{D}': (r0['dragdown'][D]['peak_gv'], b['dragdown'][str(D)]['peak_gv']) for D in PLANES},
          'suction_peak_v': (r0['suction_peak_v'], b['suction_peak_v'])}
    rel = {q: abs(a / c - 1) for q, (a, c) in g3.items()}
    sc['G3'] = dict(max_rel=max(rel.values()), rel=rel, pass_=bool(max(rel.values()) <= 1e-6))
    # supplementary (not declared): ice loss at equal TIME t* = R0's D16 (C04/C06 reach D16 later)
    PEQ = pairs(t_end=r0['t_D16'])
    for k in ORDER:
        sc[k]['excess_ice_loss_gv_teq'] = float(PEQ[k].melt_excess[-1] / VG)
    for k in ORDER:
        sc[k]['ratio_R0']['ice_teq'] = sc[k]['excess_ice_loss_gv_teq'] / r0['excess_ice_loss_gv_teq']
        # upward volume flux at the near-ice plane per grain (cell-mean upwelling x cell area), ratio to R0
        sc[k]['ratio_R0']['upwelling_per_grain'] = sc[k]['ratio_R0']['upwelling'] * (L[k] / L['R0']) ** 2
        fd[f'{k}_ice_teq_curve'] = PEQ[k].melt_excess / VG
    # supplementary: confinement law w(L) = w_inf [1 - a (d/L)^p], exact through the three terminal speeds
    # (plateau mean 10-16 d), with w_inf free; compared with Schiller-Naumann afterwards
    from scipy.optimize import brentq
    x = np.array([1 / L[k] for k in ORDER])
    wt = np.array([float(np.mean(fd[f'{k}_grain_w'][(fd[f'{k}_grain_depth'] >= 10) & (fd[f'{k}_grain_depth'] <= 16)]))
                   for k in ORDER])

    def resid(p):
        a = (1 - wt[0] / wt[2]) / (x[0] ** p - wt[0] / wt[2] * x[2] ** p)
        return (1 - a * x[1] ** p) / (1 - a * x[2] ** p) - wt[1] / wt[2], a
    pexp = brentq(lambda q: resid(q)[0], 0.3, 6)
    a = resid(pexp)[1]
    winf = wt[2] / (1 - a * x[2] ** pexp)
    wsn = float(json.loads((STEP / 'inputs' / 'C04_n24' / 'case.json').read_text())['groups']['w_s_over_Uref'])
    sc['hindered_fit'] = dict(w_terminal_U={k: float(v) for k, v in zip(ORDER, wt)}, exponent=float(pexp), a=float(a),
                              w_inf_U=float(winf), w_SN_U=wsn, w_inf_over_SN=float(winf / wsn),
                              R0_over_isolated=float(1 - a * x[2] ** pexp),
                              pred_ratio_R0={f'C{Lp:02d}': float((1 - a / Lp ** pexp) / (1 - a * x[2] ** pexp)) for Lp in (12, 16)})
    fd['w_terminal'], fd['fit_p'], fd['fit_a'], fd['fit_winf'], fd['w_sn'] = wt, pexp, a, winf, wsn
    # 3b decision (declared rule)
    lin = all(sc[k]['reading']['O2'] == 'linear' and sc[k]['reading']['O3'] == 'linear' for k in NEW)
    sc['decision_3b'] = 'C16 only' if lin else 'C12 + C16'
    fd['nA_d2'] = np.array([nA(k) for k in ORDER])
    fd['L_d'] = np.array([L[k] for k in ORDER])
    fd['E_pct'] = np.array([sc[k]['enhancement_pct_D16'] for k in ORDER])
    fd['return_flow'] = np.array([return_flow(k) for k in ORDER])
    fd['settle_mean'] = np.array([sc[k]['settling']['ratio_mean_6_16'] for k in ORDER])
    for q in ('ice_D16', 'ice_teq', 'core_D16', 'ring_D16', 'core_t2', 'ring_t2', 'M2', 'M4', 'M8', 'suction', 'upwelling', 'upwelling_per_grain'):
        fd[f'ratio_{q}'] = np.array([sc[k]['ratio_R0'][q] for k in ORDER])
    np.savez_compressed(STEP / 'figdata' / '3a_metrics.npz', **fd)
    (STEP / 'results').mkdir(exist_ok=True)
    (STEP / 'results' / 'scores.json').write_text(
        json.dumps(sc, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else float(o)) + '\n')
    for k in ORDER:
        s, r = sc[k], sc[k]['ratio_R0']
        f2, f16 = s['footprint']['t2'], s['footprint']['D16']
        print(f"{k:4s} L {s['L_d']:.0f} nA {s['nA_d2']:.4f} tD16 {s['t_D16']:.3f}  dVI/Vg {s['excess_ice_loss_gv_D16']:.5f}"
              f"  E {s['enhancement_pct_D16']:.3f}%  ice/R0 {r['ice_D16']:.3f}  core/ring D16 {r['core_D16']:.2f}/{r['ring_D16']:.2f}"
              f"  t2 {r['core_t2']:.2f}/{r['ring_t2']:.2f}  M2/4/8 {r['M2']:.2f}/{r['M4']:.2f}/{r['M8']:.2f}"
              f"  w {s['settling']['ratio_mean_6_16']:.4f} [{s['settling']['ratio_min_6_16']:.4f}]"
              f"  ur {s['return_flow']:.4f}  supp {r['suction']:.2f} up {r['upwelling']:.2f}")
        print(f"      core%/ring% D16 {f16['core_pct']:.1f}/{f16['ring_pct']:.1f} r_ring {f16['r_ring']:.2f}"
              f"  edge/mean {f16['edge_over_mean']:.2f} (t2 {f2['edge_over_mean']:.2f})  r50 {f16['r50']:.2f}/{f16['r50_uniform']:.2f}"
              f"  plane-mean |v| {s['plane_mean_v_maxabs']:.2e}  {s.get('reading', '')}")
    print('G3', sc['G3']['max_rel'], sc['G3']['pass_'], ' 3b:', sc['decision_3b'])


if __name__ == '__main__':
    main()
