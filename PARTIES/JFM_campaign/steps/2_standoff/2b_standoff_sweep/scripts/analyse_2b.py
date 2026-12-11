#!/usr/bin/env python3
"""2b: figure data and the declared scores (G4, O1-O5) for the six-point standoff sweep
H025, R0, H075, H150, H200, H300 (all 24/d, dt 0.005, control R1_n24_ctrl; R0 its own strip).

    python analyse_2b.py           -> figdata/2b_metrics.npz, results/scores.json
"""
import json

import numpy as np

from _setup import CORE_R, DELTA_S, GAP, NEW, ORDER, PLANES, STEP, T_EQ, near_plane, pairs


def footprint_stats(p, F, k):
    from jfm_lib import d3_footprint as d3
    thin = -float(d3.control_dh(p, F['t'][k:k + 1], F['t0'])[0])
    r, prof = d3.radial(F, k)
    L = F['loss'][k]
    core = float(L[F['r'] < CORE_R].sum() * F['cell'])
    tot = d3.integral(F, k)
    return dict(t=float(F['t'][k]), core_pct=100 * float(prof[0]) / thin, ring_pct=100 * float(np.nanmax(prof)) / thin,
                r_ring=float(r[np.nanargmax(prof)]), core_loss_d3=core, ring_loss_d3=tot - core,
                total_loss_d3=tot, r=r, prof=prof / thin * 100)


def rank(a):
    return np.argsort(np.argsort(a)).astype(float)


def fits(g, E):
    """O3: power law E = A (g/d)^b and exponential E = A exp(-g/ell), least squares in log E."""
    g, E = np.asarray(g, float), np.asarray(E, float)
    y = np.log(E)
    b, a = np.polyfit(np.log(g), y, 1)
    res_p = y - (a + b * np.log(g))
    s, c = np.polyfit(g, y, 1)
    res_e = y - (c + s * g)
    # half-gap: log-linear interpolation of E against g between the bracketing points
    i = int(np.argmax(E < 0.5))
    g50 = float(g[i - 1] + (np.log(0.5) - y[i - 1]) * (g[i] - g[i - 1]) / (y[i] - y[i - 1])) if i > 0 else float('nan')
    return dict(powerlaw=dict(A=float(np.exp(a)), exponent=float(b), rms_logE=float(np.sqrt(np.mean(res_p ** 2))),
                              resid_logE=res_p.tolist()),
                exp=dict(A=float(np.exp(c)), ell_d=float(-1 / s), ell_over_deltaS=float(-1 / s / DELTA_S),
                         rms_logE=float(np.sqrt(np.mean(res_e ** 2))), resid_logE=res_e.tolist()),
                g50_d=g50, g50_over_deltaS=g50 / DELTA_S)


def main():
    from jfm_lib import VG
    from jfm_lib import d1_settling as d1
    from jfm_lib import d2_melt as d2
    from jfm_lib import d3_footprint as d3
    from jfm_lib import d4_dragdown as d4
    P16, PEQ = pairs(), pairs(t_end=T_EQ)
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
        fd[f'{k}_grain_depth'], fd[f'{k}_grain_w'] = gz, gw
        dd = d4.dragdown(p)
        NP = near_plane(k)
        early = NP['time'] < 2.0 + 1e-9
        vmax = NP['v'][early].mean(axis=2).reshape(early.sum(), -1).max(axis=1)
        fd[f'{k}_suction_t'], fd[f'{k}_suction_vmax'] = NP['time'][early], vmax
        sc[k] = dict(gap_d=GAP[k], gap_over_deltaS=GAP[k] / DELTA_S, t_D16=p.t_end,
                     excess_ice_loss_gv_D16=float(p.melt_excess[-1] / VG), enhancement_pct_D16=m['enhancement_percent'],
                     excess_ice_loss_gv_teq=float(PEQ[k].melt_excess[-1] / VG),
                     footprint=fs, dragdown={D: dd[D] for D in PLANES}, final_speed_U=st['final_speed_U'],
                     suction_peak_v=float(vmax.max()), suction_t_peak=float(NP['time'][early][int(vmax.argmax())]))
    r0 = sc['R0']
    # G4 settling: grain speed / R0's at the same depth, 6 d to 16 d
    zr, wr = fd['R0_grain_depth'], fd['R0_grain_w']
    o = np.argsort(zr)
    for k in ORDER:
        s = sc[k]
        z, w = fd[f'{k}_grain_depth'], fd[f'{k}_grain_w']
        sel = (z >= 6) & (z <= 16)
        dev = np.abs(w[sel] / np.interp(z[sel], zr[o], wr[o]) - 1)
        s['G4_max_dev_6_16'] = float(dev.max())
        s['ratio_R0'] = dict(
            ice_D16=s['excess_ice_loss_gv_D16'] / r0['excess_ice_loss_gv_D16'],
            ice_teq=s['excess_ice_loss_gv_teq'] / r0['excess_ice_loss_gv_teq'],
            core_D16=s['footprint']['D16']['core_loss_d3'] / r0['footprint']['D16']['core_loss_d3'],
            ring_D16=s['footprint']['D16']['ring_loss_d3'] / r0['footprint']['D16']['ring_loss_d3'],
            **{f'M{D}': s['dragdown'][D]['peak_gv'] / r0['dragdown'][D]['peak_gv'] for D in PLANES},
            speed_D16=s['final_speed_U'] / r0['final_speed_U'], suction=s['suction_peak_v'] / r0['suction_peak_v'])
    g = np.array([GAP[k] for k in ORDER])
    sw = {}
    for tag in ('ice_D16', 'ice_teq'):
        E = np.array([sc[k]['ratio_R0'][tag] for k in ORDER])
        steps = np.diff(E)
        sw[tag] = dict(E=E.tolist(), monotonic=bool(np.all(steps < 0)),
                       rises_gt_4pct=[f'{ORDER[i]}->{ORDER[i + 1]}' for i in range(len(steps)) if steps[i] > 0.04],
                       fits=fits(g, E))
    sup = np.array([sc[k]['suction_peak_v'] for k in ORDER])
    Ed = np.array(sw['ice_D16']['E'])
    sw['suction_spearman_ice_D16'] = float(np.corrcoef(rank(sup), rank(Ed))[0, 1])
    sw['G4_pass'] = {k: bool(sc[k]['G4_max_dev_6_16'] <= 0.02) for k in ORDER}
    sw['dragdown'] = {f'M{D}': [sc[k]['ratio_R0'][f'M{D}'] for k in ORDER] for D in PLANES}
    sw['order'], sw['gap_d'] = list(ORDER), g.tolist()
    sc['sweep'] = sw
    fd['gap_d'], fd['E_D16'], fd['E_teq'] = g, Ed, np.array(sw['ice_teq']['E'])
    for q in ('core_D16', 'ring_D16', 'M2', 'M4', 'M8', 'suction'):
        fd[f'ratio_{q}'] = np.array([sc[k]['ratio_R0'][q] for k in ORDER])
    np.savez_compressed(STEP / 'figdata' / '2b_metrics.npz', **fd)
    (STEP / 'results').mkdir(exist_ok=True)
    (STEP / 'results' / 'scores.json').write_text(
        json.dumps(sc, indent=1, default=lambda o: o.tolist() if hasattr(o, 'tolist') else float(o)) + '\n')
    for k in ORDER:
        s, r = sc[k], sc[k]['ratio_R0']
        print(f"{k:5s} g {s['gap_d']:.2f} ({s['gap_over_deltaS']:.2f} dS)  dVI/Vg {s['excess_ice_loss_gv_D16']:.5f}"
              f"  E D16/teq {r['ice_D16']:.3f}/{r['ice_teq']:.3f}  core/ring {r['core_D16']:.2f}/{r['ring_D16']:.2f}"
              f"  M2/4/8 {r['M2']:.2f}/{r['M4']:.2f}/{r['M8']:.2f}  supp {r['suction']:.2f}  G4 {s['G4_max_dev_6_16']:.4f}"
              f"  w {r['speed_D16']:.4f}")
    print(json.dumps({t: {a: b for a, b in sw[t].items() if a != 'E'} for t in ('ice_D16', 'ice_teq')}, indent=1))
    print('spearman(suction, E)', sw['suction_spearman_ice_D16'])


if __name__ == '__main__':
    main()
