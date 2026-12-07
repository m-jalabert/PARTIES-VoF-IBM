#!/usr/bin/env python3
"""JFM campaign case builder (sub-step 0a).

Base = the archived cut24 deck (tools/base_cut24/, sha256-checked against the
run's own run.sha256).  Only keys that depend on the physical parameters, the
geometry, the resolution or the run length are rewritten; every other key is
copied verbatim.  The physics is a parametrised port of
P1b_shelf/scripts/prepare.py (three-equation state, EOS refit at 700 dbar,
liquidus secant, sublayer lengths, scaling).

    python jfm_case.py --case H075_n24 --group H --gap 0.75 --out <stage dir>
    python jfm_case.py --case R0_n24 --out <dir>             # = cut24 physics

Writes <out>/{parties.inp,p_mobile.inp,p_fixed.inp,stop.inp,
Boundary.scenario.h,case.json} and, unless --no-strip, the matched strip
control in <out>/strip/.  Nothing is submitted.

Use the default anaconda python3 (gsw 3.6.23); `module load python` breaks it.
"""
import argparse
import json
import math
import re
import shutil
from pathlib import Path

import gsw
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import erf

HERE = Path(__file__).resolve().parent
BASE = HERE / 'base_cut24'

# ------------------------------------------------------------ fixed physics
P = 700.0                                   # sea pressure, dbar
SA_M = 34.85                                # mixed-layer salinity (fixed: salinity scale)
GAMMA_T, GAMMA_S = 0.011, 3.1e-4            # Jenkins, Nicholls & Corr (2010)
T_ICE_INTERIOR = -20.0
RHO_I, C_I = 917.0, 2009.0
RHO_P = 2650.0                              # quartz
NU, KT, D_PHYS = 1.8e-6, 1.4e-7, 1.0e-9
CP, CP_SETUP, LATENT = 3991.86795711963, 3974.0, 333500.0
G = 9.81
ICE_THICKNESS = 2.0                         # d

# ------------------------------------------------------------ numerics rules
MAX_DT = {24: 0.005, 32: 0.0025}            # as run for cut24 / cut32
CFL = 0.3
SU_PER_MCELL_T = 14.2                       # measured cut24: 2294 SU / 19.46 Mcells / 8.3 t*
DT_COST_REF = 0.005
D16 = 16.0                                  # end rule: grain centre 16 d below the interface
WS_FACTOR = 0.92                            # cut24 terminal speed / Schiller-Naumann
T_ACC = 0.6                                 # cut24 acceleration lag (calibrated: D16 at t*=8.3)


def rho(sa, ct):
    return gsw.rho_t_exact(sa, gsw.t_from_CT(sa, ct, P), P)


def metrics(e):
    e = np.asarray(e)
    return dict(max_absolute=float(np.max(np.abs(e))), rms=float(np.sqrt(np.mean(e * e))))


def three_equation(ct_m, ustar):
    rho_w = float(rho(SA_M, ct_m))

    def wb_of(sb):
        return ustar * GAMMA_S * (SA_M - sb) / (RHO_I / rho_w * sb)

    def resid(sb):
        tb = gsw.CT_freezing(sb, P, 0)
        return (rho_w * CP_SETUP * ustar * GAMMA_T * (ct_m - tb)
                - RHO_I * wb_of(sb) * (LATENT + C_I * (tb - T_ICE_INTERIOR)))
    sb = brentq(resid, 1.0, SA_M - 1e-9)
    return float(sb), float(gsw.CT_freezing(sb, P, 0)), float(wb_of(sb))


def eos_fit(t_ref, dt, s_ref):
    """prepare.py's EOS_NONLINEAR q=2 fit, unchanged."""
    s_lo, s_hi, t_lo, t_hi = 10.0, 36.0, -2.2, 0.4
    sa, ct = [a.ravel() for a in np.meshgrid(np.linspace(s_lo, s_hi, 131),
                                             np.linspace(t_lo, t_hi, 105))]
    dens = rho(sa, ct)
    smd = np.linspace(s_lo, s_hi, 53)
    tmd = np.array([minimize_scalar(lambda t: -float(rho(s, t)), bounds=(-12., 6.),
                                    method='bounded').x for s in smd])
    k, t0 = np.polyfit(smd, tmd, 1)
    eps = 1e-4
    drdt = (rho(sa, ct + eps) - rho(sa, ct - eps)) / (2 * eps)
    x = -2 * (ct - t0 - k * sa)
    b = float(np.dot(x, drdt) / np.dot(x, x))
    a, h = np.linalg.lstsq(np.array([np.ones(sa.size), sa]).T,
                           dens + b * (ct - t0 - k * sa) ** 2, rcond=None)[0]
    assert b > 0 and h > 0
    sv, tv = np.meshgrid(np.linspace(s_lo, s_hi, 197), np.linspace(t_lo, t_hi, 157))
    exact = rho(sv, tv)
    fitted = a - b * (tv - t0 - k * sv) ** 2 + h * sv
    liquid = tv >= gsw.CT_freezing(sv, P, 0)
    coeffs = dict(eos_q=2.0, eos_betaT=float(b * dt ** 2 / (h * s_ref)), eos_betaS=1.0,
                  eos_Tmd0=float((t0 - t_ref) / dt), eos_Tmd_slope=float(k * s_ref / dt))
    record = dict(gsw_version=gsw.__version__, pressure_dbar=P,
                  dimensional_a_b_Tmd0_TmdSlope_h=[float(a), b, float(t0), float(k), float(h)],
                  density_error_over_haline_scale=metrics((fitted - exact)[liquid] / (h * s_ref)),
                  coefficients=coeffs)
    if dt < 0.5:
        record['warning'] = 'thermal driving < 0.5 K: check the fit box and the 1-D gate'
    return coeffs, record, float(h)


def physics(d, ct_m, ustar, sc):
    """Every physics-derived quantity, as in prepare.py, for one parameter set."""
    sb, tb, wb = three_equation(ct_m, ustar)
    t_ref, dT, s_ref = tb, ct_m - tb, SA_M
    delta_T, delta_S = KT / (ustar * GAMMA_T), D_PHYS / (ustar * GAMMA_S)
    ell_T = 2 * delta_T / math.sqrt(math.pi) / d
    ell_S = 2 * delta_S / math.sqrt(math.pi) / d
    s_i = sb / SA_M
    eos, eos_rec, h = eos_fit(t_ref, dT, s_ref)
    rho0 = float(rho(SA_M, ct_m))
    beta = h / rho0
    uref = math.sqrt(G * beta * s_ref * d)
    tref, re_, pr = d / uref, uref * d / NU, NU / KT
    pe_t, pe_s, st = re_ * pr, re_ * sc, CP * dT / LATENT
    gstar, rho_s = 1 / (beta * s_ref), RHO_P / rho0
    ga = re_ * math.sqrt((rho_s - 1) * gstar)
    rep = brentq(lambda r: r * (1 + 0.15 * r ** 0.687) - ga ** 2 / 18, 1e-6, 1e4)
    ws = rep * NU / d
    tf_m = float(gsw.CT_freezing(SA_M, P, 0))
    m_f = (tb - tf_m) / (SA_M - sb)
    a_f = tb + m_f * sb
    t_melt, lam_liq = (a_f - t_ref) / dT, m_f * s_ref / dT
    assert abs(t_melt - lam_liq * s_i) < 1e-12
    drho_L = rho0 - float(rho(sb, tb))            # interface-water density deficit
    ri_L = G * drho_L / rho0 * delta_S / ws ** 2
    return dict(
        sb=sb, tb=tb, wb=wb, delta_T=delta_T, delta_S=delta_S, ell_T=ell_T, ell_S=ell_S, s_i=s_i,
        eos=eos, eos_record=eos_rec, rho0=rho0, beta=beta, uref=uref, tref=tref, Re=re_, Pr=pr,
        Pe_T=pe_t, Pe_S=pe_s, St=st, G_star=gstar, rho_s=rho_s, Ga=ga, Re_p=rep, w_s=ws,
        w_s_star=ws / uref, T_melt=t_melt, liquidus_slope=lam_liq, a_f=a_f, m_f=m_f,
        drho_L=drho_L, Ri_L=ri_L, delta_S_d=delta_S / d, delta_T_d=delta_T / d,
        thermal_driving_K=ct_m - tf_m)


# ------------------------------------------------------------ deck editing
def set_key(text, section, key, value):
    """make_repair_pair.py's editor: replace key in [section], or append it."""
    lines = text.splitlines()
    start = next(i for i, l in enumerate(lines) if l.strip() == f'[{section}]')
    end = next((i for i in range(start + 1, len(lines)) if lines[i].startswith('[')), len(lines))
    for i in range(start + 1, end):
        if re.match(rf'\s*{re.escape(key)}\s*=', lines[i]):
            lines[i] = f'{key} = {value}'
            break
    else:
        raise KeyError(f'[{section}] {key} not in the base deck')
    return '\n'.join(lines) + '\n'


def section_of(text, key):
    sec = None
    for l in text.splitlines():
        m = re.match(r'\[(\w+)\]', l.strip())
        if m:
            sec = m.group(1)
        elif re.match(rf'\s*{re.escape(key)}\s*=', l):
            return sec
    raise KeyError(key)


def apply(text, keys):
    for k, v in keys.items():
        text = set_key(text, section_of(text, k), k, v)
    return text


def arr(vals):
    return '{' + ', '.join(repr(float(v)) for v in vals) + '}'


def t_end_d16(ph, depth0):
    """Predicted time for the grain centre to reach D16, x1.1 (plan §3)."""
    return 1.1 * ((D16 - depth0) / (WS_FACTOR * ph['w_s_star']) + T_ACC)


def build_resume(a):
    """Continuation of an existing run (R1): the source deck as run, resume = 1 (sub-step 1a)."""
    src = Path(a.resume_from).resolve()
    N = a.resume_index
    names = {f'Resume_{N}.h5': 'Resume.h5', f'Data_{N}.h5': f'Data_{N}.h5', f'Particle_{N}.h5': f'Particle_{N}.h5'}
    for s in names:
        if not (src / s).is_file():
            raise SystemExit(f'missing {src / s}')
    if a.t_end is None:
        raise SystemExit('--resume-from needs --t-end')
    import tempfile, h5py
    with tempfile.TemporaryDirectory() as tmp:          # the record of the identical default deck (cut24 physics)
        d = parser().parse_args(['--case', a.case, '--out', f'{tmp}/c', '--no-strip'])
        rec = build(d)
        body_of = lambda p: [l for l in p.read_text().splitlines()[1:] if not l.startswith('time_max')]
        if body_of(Path(tmp) / 'c' / 'parties.inp') != body_of(src / 'parties.inp'):
            raise SystemExit(f'{src}/parties.inp differs from the default deck: resume only reference-deck runs')
    with h5py.File(src / f'Resume_{N}.h5', 'r') as h:
        t0 = float(h['time'][()].ravel()[0])
    body = '\n'.join((src / 'parties.inp').read_text().splitlines()[1:]) + '\n'
    deck = apply(body, dict(resume=1, time_max=repr(a.t_end), output_time_interval=repr(a.output_dt),
                            output_time_interval_2d=repr(a.output_dt)))
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    (out / 'parties.inp').write_text(f'# {a.case}: JFM campaign, group {a.group}, resume of {src.name} '
                                     f'from output {N}, built by tools/jfm_case.py. See case.json.\n' + deck)
    for f in ('p_mobile.inp', 'p_fixed.inp', 'Boundary.scenario.h'):
        shutil.copy2(src / f, out / f)
    shutil.copy2(BASE / 'stop.inp', out / 'stop.inp')      # the source's stop.inp may hold a watchdog stop
    (out / 'resume.list').write_text(''.join(f'{src / s} {d}\n' for s, d in names.items()))
    cells = rec['geometry']['cells']
    rec.update(case=a.case, group=a.group, builder='tools/jfm_case.py --resume-from',
               base=f'{src} (output {N}, t* = {t0:g})')
    rec['parameters'].update(t_end=a.t_end, output_dt=a.output_dt, t_start=t0)
    rec['resume'] = dict(source_run=str(src), index=N, t_start=t0, files=names)
    rec['cost'] = dict(SU_estimate=cells / 1e6 * (a.t_end - t0) * SU_PER_MCELL_T
                       * (DT_COST_REF / rec['numerics']['dt_eff_est']),
                       SU_basis='14.2 SU/Mcell/t* (cut24), over t_end - t_start',
                       outputs=int(round((a.t_end - t0) / a.output_dt)),
                       raw_GB_estimate=round((a.t_end - t0) / a.output_dt) * cells * (4571529448 + 2049303720) / 19464192 / 1e9)
    (out / 'case.json').write_text(json.dumps(rec, indent=2) + '\n')
    return rec


def build(a):
    if a.resume_from:
        return build_resume(a)
    n = a.n_per_d
    max_dt = a.max_dt if a.max_dt else MAX_DT.get(n)
    if max_dt is None:
        raise SystemExit(f'no max_dt rule for {n}/d: pass --max-dt')
    n_cn = a.cn_from or n
    cn = 0.75 / n_cn
    ph = physics(a.d * 1e-3, a.ct_m, a.ustar * 1e-2, a.sc)
    H, L = a.H, a.L
    y_int = H - ICE_THICKNESS
    depth0 = a.gap + 0.5
    y_grain = y_int - depth0
    nx, ny, nz = round(L * n), round(H * n), round(L * n)
    for v, length in ((nx, L), (ny, H)):
        if abs(v - length * n) > 1e-9:
            raise SystemExit('L and H must be whole numbers of cells')
    t_end = a.t_end if a.t_end is not None else round(t_end_d16(ph, depth0), 2)
    out_dt = a.output_dt
    # effective dt for the cost: CFL at 0.92 w_s
    dt_eff = min(max_dt, a.cfl / n / (WS_FACTOR * ph['w_s_star']))
    cells = nx * ny * nz
    su = cells / 1e6 * t_end * SU_PER_MCELL_T * (DT_COST_REF / dt_eff)
    frames = int(round(t_end / out_dt)) + 1
    gb_frame = cells * (4571529448 + 2049303720) / 19464192 / 1e9   # cut24 Data + Resume per output
    phys_keys = dict(
        Re=repr(ph['Re']), stefan=repr(ph['St']), T_melt=repr(ph['T_melt']),
        liquidus_slope=repr(ph['liquidus_slope']),
        eos_betaT=repr(ph['eos']['eos_betaT']), eos_Tmd0=repr(ph['eos']['eos_Tmd0']),
        eos_Tmd_slope=repr(ph['eos']['eos_Tmd_slope']),
        sublayer_ell_T=repr(ph['ell_T']), sublayer_ell_S=repr(ph['ell_S']),
        sublayer_s_interface=repr(ph['s_i']),
        Pe=arr([ph['Pe_T'], ph['Pe_S'], ph['Pe_S']]),
        rho_s=repr(ph['rho_s']), rho_prImp=repr(ph['rho_s']),
        grav='{0.0, ' + repr(-ph['G_star']) + ', 0.0}')
    geo_keys = dict(xmax=repr(float(L)), ymax=repr(float(H)), zmax=repr(float(L)),
                    NXM=nx, NYM=ny, NZM=nz, vof_slab_x0=repr(y_int / H))
    num_keys = dict(Cn=repr(cn), Pe_CH=repr(0.9 / cn), melt_band_eps=repr(2 * cn),
                    max_dt=repr(max_dt), default_dt=repr(max_dt / 10), cfl=repr(a.cfl))
    if a.stefan_off:                                  # R4: melt source off (VOF_DIFFUSE.c, stefan == 0)
        phys_keys['stefan'] = repr(0.0)
    if a.passive:                                     # R5: no scalar buoyancy (Velocity.c EOS, b = 0)
        phys_keys.update(eos_betaT=repr(0.0), eos_betaS=repr(0.0))
    run_keys = dict(time_max=repr(t_end), output_time_interval=repr(out_dt),
                    output_time_interval_2d=repr(out_dt))
    base = (BASE / 'parties.inp').read_text()
    body = '\n'.join(base.splitlines()[1:]) + '\n'          # drop the cut24 header line
    deck = apply(body, {**phys_keys, **geo_keys, **num_keys, **run_keys})
    header = f'# {a.case}: JFM campaign, group {a.group}, built by tools/jfm_case.py. See case.json.\n'
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    (out / 'parties.inp').write_text(header + deck)
    (out / 'p_mobile.inp').write_text(f'1\n{L/2} {y_grain} {L/2} 0.5\n')
    for f in ('p_fixed.inp', 'stop.inp', 'Boundary.scenario.h'):
        shutil.copy2(BASE / f, out / f)
    record = dict(
        case=a.case, group=a.group, builder='tools/jfm_case.py',
        base='tools/base_cut24 (cut24, job 21795499)',
        parameters=dict(d_mm=a.d, gap_d=a.gap, L_d=L, H_d=H, n_per_d=n, cn_from=n_cn, Sc=a.sc,
                        CT_M_C=a.ct_m, ustar_cm_s=a.ustar, t_end=t_end, output_dt=out_dt,
                        max_dt=max_dt, cfl=a.cfl, stefan_off=a.stefan_off, passive=a.passive),
        groups=dict(Ga=ph['Ga'], Re_p=ph['Re_p'], w_s_mm_s=ph['w_s'] * 1e3, w_s_over_Uref=ph['w_s_star'],
                    delta_S_over_d=ph['delta_S_d'], delta_T_over_d=ph['delta_T_d'],
                    gap_over_delta_S=a.gap / ph['delta_S_d'], Pe_T=ph['Pe_T'], Pe_S=ph['Pe_S'],
                    Re=ph['Re'], St=ph['St'], Ri_L=ph['Ri_L'], drho_L_kg_m3=ph['drho_L'],
                    nA_d2=1 / L ** 2, phi_sheet=math.pi / 6 / L ** 2,
                    thermal_driving_K=ph['thermal_driving_K'], rho_s=ph['rho_s'], G_star=ph['G_star']),
        three_equation=dict(SA_interface=ph['sb'], CT_interface=ph['tb'], melt_rate_m_yr=ph['wb'] * 3.156e7,
                            delta_T_mm=ph['delta_T'] * 1e3, delta_S_mm=ph['delta_S'] * 1e3),
        scaling=dict(U_ref_mm_s=ph['uref'] * 1e3, t_ref_ms=ph['tref'] * 1e3, beta=ph['beta'],
                     rho0=ph['rho0'], T_melt=ph['T_melt'], liquidus_slope=ph['liquidus_slope'],
                     ell_T=ph['ell_T'], ell_S=ph['ell_S'], s_interface=ph['s_i']),
        eos=ph['eos_record'],
        geometry=dict(L=[L, H, L], N=[nx, ny, nz], cells=cells, y_interface=y_int,
                      grain_center=[L / 2, y_grain, L / 2], depth0_d=depth0),
        numerics=dict(Cn=cn, Pe_CH=0.9 / cn, melt_band_eps=2 * cn, max_dt=max_dt, dt_eff_est=dt_eff,
                      end_rule=f'D16: t_end = 1.1*((16 - depth0)/(0.92 w_s*) + 0.6)'),
        cost=dict(SU_estimate=su, SU_basis='14.2 SU/Mcell/t* at dt 0.005 (cut24), scaled by 0.005/dt_eff',
                  outputs=frames, raw_GB_estimate=frames * gb_frame))
    (out / 'case.json').write_text(json.dumps(record, indent=2) + '\n')
    if not a.no_strip:
        s = out / 'strip'
        s.mkdir()
        sw = 4 / n
        sdeck = apply(deck, dict(xmax=repr(sw), zmax=repr(sw), NXM=4, NZM=4,
                                 output_time_interval=repr(2.0), output_time_interval_2d=repr(2.0),
                                 eos_betaT=repr(0.0), eos_betaS=repr(0.0)))
        (s / 'parties.inp').write_text(f'# {a.case}_ctrl: no-grain strip control (buoyancy off). See ../case.json.\n'
                                       + sdeck)
        (s / 'p_mobile.inp').write_text('0\n')
        for f in ('p_fixed.inp', 'stop.inp', 'Boundary.scenario.h'):
            shutil.copy2(BASE / f, s / f)
    return record


def parser():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--case', required=True)
    p.add_argument('--group', default='R')
    p.add_argument('--out', required=True)
    p.add_argument('--d', type=float, default=0.2, help='grain diameter, mm')
    p.add_argument('--gap', type=float, default=0.35, help='grain-top gap below the interface, d')
    p.add_argument('--L', type=float, default=8.0, help='lateral period, d')
    p.add_argument('--H', type=float, default=22.0, help='box height incl. 2 d of ice, d')
    p.add_argument('--n-per-d', type=int, default=24)
    p.add_argument('--cn-from', type=int, default=None, help='take Cn from this resolution (R3)')
    p.add_argument('--max-dt', type=float, default=None)
    p.add_argument('--sc', type=float, default=70.0)
    p.add_argument('--ct-m', type=float, default=0.0, help='mixed-layer CT, deg C')
    p.add_argument('--ustar', type=float, default=0.5, help='friction velocity, cm/s')
    p.add_argument('--t-end', type=float, default=None, help='default: the D16 rule')
    p.add_argument('--output-dt', type=float, default=0.1)
    p.add_argument('--no-strip', action='store_true')
    p.add_argument('--cfl', type=float, default=CFL)
    p.add_argument('--stefan-off', action='store_true', help='stefan = 0: melting off (R4)')
    p.add_argument('--passive', action='store_true', help='eos_betaT = eos_betaS = 0: passive scalars (R5)')
    p.add_argument('--resume-from', default=None, help='source run directory (R1); needs --resume-index, --t-end')
    p.add_argument('--resume-index', type=int, default=None)
    return p


if __name__ == '__main__':
    rec = build(parser().parse_args())
    g = rec['groups']
    print(f"{rec['case']}: N={rec['geometry']['N']} t_end={rec['parameters']['t_end']} "
          f"SU~{rec['cost']['SU_estimate']:.0f} raw~{rec['cost']['raw_GB_estimate']:.0f} GB | "
          f"Ga={g['Ga']:.3g} Re_p={g['Re_p']:.3g} dS/d={g['delta_S_over_d']:.3g} "
          f"Pe_S={g['Pe_S']:.3g} Ri_L={g['Ri_L']:.3g}")
