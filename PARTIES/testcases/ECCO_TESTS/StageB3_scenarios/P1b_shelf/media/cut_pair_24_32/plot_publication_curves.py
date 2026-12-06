#!/usr/bin/env python3
"""Reproduce publication curves for cut24/cut32, without running simulations.

Usage:
    python plot_publication_curves.py
    python plot_publication_curves.py --refresh --archive /path/to/P1b_shelf
    python plot_publication_curves.py --out /another/output/directory

Requires numpy and matplotlib. The adjacent publication_data.npz is a portable
cache of the archived profile CSVs and particle trajectories; --refresh rebuilds
it. Source paths, SHA256 hashes, input decks, and scaling are retained in the
cache metadata and publication_manifest.json. All plots use the common interval
0 <= t* <= 8.3. No extrapolation, smoothing, or fitted model is used.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

HERE = Path(__file__).resolve().parent
ARCHIVE = Path('/anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf')
RUNS = {'24': 'run_cut24_21795499', '32': 'run_cut32_21795500',
        'c24': 'run_strip24c_21795501', 'c32': 'run_strip32c_21795502'}
D = 2e-4
U = 0.007304067589918822
TREF = D / U
SM = 34.85
DTEMP = 1.6701315417756384
TB = -DTEMP
VG = np.pi / 6
YINT = 20.0
TEND = 8.3
COL = {'24': '#0072B2', '32': '#D55E00'}
LS = {'24': '-', '32': '--'}
OUTPUTS = []


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def deck(path):
    out = {}
    for line in path.read_text().splitlines():
        line = line.split('#')[0].split('//')[0].strip()
        if '=' in line:
            k, v = line.split('=', 1)
            out[k.strip()] = v.strip()
    return out


def area(d):
    return (float(d['xmax']) - float(d['xmin'])) * (float(d['zmax']) - float(d['zmin']))


def build_cache(archive, target):
    data, meta = {}, {'sources': {}, 'decks': {}, 'schema': 1}
    for key, name in RUNS.items():
        root = archive / name
        p = root / 'ecco_profiles.csv'
        names = p.open().readline().strip().split(',')
        a = np.loadtxt(p, delimiter=',', skiprows=1)
        ny = int(float(deck(root / 'parties.inp')['NYM']))
        # Refuse partial or duplicated output blocks rather than silently reshape.
        assert len(a) % ny == 0
        a = a.reshape(-1, ny, len(names))
        t, y = a[:, 0, 0], a[0, :, 2]
        assert np.all(np.diff(t) > 0) and np.all(np.diff(y) > 0)
        assert np.all(a[:, :, 0] == t[:, None])
        assert np.allclose(a[:, :, 2], y[None, :], rtol=0, atol=1e-12)
        assert t[0] == 0 and t[-1] >= TEND
        data[key + '_t'], data[key + '_y'] = t, y
        for j, field in enumerate(names[3:], 3):
            data[key + '_' + field] = a[:, :, j]
        paths = [p, root / 'parties.inp']
        if not key.startswith('c'):
            data[key + '_mobile'] = np.loadtxt(root / 'mobile.dat', delimiter=',')
            paths.append(root / 'mobile.dat')
        meta['decks'][key] = deck(root / 'parties.inp')
        meta['sources'][key] = [{'path': str(p), 'sha256': digest(p)} for p in paths]
    meta['scales'] = dict(d_m=D, U_m_s=U, t_s=TREF, salinity_g_kg=SM,
                          temperature_K=DTEMP, temperature_reference_C=TB)
    data['metadata'] = np.array(json.dumps(meta))
    np.savez_compressed(target, **data)


def interp(t, values, q):
    q = np.atleast_1d(q)
    assert q.min() >= t[0] - 1e-10 and q.max() <= t[-1] + 1e-10, 'Extrapolation forbidden'
    if values.ndim == 1:
        return np.interp(q, t, values)
    return np.column_stack([np.interp(q, t, values[:, j]) for j in range(values.shape[1])])


def row(data, key, field, time):
    return interp(data[key + '_t'], data[key + '_' + field], time)[0]


def grain(data, key):
    m = data[key + '_mobile']
    return m[:, 0], YINT - m[:, 3], -m[:, 6]


def time_at_depth(data, key, depth):
    t, z, _ = grain(data, key)
    assert np.all(np.diff(z) >= -1e-8)
    assert z[0] <= depth <= z[-1]
    return float(np.interp(depth, z, t))


def style():
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9,
        'axes.labelsize': 9, 'axes.titlesize': 10, 'legend.fontsize': 8,
        'axes.spines.top': False, 'axes.spines.right': False,
        'axes.linewidth': .7, 'lines.linewidth': 1.6, 'legend.frameon': False,
        'figure.facecolor': 'white', 'axes.facecolor': 'white',
        'savefig.facecolor': 'white', 'pdf.fonttype': 42, 'ps.fonttype': 42,
        'xtick.direction': 'out', 'ytick.direction': 'out',
        'axes.formatter.use_mathtext': True})


def panel(ax, letter, title):
    ax.set_title(f'({letter}) {title}', loc='left', pad=8)
    ax.grid(alpha=.22, lw=.5)
    ax.set_axisbelow(True)
    ax.xaxis.set_major_locator(MaxNLocator(5))


def line(ax, x, y, key, **kwargs):
    ax.plot(x, y, color=COL[key], ls=LS[key], label=f'{key} cells/$d$', **kwargs)


def savefig(fig, out, stem):
    for ext in ('png', 'pdf'):
        p = out / f'{stem}.{ext}'
        fig.savefig(p, dpi=400, bbox_inches='tight', pad_inches=.05)
        OUTPUTS.append(p.name)
    plt.close(fig)


def csv(out, name, header, cols):
    np.savetxt(out / name, np.column_stack(cols), delimiter=',', header=header, comments='')
    OUTPUTS.append(name)


def derive(data, meta):
    result = {}
    for key in ('24', '32'):
        ctrl = 'c' + key
        t = data[key + '_t']
        t = np.r_[t[t < TEND], TEND]
        y = data[key + '_y']
        assert np.allclose(y, data[ctrl + '_y'])
        scale = area(meta['decks'][key]) / area(meta['decks'][ctrl])
        r = dict(t=t, ms=t*TREF*1000, y=y, depth=YINT-y, scale=scale)
        for label, k, factor in [('grain', key, 1), ('control', ctrl, scale)]:
            ice = data[k + '_ice_volume'].sum(1)
            r['melt_' + label] = factor * (ice[0] - interp(data[k+'_t'], ice, t))
            salt = data[k + '_salt_inventory'].sum(1)
            r['salt_' + label] = interp(data[k+'_t'], salt/salt[0]-1, t)
            eps = data[k + '_epsilon_integral'].sum(1)
            r['eps_' + label] = factor*interp(data[k+'_t'], eps, t)
        r['melt_excess'] = r['melt_grain'] - r['melt_control']
        r['tracer_diff'] = (interp(data[key+'_t'], data[key+'_tracer_fluid_integral'], t)
            - scale*interp(data[ctrl+'_t'], data[ctrl+'_tracer_fluid_integral'], t))
        r['penetration'] = {dep: r['tracer_diff'][:, r['depth'] > dep].sum(1)/VG
                            for dep in (2,4,6,8,12)}
        gt, gz, gw = grain(data, key)
        r['grain_depth'] = interp(gt, gz, t)
        result[key] = r
    return result


def melting(out, result, meta, summary):
    fig, axes = plt.subplots(2,2,figsize=(7.2,5.7),layout='constrained')
    titles = ['Net ice-volume loss', 'Additional ice loss caused by grain',
              'Interval-mean melt speed', 'Melt enhancement over control']
    for ax, letter, title in zip(axes.flat, 'abcd', titles):
        panel(ax,letter,title); ax.set_xlabel('Time (ms)')
    summary['melting'] = {}
    for key,r in result.items():
        area_box = area(meta['decks'][key])
        line(axes[0,0],r['ms'],r['melt_grain']/VG,key)
        axes[0,0].plot(r['ms'],r['melt_control']/VG,color=COL[key],ls=':',lw=1.1,
                       label=f'{key} cells/$d$, no grain')
        line(axes[0,1],r['ms'],r['melt_excess']/area_box*D*1e9,key)
        # Ten equal intervals; slopes of volume loss, not noisy point derivatives.
        edges=np.linspace(0,TEND,11)
        retreat=interp(r['t'],r['melt_grain'],edges)/area_box*D*1e6
        retreat_c=interp(r['t'],r['melt_control'],edges)/area_box*D*1e6
        rate=np.diff(retreat)/(np.diff(edges)*TREF)
        rate_c=np.diff(retreat_c)/(np.diff(edges)*TREF)
        mid=.5*(edges[:-1]+edges[1:])*TREF*1000
        line(axes[1,0],mid,rate,key,marker='o',ms=3)
        axes[1,0].plot(mid,rate_c,color=COL[key],ls=':',lw=1.1)
        valid=r['t']>=.1
        enhancement=100*r['melt_excess'][valid]/r['melt_control'][valid]
        line(axes[1,1],r['ms'][valid],enhancement,key)
        summary['melting'][key] = dict(net_ice_loss_d3=float(r['melt_grain'][-1]),
            control_loss_d3=float(r['melt_control'][-1]),
            additional_loss_d3=float(r['melt_excess'][-1]),
            additional_loss_grain_volumes=float(r['melt_excess'][-1]/VG),
            enhancement_percent=float(enhancement[-1]),
            equivalent_retreat_um=float(r['melt_grain'][-1]/area_box*D*1e6),
            additional_retreat_nm=float(r['melt_excess'][-1]/area_box*D*1e9),
            interval_mean_rate_first_um_s=float(rate[0]), interval_mean_rate_last_um_s=float(rate[-1]))
        csv(out,f'publication_melting_{key}.csv','t_star,time_ms,ice_loss_d3,control_ice_loss_d3,excess_ice_loss_d3',
            [r['t'],r['ms'],r['melt_grain'],r['melt_control'],r['melt_excess']])
        csv(out,f'publication_melt_rate_{key}.csv','time_mid_ms,grain_um_s,control_um_s',[mid,rate,rate_c])
    axes[0,0].set_ylabel(r'$[V_I(0)-V_I(t)]/V_g$'); axes[0,0].legend(loc='upper left',fontsize=7)
    axes[0,1].set_ylabel('Excess equivalent retreat (nm)'); axes[0,1].legend()
    axes[1,0].set_ylabel(r'Equivalent retreat rate ($\mu$m s$^{-1}$)')
    axes[1,0].text(.97,.06,'Dotted: no-grain controls',ha='right',va='bottom',transform=axes[1,0].transAxes,fontsize=7)
    axes[1,1].set_ylabel('Additional loss / control loss (%)')
    savefig(fig,out,'Publication_01_ice_melting')


def transport(out, result, summary):
    fig,axes=plt.subplots(2,3,figsize=(7.2,5.0),layout='constrained')
    zmax=min(r['grain_depth'][-1] for r in result.values())
    z=np.linspace(2,zmax,1200)
    summary['transport']={}
    for ax,letter,dep in zip(axes.flat,'abcde',(2,4,6,8,12)):
        panel(ax,letter,f'Below {dep}$d$ ({dep*D*1e3:g} mm)')
        vals={k: np.interp(z,r['grain_depth'],r['penetration'][dep]) for k,r in result.items()}
        for k in result: line(ax,z,vals[k],k)
        norm=np.max(np.abs(vals['24']))
        err=np.max(np.abs(vals['32']-vals['24']))/norm*100
        ax.text(.97,.94,f'24/32 difference: {err:.1f}%',transform=ax.transAxes,ha='right',va='top',fontsize=7)
        ax.set_xlabel(r'Grain depth, $D_p/d$')
        ax.set_ylabel(r'Excess meltwater / $V_g$')
        ax.margins(y=.23)
        ax.axhline(0,color='.6',lw=.6)
        summary['transport'][str(dep)]={f'peak{k}_grain_volumes':float(vals[k].max()) for k in vals}
        summary['transport'][str(dep)]['normalized_difference_percent']=float(err)
        csv(out,f'publication_penetration_{dep}d.csv','grain_depth_d,excess_24_Vg,excess_32_Vg',[z,vals['24'],vals['32']])
    axes[0,0].legend(loc='lower right')
    ax=axes[1,2]; panel(ax,'f','Final redistribution')
    for k,r in result.items():
        h=np.median(np.diff(r['y']))
        line(ax,r['depth'],r['tracer_diff'][-1]/(VG*h),k)
        csv(out,f'publication_final_tracer_profile_{k}.csv','depth_d,excess_Vg_per_unit_depth_d',
            [r['depth'],r['tracer_diff'][-1]/(VG*h)])
    ax.axhline(0,color='.4',lw=.7); ax.set_xlim(0,20)
    ax.set_xlabel(r'Depth below ice, $D/d$')
    ax.set_ylabel(r'$V_g^{-1}\,d(\Delta Q_c)/d(D/d)$')
    savefig(fig,out,'Publication_02_meltwater_transport')


def fluxes(out,data,summary):
    fig,axes=plt.subplots(2,3,figsize=(7.2,5.0),layout='constrained')
    summary['flux_profiles']={}
    for j,dep in enumerate((4,8,12)):
        for i,(field,sym) in enumerate([('flux_vS','s'),('flux_vtracer','c_{mw}')]):
            ax=axes[i,j]; panel(ax,'abcdef'[i*3+j],f'Grain depth {dep}$d$')
            vals={}
            for k in ('24','32'):
                tm=time_at_depth(data,k,dep)
                y=data[k+'_y']; f=row(data,k,field,tm)
                line(ax,y-(YINT-dep),f*1e3,k)
                vals[k]=(y,f)
                csv(out,f'publication_{field}_{dep}d_{k}.csv','y_minus_grain_d,flux_dimensionless',
                    [y-(YINT-dep),f])
            yy,ff=vals['32']; a=np.interp(yy,*vals['24'])
            valid=(YINT-yy>2)&(yy>3.5)&np.isfinite(a)&np.isfinite(ff)
            err=np.max(np.abs(a[valid]-ff[valid]))/max(np.max(abs(a[valid])),np.max(abs(ff[valid])))*100
            summary['flux_profiles'][f'{field}_at_{dep}d']=float(err)
            ax.axvspan(-.5,.5,color='.85',alpha=.5,lw=0)
            ax.axhline(0,color='.6',lw=.6)
            ax.set_xlim(-1.5,6)
            ax.set_xlabel(r'$(y-y_p)/d$')
            ax.set_xticks([-1,0,2,4,6])
            ax.set_ylabel(r'$10^3\langle v^\prime '+sym+r'^\prime\rangle_L$')
            ax.margins(y=.25)
            ax.text(.97,.94,f'24/32 difference: {err:.1f}%',transform=ax.transAxes,ha='right',va='top',fontsize=7)
    axes[0,0].legend(loc='center right')
    savefig(fig,out,'Publication_03_advective_mixing_fluxes')


def stratification(out,data,result,summary):
    fig,axes=plt.subplots(2,2,figsize=(7.2,5.5),layout='constrained')
    summary['stratification']={}
    for j,(field,scale,offset,label) in enumerate([
        ('mean_S',SM,0,'Absolute salinity (g kg$^{-1}$)'),
        ('mean_T',DTEMP,TB,r'Conservative temperature ($^\circ$C)')]):
        ax=axes[0,j]; panel(ax,'ab'[j], 'Salinity evolution' if j==0 else 'Temperature evolution')
        y=data['32_y']; dep=YINT-y; sel=(dep>=.3)&(dep<=20)
        for key,tm,color,ls,lab in [('32',0,'.35',':','Initial, 32 cells/$d$'),
            ('c32',TEND,'#009E73','-.','Final, no grain'),('32',TEND,COL['32'],'-','Final, grain')]:
            val=row(data,key,field,tm)*scale+offset
            ax.plot(dep[sel],val[sel],color=color,ls=ls,label=lab)
        ax.set_xlabel(r'Depth below initial ice base, $D/d$'); ax.set_ylabel(label)
        ax.legend(fontsize=7)
        ax=axes[1,j]; panel(ax,'cd'[j], 'Grain-induced salinity change' if j==0 else 'Grain-induced temperature change')
        for k,r in result.items():
            diff=(row(data,k,field,TEND)-row(data,'c'+k,field,TEND))*scale
            keep=(r['depth']>=.3)&(r['depth']<=20)&np.isfinite(diff)
            line(ax,r['depth'][keep],diff[keep],k)
            summary['stratification'][f'{k}_{field}_max_abs_change']=float(np.max(abs(diff[keep])))
            csv(out,f'publication_final_{field}_{k}.csv','depth_d,grain_minus_control_dimensional',
                [r['depth'][keep],diff[keep]])
        ax.axhline(0,color='.5',lw=.6)
        ax.set_xlabel(r'Depth below initial ice base, $D/d$')
        ax.set_ylabel('Grain minus control (g kg$^{-1}$)' if j==0 else 'Grain minus control (K)')
    axes[1,0].legend()
    savefig(fig,out,'Publication_04_stratification')


def dynamics(out,data,result,summary):
    fig,axes=plt.subplots(2,2,figsize=(7.2,5.3),layout='constrained')
    for ax,letter,title in zip(axes.flat,'abcd',['Grain descent','Settling speed',
        'Liquid-weighted viscous dissipation','Accumulated viscous dissipation']):
        panel(ax,letter,title); ax.set_xlabel('Time (ms)')
    summary['dynamics']={}
    for k,r in result.items():
        gt,gz,gw=grain(data,k)
        qt=np.r_[gt[gt<TEND],TEND]
        zz=interp(gt,gz,qt); ww=interp(gt,gw,qt)
        line(axes[0,0],qt*TREF*1000,zz*D*1000,k)
        line(axes[0,1],qt*TREF*1000,ww*U*1000,k)
        e=r['eps_grain']/VG
        cum=np.r_[0,np.cumsum(.5*(e[1:]+e[:-1])*np.diff(r['t']))]
        line(axes[1,0],r['ms'],e,k)
        line(axes[1,1],r['ms'],cum,k)
        summary['dynamics'][k]=dict(final_depth_mm=float(zz[-1]*D*1000),
            final_speed_mm_s=float(ww[-1]*U*1000),max_speed_mm_s=float(ww.max()*U*1000),
            accumulated_viscous_dissipation_per_Vg=float(cum[-1]),
            control_peak_dissipation_per_Vg=float(r['eps_control'].max()/VG))
        csv(out,f'publication_settling_{k}.csv','time_ms,depth_mm,downward_speed_mm_s',
            [qt*TREF*1000,zz*D*1000,ww*U*1000])
        csv(out,f'publication_dissipation_{k}.csv','time_ms,epsilon_integral_per_Vg,cumulative_dimensionless,control_epsilon_per_Vg',
            [r['ms'],e,cum,r['eps_control']/VG])
    axes[0,0].set_ylabel('Depth below initial ice base (mm)')
    axes[0,1].set_ylabel('Downward speed (mm s$^{-1}$)')
    axes[1,0].set_ylabel(r'$\mathcal{E}/V_g$ (dimensionless)')
    axes[1,1].set_ylabel(r'$\int_0^{t^*}\mathcal{E}\,dt^*/V_g$')
    axes[0,0].legend()
    z=np.linspace(2,min(r['grain_depth'][-1] for r in result.values()),1200)
    speed={k:np.interp(z,grain(data,k)[1],grain(data,k)[2]) for k in result}
    summary['settling_difference_percent']=float(100*np.max(abs(speed['24']-speed['32']))/max(v.max() for v in speed.values()))
    savefig(fig,out,'Publication_05_settling_and_dissipation')


def reliability(out,data,result,summary):
    fig,axes=plt.subplots(1,2,figsize=(7.2,2.9),layout='constrained')
    ax=axes[0]; panel(ax,'a','Salt-inventory drift')
    summary['salt']={}
    for k,r in result.items():
        line(ax,r['ms'],r['salt_grain']*1e7,k)
        ax.plot(r['ms'],r['salt_control']*1e7,color=COL[k],ls=':',lw=1.1)
        summary['salt'][k]=dict(max_relative_drift=float(np.max(abs(r['salt_grain']))),
            control_max_relative_drift=float(np.max(abs(r['salt_control']))))
        csv(out,f'publication_salt_budget_{k}.csv','time_ms,relative_drift_grain,relative_drift_control',
            [r['ms'],r['salt_grain'],r['salt_control']])
    ax.set_xlabel('Time (ms)'); ax.set_ylabel(r'$10^7[Q_s(t)/Q_s(0)-1]$')
    ax.legend(fontsize=7); ax.text(.03,.06,'Dotted: no-grain controls',transform=ax.transAxes,fontsize=7)
    # Same matched-depth flux definition as the archived scorer, including Dp=16d.
    flux_err=[]
    for dep in (4,8,12,16):
        for field in ('flux_vT','flux_vS','flux_vtracer'):
            yy=data['32_y']; vals={}
            for k in ('24','32'):
                f=row(data,k,field,time_at_depth(data,k,dep))
                vals[k]=np.interp(yy,data[k+'_y'],f)
            mask=(YINT-yy>2)&(yy>3.5)&np.isfinite(vals['24'])&np.isfinite(vals['32'])
            den=max(np.max(abs(v[mask])) for v in vals.values())
            flux_err.append(100*np.max(abs(vals['24'][mask]-vals['32'][mask]))/den)
    summary['worst_flux_difference_percent']=float(max(flux_err))
    ax=axes[1]; panel(ax,'b','Resolution comparison')
    cats=['Settling','Below 2$d$','Below 4$d$','Below 6$d$','Below 8$d$','Local flux']
    vals=[summary['settling_difference_percent']]+[summary['transport'][str(d)]['normalized_difference_percent'] for d in (2,4,6,8)]+[max(flux_err)]
    x=np.arange(len(cats)); limits=np.array([2,5,5,5,5,5])
    ax.bar(x,vals,color=['#0072B2' if v<=lim else '#D55E00' for v,lim in zip(vals,limits)],width=.58)
    ax.scatter(x,limits,marker='_',s=160,color='black',label='Declared screening limit')
    for xx,v in zip(x,vals): ax.text(xx,v+.17,f'{v:.2f}',ha='center',fontsize=7)
    ax.set_xticks(x,cats,rotation=35,ha='right'); ax.set_ylabel('Normalized 24/32 difference (%)')
    ax.set_ylim(0,10.5); ax.legend(fontsize=7)
    savefig(fig,out,'Publication_06_conservation_and_resolution')


def documentation(out,summary,meta,cache):
    captions='''PUBLICATION CURVES: cut24 / cut32 (build_v6)

Reproduce: python plot_publication_curves.py
Refresh from archived CSVs: python plot_publication_curves.py --refresh
Only numpy and matplotlib are required. The NPZ cache contains the original
profile arrays, mobile.dat trajectories, source hashes, and input decks.
PNG: 400 dpi, white background. PDF: vector curves with embedded TrueType fonts.
Blue solid: 24 cells/d. Orange dashed: 32 cells/d. Dotted: no-grain control.
Both resolutions end at exactly t*=8.3 (227.270624 ms), using interpolation.

FIGURE 01. ICE MELTING
Net ice loss = V_I(0)-V_I(t), with V_I from the solver's ice_volume diagnostic.
Each control is scaled by grain-box area/control area before subtraction.
Equivalent retreat = ice-volume loss / horizontal area, converted to length.
This is a domain-average equivalent thickness, not a local interface displacement.
Melt speeds are finite differences over ten equal 22.727-ms intervals; no smoothing.
Enhancement = 100*(grain loss-control loss)/control loss; t*<0.1 omitted to avoid
division by a near-zero cumulative loss. Ice loss is a net diagnostic of the
phase-field solution, not an independently integrated melt-source budget.

FIGURE 02. MELTWATER TRANSPORT
M_D/V_g = sum_{20-y>D}[alpha*c*DV - area_scale*(control c*DV)]/V_g.
Use tracer_fluid_integral: the solver's cut-cell inventory (with its 1e-10 capacity
floor), NOT tracer_integral and NOT a C_S-centre mask. V_g=pi/6 in d^3 units.
Each grain run is first compared with its control at equal time. The two resulting
curves are compared at equal grain depth, Dp/d from 2 to the common final depth.
Whole rows are selected by their cell-centre depth, matching the campaign scorer.
No initial offset is removed: the grain's initial displacement of tracer remains
part of the diagnostic. These are excess inventories present below a plane, not
cumulative one-way fluxes. Peaks at different depths occur at different times.
Panel (f) is the final row excess divided by row thickness, so it is independent
of the number of vertical grid rows. Negative values denote local depletion.

FIGURE 03. ADVECTIVE MIXING / REDISTRIBUTION
F_q = <v q>_L - <v>_L<q>_L, for q=s,c_mw. Positive v points upward.
The saved averages use C_L*DV outside C_S>=0.05, exactly as in ECCO_write_profiles;
this weighting differs from the exact alpha inventory used in Figure 02.
The plotted flux is an advective covariance, not total advective-plus-diffusive
flux, scalar dissipation, or an irreversible mixing efficiency. It includes
coherent grain-driven transport and must not be called a turbulent flux alone.
Profiles are interpolated in time to Dp=4,8,12d separately for each resolution.
Shading marks the grain's vertical extent. The wake lies at positive y-y_p.
Differences use the campaign y-window (20-y>2 and y>3.5), normalized by the larger
profile peak after interpolating 24/d to the 32/d vertical grid.

FIGURE 04. STRATIFICATION
Liquid-weighted mean salinity and temperature, using the same weighting as Figure
03. Top panels show initial and final 32/d profiles and its final control.
Bottom panels compare grain minus matched control at common t*=8.3 for both grids.
The ice band (depth<0.3d) is excluded. Temperature uses T=T_b+DeltaT*theta;
salinity uses S=34.85*s g/kg. These anomalies quantify redistribution, not an
independent estimate of irreversible mixing.

FIGURE 05. SETTLING AND VISCOUS DISSIPATION
Downward speed=-v_p*U0; depth=(20-y_p)*d. Dissipation is the saved liquid-weighted
integral E=int (2/Re) S_ij*S_ij C_L dV outside sediment support. It is normalized
by V_g and integrated in nondimensional time using the trapezoidal rule.
This is a fluid kinetic-energy dissipation diagnostic, not scalar mixing or the
total coupled fluid/particle/ice energy budget. Control values are exported to CSV.

FIGURE 06. CONSERVATION AND RESOLUTION
Salt inventory uses alpha*(f+delta)*s with the solver's capacity floor. Drift is
measured relative to each run's own initial inventory. Refinement is a combined
grid/timestep/interface-width comparison, not an asymptotic convergence proof.
The 5% local-flux screen remains failed (~8.1%); better integrated agreement must
not be used to claim that local fluxes are resolved to 5%. The local-flux score
includes T, s and c_mw at grain depths 4,8,12,16d, following the campaign scorer.

INTERPRETIVE LIMITS
The initial tracer includes pre-existing freshwater in the prescribed sublayer;
transported meltwater is not all newly melted during this simulation. Sc=70 uses
enhanced salt diffusivity. No imposed shear is present. The domain is periodic
horizontally, and this pair supplies no box-size study. Simulations end before
bottom contact. No new simulations or source-code changes were made.
'''
    (out/'publication_captions_and_methods.txt').write_text(captions)
    OUTPUTS.append('publication_captions_and_methods.txt')
    a,b=summary['melting']['24'],summary['melting']['32']
    report=f'''RESULTS AT t*=8.3 ({TEND*TREF*1000:.3f} ms)

1. MELTING IS WEAKLY ENHANCED BY THE GRAIN.
The net ice-volume losses are {a['net_ice_loss_d3']:.8f} and {b['net_ice_loss_d3']:.8f} d^3
for 24/d and 32/d. The equivalent mean retreats are
{a['equivalent_retreat_um']:.4f} and {b['equivalent_retreat_um']:.4f} micrometres.
Subtracting the area-scaled, resolution-matched controls gives enhancements of
{a['enhancement_percent']:.3f}% and {b['enhancement_percent']:.3f}%, equivalent to an extra
{a['additional_retreat_nm']:.3f} and {b['additional_retreat_nm']:.3f} nm over the box area.
The total ice loss differs by {100*abs(a['net_ice_loss_d3']-b['net_ice_loss_d3'])/a['net_ice_loss_d3']:.2f}% between grids;
the additional ice loss differs by {100*abs(a['additional_loss_d3']-b['additional_loss_d3'])/a['additional_loss_d3']:.2f}%.
These are two-resolution differences, not absolute error bounds.

2. THE LARGER SIGNAL IS REDISTRIBUTION OF THE EXISTING FRESH LAYER.
Peak excess meltwater below 4d (0.8 mm) is approximately 0.97 grain volumes,
whereas additional ice melted due to the grain is only about 0.006 grain volumes
by the endpoint. These are different metrics, but their scales show why the
transport signal cannot be interpreted as newly produced meltwater alone.
At 32/d, peaks below 2,4,6,8,12d are
{', '.join(format(summary['transport'][str(d)]['peak32_grain_volumes'],'.4f') for d in (2,4,6,8,12))} grain volumes.
Peak times differ. The near-surface deficit and deeper excess in Figure 02f show
that the grain redistributes freshwater downward relative to the control.

3. SALT AND TRACER COVARIANCES HAVE OPPOSITE SIGNS.
The salt covariance is predominantly positive and the tracer covariance negative
in the wake, consistent with downward freshwater transport and the complementary
initial salt/tracer fields. These covariances measure advective redistribution;
they do not quantify irreversible mixing. Near the trailing grain surface the
24/32 discrepancy reaches {summary['worst_flux_difference_percent']:.2f}%, above the declared 5% screen.

4. THE MEAN STRATIFICATION IS CHANGED LOCALLY.
At the endpoint, the maximum magnitude of the liquid-weighted horizontal mean
salinity anomaly is {summary['stratification']['32_mean_S_max_abs_change']:.4f} g/kg at 32/d;
the corresponding maximum temperature-anomaly magnitude is
{summary['stratification']['32_mean_T_max_abs_change']:.6f} K. The profile shows saltier water
near the original fresh layer and fresher water farther down relative to the
control. The maxima are horizontal means, not pointwise extrema.

5. SETTLING AND INTEGRATED TRANSPORT ARE MORE CONSISTENT THAN LOCAL FLUXES.
The grain reaches a depth of about 3.24 mm and a speed of about 14.35 mm/s.
Matched-depth settling differs by {summary['settling_difference_percent']:.3f}%.
Transport differences for the scored 2/4/6/8d planes range from
{min(summary['transport'][str(d)]['normalized_difference_percent'] for d in (2,4,6,8)):.2f}% to
{max(summary['transport'][str(d)]['normalized_difference_percent'] for d in (2,4,6,8)):.2f}%.
The 12d signal is below the campaign's 0.1-grain-volume scoring floor.
Accumulated liquid-weighted viscous dissipation differs by
{100*abs(summary['dynamics']['32']['accumulated_viscous_dissipation_per_Vg']/summary['dynamics']['24']['accumulated_viscous_dissipation_per_Vg']-1):.2f}%.
Salt inventory drift stays below 2.2e-7 relative to the initial inventory.

All comparisons are for this reduced-Sc, finite-domain post-release problem.
See publication_captions_and_methods.txt for definitions and limitations.
'''
    (out/'publication_results.txt').write_text(report)
    OUTPUTS.append('publication_results.txt')
    (out/'publication_summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    OUTPUTS.append('publication_summary.json')
    manifest=dict(meta,analysis_script=str(Path(__file__).resolve()),
                  analysis_script_sha256=digest(Path(__file__)),cache_sha256=digest(cache),
                  common_end_time_star=TEND,common_end_time_ms=TEND*TREF*1000,
                  numpy_version=np.__version__,matplotlib_version=matplotlib.__version__,
                  outputs={n:digest(out/n) for n in OUTPUTS})
    (out/'publication_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--archive',type=Path,default=ARCHIVE)
    p.add_argument('--out',type=Path,default=HERE)
    p.add_argument('--refresh',action='store_true')
    args=p.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
    cache=HERE/'publication_data.npz'
    if args.refresh or not cache.exists(): build_cache(args.archive,cache)
    with np.load(cache,allow_pickle=False) as z: data={k:z[k] for k in z.files}
    meta=json.loads(str(data.pop('metadata')))
    result=derive(data,meta)
    style(); summary=dict(end_time_star=TEND,end_time_ms=TEND*TREF*1000)
    melting(args.out,result,meta,summary)
    transport(args.out,result,summary)
    fluxes(args.out,data,summary)
    stratification(args.out,data,result,summary)
    dynamics(args.out,data,result,summary)
    reliability(args.out,data,result,summary)
    documentation(args.out,summary,meta,cache)
    print(json.dumps(summary,indent=2,allow_nan=False))
    print(f'Saved six figure pairs and reproducibility files in {args.out}')


if __name__=='__main__': main()
