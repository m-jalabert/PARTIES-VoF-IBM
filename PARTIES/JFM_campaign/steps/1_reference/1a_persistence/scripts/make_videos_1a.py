#!/usr/bin/env python3
"""1a videos of R1 (t* = 0 -> 30, all 121 outputs): one 2D, one 3D. House style of the
accepted P1b cut-pair videos (dark, 16:9). No simulation is run.

    python make_videos_1a.py 2d [--procs 6]
    PYTHONPATH=<pyvista deps> VTK_DEFAULT_OPENGL_WINDOW=vtkEGLRenderWindow python make_videos_1a.py 3d [--procs 4]

2D: central z-slice of the meltwater tracer and of the salinity anomaly over the control's
mean profile (reduced midplanes.h5), the ice-loss footprint map (D3, reduced ice_thickness.h5)
and the excess-loss / enhancement curves (figdata/fig06_excess_ice_R1.npz).
3D: full box from the raw Data_N.h5 (every second cell): meltwater-tracer surfaces, the ice base
coloured by the extra ice loss of the footprint, the grain.
Frames go to scratch (work/video_frames_*); the MP4s to ../video/.
"""
import argparse
import json
import os
import subprocess
import sys
import time
from multiprocessing import get_context
from pathlib import Path

os.environ.setdefault('MPLBACKEND', 'Agg')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import h5py  # noqa: E402
import numpy as np  # noqa: E402

from _setup import CASE, STEP  # noqa: E402

BG, FG, MUTED, GRID = '#0b1622', '#edf3fa', '#a7b6c6', '#33475c'
ACCENT = '#3987e5'
WORK = Path('/anvil/scratch/x-mjalabert/JFM_campaign/steps/1_reference/1a_persistence/work')
OUT = STEP / 'video'
FPS = 10
HOLD = 10                      # extra frames holding the last state
MW_LIM = (0., 40.)             # meltwater tracer, %
DS_LIM = 2.0                   # salinity anomaly, g/kg (symmetric)
FP_LIM = (-60., 6.)            # extra ice loss / control thinning, %
CTX = None


def context():
    from jfm_lib import Pair
    from jfm_lib import d3_footprint as d3
    from jfm_lib.pairing import interp
    p = Pair(CASE, t_end=30.0)
    F = d3.footprint(p)
    C = p.ctrl.profiles()
    mid = h5py.File(Path(p.run.row['paths']['reduced']) / 'midplanes.h5', 'r')
    t = mid['time'][:]
    thin = -d3.control_dh(p, F['t'], F['t0'])
    fd = np.load(STEP / 'figdata' / 'fig06_excess_ice_R1.npz')
    sc = p.run.scales
    return dict(t=t, out=mid['output'][:], gx=mid['grain_x'][:], xc=mid['grid/xc'][:], yc=mid['grid/yc'][:],
                zc=mid['grid/zc'][:], ctrlS=interp(C['t'], C['mean_S'], t) * sc['S_ref_g_kg'],
                fp=F['loss'] / np.maximum(thin, 1e-12)[:, None, None] * 100, fp_t=F['t'], fp_ok=thin > 0,
                fx=F['xc'], fz=F['zc'], ex_t=fd['t'], ex=fd['excess_gv'] * 1e3, enh_t=fd['t_enh'], enh=fd['enh_pct'],
                gt=fd['grain_t'], gdepth=fd['grain_depth'], t_ms=sc['t_s'] * 1e3, d_mm=sc['d_m'] * 1e3,
                mid=str(Path(p.run.row['paths']['reduced']) / 'midplanes.h5'), raw=str(p.run.row['paths']['scratch']),
                y_int=20.0)


def style():
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11, 'figure.facecolor': BG, 'axes.facecolor': BG,
                         'text.color': FG, 'axes.labelcolor': MUTED, 'xtick.color': MUTED, 'ytick.color': MUTED,
                         'axes.edgecolor': GRID, 'axes.spines.top': False, 'axes.spines.right': False,
                         'legend.frameon': False})


def init(ctx):
    global CTX
    CTX = ctx
    style()


def header(fig, i, kind):
    c = CTX
    t = c['t'][i]
    gd = float(np.interp(t, c['gt'], c['gdepth']))
    fig.text(.045, .963, f'JFM CAMPAIGN  /  SUB-STEP 1a  /  R1 ({kind})', fontsize=11, color=MUTED, weight='bold')
    fig.text(.045, .924, 'Does the melt enhancement persist after the grain lands?', fontsize=22, weight='bold')
    state = 'settling' if t < 10.97 else 'at rest on the bottom'
    fig.text(.955, .962, f't* = {t:5.2f}   |   t = {t * c["t_ms"]:6.1f} ms', ha='right', fontsize=13, color=FG)
    fig.text(.955, .893, f'grain centre {gd:5.2f} d below the ice  ({state})   |   output {i + 1:03d} / {len(c["t"])}',
             ha='right', fontsize=11, color=MUTED)


def curves(fig, rect_a, rect_b, i):
    c = CTX
    t = c['t'][i]
    for rect, x, y, lab, ylim in ((rect_a, c['ex_t'], c['ex'], r'Excess ice loss  $10^3\,\Delta V_I/V_g$', (0, 25)),
                                  (rect_b, c['enh_t'], c['enh'], 'Enhancement over the control  [%]', (0, 2.2))):
        ax = fig.add_axes(rect)
        k = x <= t + 1e-9
        ax.plot(x, y, color=ACCENT, lw=1, alpha=.18)
        ax.plot(x[k], y[k], color=ACCENT, lw=1.8)
        if k.any():
            ax.plot(x[k][-1], y[k][-1], 'o', color=FG, ms=4)
        ax.axvline(10.97, color=MUTED, lw=.6, ls=':')
        ax.text(11.3, ylim[1] * .08, 'landing', color=MUTED, fontsize=8)
        ax.set(xlim=(0, 30), ylim=ylim)
        ax.set_title(lab, loc='left', fontsize=11, pad=5)
        ax.set_xlabel('t*', fontsize=9, labelpad=1)
        ax.tick_params(labelsize=8)
        ax.grid(color=GRID, lw=.4, alpha=.7)


def footprint_ax(fig, rect, cax_rect, i):
    from matplotlib.colors import TwoSlopeNorm
    c = CTX
    ax = fig.add_axes(rect)
    k = int(np.argmin(abs(c['fp_t'] - c['t'][i])))
    norm = TwoSlopeNorm(0, *FP_LIM)
    if c['t'][i] >= 0.5 and c['fp_ok'][k]:
        im = ax.pcolormesh(c['fx'], c['fz'], np.clip(c['fp'][k], *FP_LIM), cmap='RdBu_r', norm=norm,
                           shading='nearest', rasterized=True)
    else:
        im = ax.pcolormesh(c['fx'], c['fz'], np.zeros_like(c['fp'][0]), cmap='RdBu_r', norm=norm, shading='nearest')
        ax.text(4, 4, 'forming', ha='center', va='center', color=MUTED)
    gx = c['gx'][i]
    ax.plot(gx[0], gx[2], '+', color=FG, ms=8, mew=1)
    ax.set(xlim=(0, 8), ylim=(0, 8), aspect='equal', xticks=(0, 4, 8), yticks=(0, 4, 8), xlabel='x / d', ylabel='z / d')
    ax.set_title('Ice base seen from below: extra ice loss', loc='left', fontsize=11, pad=5)
    ax.tick_params(labelsize=8)
    cax = fig.add_axes(cax_rect)
    cb = fig.colorbar(im, cax=cax)
    cb.set_ticks([-60, -40, -20, 0, 3, 6])
    cb.ax.tick_params(labelsize=8)
    cb.ax.set_title('% of control\nthinning', fontsize=8, pad=6)


def radial_ax(fig, rect, i):
    c = CTX
    ax = fig.add_axes(rect)
    k = int(np.argmin(abs(c['fp_t'] - c['t'][i])))
    if 'rad' not in c:
        X0 = c['gx'][0]
        dx = np.abs(c['fx'] - X0[0]); dz = np.abs(c['fz'] - X0[2])
        dx, dz = np.minimum(dx, 8 - dx), np.minimum(dz, 8 - dz)
        r = np.hypot(dz[:, None], dx[None, :]).ravel()
        h = c['fx'][1] - c['fx'][0]
        edges = np.arange(0, 4 + h, h)
        b = np.digitize(r, edges) - 1
        c['rad'] = (.5 * (edges[1:] + edges[:-1]), b, len(edges) - 1)
    rr, b, nb = c['rad']
    if c['t'][i] >= 0.5 and c['fp_ok'][k]:
        L = c['fp'][k].ravel()
        prof = np.array([L[b == j].mean() for j in range(nb)])
        ax.plot(rr, prof, color=ACCENT, lw=1.8)
    ax.axhline(0, color=MUTED, lw=.5)
    ax.set(xlim=(0, 4), ylim=FP_LIM)
    ax.set_title('Azimuthal mean: suppressed core, weak outer ring', loc='left', fontsize=10, pad=4)
    ax.set_xlabel('distance from the release point / d', fontsize=9, labelpad=1)
    ax.set_ylabel('%', fontsize=9)
    ax.tick_params(labelsize=8)
    ax.grid(color=GRID, lw=.4, alpha=.7)


def slice_fields(i):
    with h5py.File(CTX['mid'], 'r') as f:
        g = {k: f['zplane/' + k][i].astype(np.float32) for k in ('c', 'S', 'C_S', 'C_L')}   # [y, x]
    ice = np.where(g['C_S'] < .05, np.clip(1 - g['C_L'] - g['C_S'], 0, 1), 0)
    valid = (g['C_S'] < .05) & (ice < .5)
    S = g['S'] * 34.85
    return dict(mw=np.where(valid, g['c'] * 100, np.nan), dS=np.where(valid, S - CTX['ctrlS'][i][:, None], np.nan),
                ice=ice)


def slice_ax(fig, rect, cax_rect, i, a, ice, cmap, lim, title, clabel):
    from matplotlib.patches import Circle
    c = CTX
    depth = c['y_int'] - c['yc']
    ax = fig.add_axes(rect)
    im = ax.pcolormesh(depth, c['xc'], a.T, cmap=cmap, vmin=lim[0], vmax=lim[1], shading='nearest', rasterized=True)
    ax.contourf(depth, c['xc'], ice.T, levels=[.5, 1.00001], colors=['#49657b'])
    ax.contour(depth, c['xc'], ice.T, levels=[.5], colors=['#c4e0f2'], linewidths=.7)
    gx = c['gx'][i]
    ax.add_patch(Circle((c['y_int'] - gx[1], gx[0]), .5, fc='#fff8ea', ec='#112238', lw=1.1, zorder=10))
    ax.text(-1, 4, 'ICE', color='#d6e4ed', rotation=90, ha='center', va='center', fontsize=10)
    ax.set(xlim=(-2, 20), ylim=(0, 8), aspect='equal', xticks=(0, 4, 8, 12, 16, 20), yticks=(0, 4, 8),
           ylabel='x / d')
    ax.set_title(title, loc='left', fontsize=11, pad=5)
    ax.tick_params(labelsize=8)
    cax = fig.add_axes(cax_rect)
    cb = fig.colorbar(im, cax=cax)
    cb.ax.tick_params(labelsize=8)
    cb.ax.set_title(clabel, fontsize=8, pad=6)
    return ax


def frame2d(i):
    import matplotlib.pyplot as plt
    path = WORK / 'video_frames_2d' / f'f{i:04d}.png'
    fig = plt.figure(figsize=(16, 9), dpi=120)
    header(fig, i, '2D')
    s = slice_fields(i)
    slice_ax(fig, [.045, .56, .52, .27], [.575, .60, .007, .19], i, s['mw'], s['ice'], 'plasma', MW_LIM,
             'Meltwater tracer, central slice through the grain', 'tracer [%]')
    ax = slice_ax(fig, [.045, .215, .52, .27], [.575, .255, .007, .19], i, s['dS'], s['ice'], 'BrBG',
                  (-DS_LIM, DS_LIM), 'Salinity minus the control mean profile (fresher = brown)', 'ΔS [g/kg]')
    ax.set_xlabel('Depth below the initial ice base / d', fontsize=9)
    footprint_ax(fig, [.655, .46, .26, .37], [.925, .50, .007, .28], i)
    radial_ax(fig, [.68, .235, .25, .14], i)
    curves(fig, [.065, .075, .38, .075], [.56, .075, .38, .075], i)
    fig.text(.955, .008, f'Box 8d × 22d × 8d (d = {CTX["d_mm"]:.1f} mm), periodic in x and z  |  24 cells/d  |  '
             'fixed colour scales  |  control = melting strip without a grain', ha='right', fontsize=8, color=MUTED)
    fig.savefig(path, facecolor=BG)
    plt.close(fig)
    return i


# --------------------------------------------------------------------------------------- 3D
PLOTTER = None


def scene3d(i):
    import pyvista as pv
    from matplotlib import colormaps
    from matplotlib.colors import Normalize, TwoSlopeNorm
    global PLOTTER
    c = CTX
    if PLOTTER is None:
        PLOTTER = pv.Plotter(off_screen=True, window_size=(1700, 820))
        PLOTTER.set_background(BG)
        PLOTTER.enable_anti_aliasing('ssaa')
    p = PLOTTER
    p.clear()
    n = int(c['out'][i])
    with h5py.File(Path(c['raw']) / f'Data_{n}.h5', 'r') as f:
        fld = {k: f[nm][:-1, :-1, :-1][::2, ::2, ::2].astype(np.float32)
               for k, nm in (('c', 'Conc/2'), ('cs', 'VOF/C_S'), ('cl', 'VOF/C_L'))}   # [z, y, x]
    z, y, x = c['zc'][::2], c['yc'][::2], c['xc'][::2]
    ice = np.where(fld['cs'] < .05, np.clip(1 - fld['cl'] - fld['cs'], 0, 1), 0)
    valid = ((fld['cs'] < .05) & (ice < .5)).astype(np.float32)
    grid = pv.RectilinearGrid(c['y_int'] - y[::-1], x, z)        # VTK axes: depth, x, z
    put = lambda a: a.transpose(1, 2, 0)[::-1].ravel(order='F')    # noqa: E731
    grid.point_data['mw'] = put(fld['c'] * 100)
    grid.point_data['valid'] = put(valid)
    grid.point_data['ice'] = put(ice.astype(np.float32))
    gx = c['gx'][i]
    centre = np.array([c['y_int'] - gx[1], gx[0], gx[2]])

    def outside(mesh):
        if mesh.n_points:
            mesh.point_data['clear'] = np.linalg.norm(mesh.points - centre, axis=1) - .515
            mesh = mesh.clip_scalar(scalars='clear', value=0, invert=False)
        return mesh

    cmap, norm = colormaps['plasma'], Normalize(*MW_LIM)
    for lev, op in ((2., .25), (6., .40), (15., .60)):
        s = grid.contour([lev], scalars='mw')
        if s.n_points:
            s = outside(s.threshold(.5, scalars='valid').extract_surface(algorithm='dataset_surface'))
            if s.n_points:
                p.add_mesh(s, color=cmap(norm(lev))[:3], opacity=op, smooth_shading=True, ambient=.55, diffuse=.45)
    # ice base coloured by the footprint (extra loss / control thinning)
    base = grid.contour([.5], scalars='ice')
    k = int(np.argmin(abs(c['fp_t'] - c['t'][i])))
    if base.n_points:
        if c['t'][i] >= .5 and c['fp_ok'][k]:
            from scipy.interpolate import RegularGridInterpolator
            fi = RegularGridInterpolator((c['fz'], c['fx']), c['fp'][k], bounds_error=False, fill_value=None)
            base.point_data['fp'] = np.clip(fi(np.c_[base.points[:, 2], base.points[:, 1]]), *FP_LIM)
            p.add_mesh(base, scalars='fp', cmap='RdBu_r', clim=FP_LIM, opacity=.95, show_scalar_bar=False,
                       ambient=.5, diffuse=.5)
        else:
            p.add_mesh(base, color='#9ec4de', opacity=.6)
    p.add_mesh(pv.Box(bounds=(-2, 0, 0, 8, 0, 8)), color='#587b94', opacity=.10)
    p.add_mesh(pv.Box(bounds=(-2, 20, 0, 8, 0, 8)), style='wireframe', color='#718599', opacity=.65, line_width=1)
    p.add_mesh(pv.Sphere(radius=.5, center=centre, theta_resolution=48, phi_resolution=32),
               color='#fff8ea', ambient=.5, diffuse=.5)
    ticks = (-2, 0, 4, 8, 12, 16, 20)
    p.add_point_labels(np.array([(d, -.35, -.45) for d in ticks]), [str(d) for d in ticks], font_size=14,
                       text_color=MUTED, show_points=False, shape_opacity=0, always_visible=True)
    p.camera_position = [(27, -26, 24), (9, 4, 4), (0, 20, 30)]
    p.enable_parallel_projection()
    p.camera.parallel_scale = 6.6
    del TwoSlopeNorm
    return p.screenshot(return_img=True)


def frame3d(i):
    import matplotlib.pyplot as plt
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize, TwoSlopeNorm
    path = WORK / 'video_frames_3d' / f'f{i:04d}.png'
    img = scene3d(i)
    fig = plt.figure(figsize=(16, 9), dpi=120)
    header(fig, i, '3D')
    ax = fig.add_axes([.02, .2, .89, .68])
    ax.imshow(img)
    ax.set_axis_off()
    for rect, cm, nrm, lab, ticks in (([.93, .58, .008, .24], 'plasma', Normalize(*MW_LIM), 'meltwater\ntracer [%]',
                                       [0, 2, 6, 15, 40]),
                                      ([.93, .25, .008, .24], 'RdBu_r', TwoSlopeNorm(0, *FP_LIM),
                                       'ice base: extra\nloss [% control]', [-60, -30, 0, 6])):
        cax = fig.add_axes(rect)
        cb = fig.colorbar(ScalarMappable(nrm, cm), cax=cax)
        cb.set_ticks(ticks)
        cb.ax.tick_params(labelsize=8)
        cb.ax.set_title(lab, fontsize=8, pad=6)
    fig.text(.045, .205, 'Surfaces: 2, 6 and 15 % meltwater tracer  |  ice base coloured by the extra ice loss over the '
             'control (blue: less melting)  |  white sphere: grain  |  depth axis in d', fontsize=9, color=MUTED)
    curves(fig, [.065, .075, .38, .075], [.56, .075, .38, .075], i)
    fig.savefig(path, facecolor=BG)
    plt.close(fig)
    return i


def encode(kind, n):
    import imageio_ffmpeg
    frames = WORK / f'video_frames_{kind}'
    last = frames / f'f{n - 1:04d}.png'
    for h in range(HOLD):
        dst = frames / f'f{n + h:04d}.png'
        if not dst.exists():
            dst.symlink_to(last.name)
    out = OUT / f'1a_R1_persistence_{kind.upper()}.mp4'
    cmd = [imageio_ffmpeg.get_ffmpeg_exe(), '-y', '-loglevel', 'error', '-framerate', str(FPS), '-i', str(frames / 'f%04d.png'),
           '-c:v', 'libx264', '-pix_fmt', 'yuv420p', '-crf', '20', '-preset', 'slow', '-movflags', '+faststart',
           '-vf', 'scale=1920:1080:flags=lanczos', str(out)]
    subprocess.run(cmd, check=True)
    return out


def main():
    a = argparse.ArgumentParser()
    a.add_argument('kind', choices=('2d', '3d'))
    a.add_argument('--procs', type=int, default=4)
    a.add_argument('--frames', help='comma list (tests)')
    args = a.parse_args()
    ctx = context()
    n = len(ctx['t'])
    (WORK / f'video_frames_{args.kind}').mkdir(parents=True, exist_ok=True)
    OUT.mkdir(exist_ok=True)
    todo = [int(x) for x in args.frames.split(',')] if args.frames else list(range(n))
    fn = frame2d if args.kind == '2d' else frame3d
    t0 = time.time()
    with get_context('fork').Pool(args.procs, initializer=init, initargs=(ctx,)) as pool:
        for k, i in enumerate(pool.imap_unordered(fn, todo), 1):
            if k % 20 == 0 or k == len(todo):
                print(f'{args.kind}: {k}/{len(todo)} frames, {time.time() - t0:.0f} s', flush=True)
    if not args.frames:
        out = encode(args.kind, n)
        rep = dict(video=str(out.relative_to(STEP)), bytes=out.stat().st_size, frames=n, hold=HOLD, fps=FPS,
                   seconds=time.time() - t0, case=CASE, sources=dict(midplanes=ctx['mid'], raw=ctx['raw']),
                   scales=dict(meltwater_pct=MW_LIM, dS_g_kg=DS_LIM, footprint_pct=FP_LIM))
        (OUT / f'{out.stem}.json').write_text(json.dumps(rep, indent=1))
        print(json.dumps(rep, indent=1))


if __name__ == '__main__':
    main()
