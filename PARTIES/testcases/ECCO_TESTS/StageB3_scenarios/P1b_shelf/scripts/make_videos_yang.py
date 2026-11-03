#!/usr/bin/env python3
"""Supervisor videos from repaired-Yang P1b, jobs 21021157 / 21061279.

python make_videos_yang.py 2d --out SCRATCH_DIR --procs 4
python make_videos_yang.py closeup --out SCRATCH_DIR --procs 4
python make_videos_yang.py 3d --out SCRATCH_DIR --procs 4

Reads actual saved fields and the matched strip24_yang control. Frame durations
follow saved physical timestamps (including the early restart checkpoint).
No interpolation of simulation fields; control profiles and grain state alone
are interpolated in time. All rendering is read-only with respect to the runs.
Requires numpy, h5py, matplotlib, scikit-image and imageio-ffmpeg.
"""
import argparse
import hashlib
import json
import subprocess
from multiprocessing import Pool
from pathlib import Path

import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.patches import Circle

ROOT = Path('/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf')
DEFAULT_RUN = ROOT / 'run_p1b_yang_21021157'
DEFAULT_CONTROL = ROOT / 'run_strip24_yang_21019101'
SURF, INK, MUTED = '#fcfcfb', '#182330', '#556372'
BLUE, RED, GREEN, GRAIN = '#2369b5', '#ca433e', '#16856b', '#343c43'
ICE = '#c5dded'
SEQ = LinearSegmentedColormap.from_list('meltwater', [SURF, '#d6e8f5', '#8cb9df', BLUE, '#10375d'])
DIV = LinearSegmentedColormap.from_list('excess', ['#164579', '#7cb3dd', '#e5eff7', SURF, '#f5c0a9', '#de6654', '#9d282a'])
CTX = None
NAMES = {'2d': 'P1b_Yang_24_2D_midplane.mp4', 'closeup': 'P1b_Yang_24_2D_grain_closeup.mp4',
         '3d': 'P1b_Yang_24_3D_meltwater.mp4'}


def deck(path):
    result = {}
    for line in path.read_text().splitlines():
        line = line.split('#')[0].split('//')[0].strip()
        if '=' in line:
            key, val = line.split('=', 1)
            result[key.strip()] = [float(v) for v in val.strip().strip('{}').split(',')]
    return result


def profiles(run):
    a = np.genfromtxt(run / 'ecco_profiles.csv', delimiter=',', names=True)
    y = np.unique(a['y']); blocks, times = [], []
    for t in np.unique(a['time']):
        b = a[a['time'] == t][-len(y):]
        if len(b) != len(y) or len(np.unique(b['y'])) != len(y):
            raise ValueError(f'Incomplete profile at {t}: {run}')
        times.append(t); blocks.append(b[np.argsort(b['y'])])
    return np.array(times), y, {key: np.array([b[key] for b in blocks]) for key in a.dtype.names}


def load_context(run, control):
    d, dc = deck(run / 'parties.inp'), deck(control / 'parties.inp')
    assert d['yang_salt_transport'] == [1] and dc['yang_salt_transport'] == [1]
    assert d['NXM'] == [192] and d['NYM'] == [528] and d['NZM'] == [192]
    case = json.loads((run / 'case.json').read_text())
    tref, uref = case['scaling']['t_ref_s'], case['scaling']['U_ref_m_s'] * 1000
    ct, cy, cp = profiles(control); pt, py, pp = profiles(run)
    assert np.allclose(cy, py)
    area = (d['xmax'][0] - d['xmin'][0]) * (d['zmax'][0] - d['zmin'][0])
    ca = (dc['xmax'][0] - dc['xmin'][0]) * (dc['zmax'][0] - dc['zmin'][0])
    dy = (dc['ymax'][0] - dc['ymin'][0]) / dc['NYM'][0]
    ctrl_tracer = cp['tracer_integral'] / (ca * dy)  # stored volume-averaged tracer, not liquid mean
    melt = (pp['ice_volume'][0].sum() - pp['ice_volume'].sum(1)) / (np.pi / 6)
    cmelt = (cp['ice_volume'][0].sum() - cp['ice_volume'].sum(1)) * area / ca / (np.pi / 6)
    fs = sorted(run.glob('Data_*.h5'), key=lambda p: int(p.stem.split('_')[-1]))
    frames = []
    for path in fs:
        with h5py.File(path) as f:
            t = float(f['time'][0])
        if ct[0] - 1e-10 <= t <= min(ct[-1], pt[-1]) + 1e-10:
            frames.append((str(path), t))
    assert frames and frames[0][1] == 0 and np.all(np.diff([t for _, t in frames]) > 0)
    return dict(run=str(run), control=str(control), ct=ct, cp=ctrl_tracer, pt=pt, melt=melt,
                cmelt=cmelt, m=np.loadtxt(run / 'mobile.dat', delimiter=','), frames=frames,
                tref=tref, uref=uref, yint=20., dx=1 / 24, vg=np.pi / 6, end=frames[-1][1],
                control_area_scale=area / ca)


def initialize(context):
    global CTX
    CTX = context
    plt.rcParams.update({'figure.facecolor': SURF, 'axes.facecolor': SURF, 'savefig.facecolor': SURF,
                         'font.family': 'DejaVu Sans', 'font.size': 12, 'text.color': INK,
                         'axes.labelcolor': INK, 'axes.edgecolor': MUTED, 'xtick.color': MUTED,
                         'ytick.color': MUTED, 'axes.spines.top': False, 'axes.spines.right': False})


def cmean(t):
    assert CTX['ct'][0] <= t <= CTX['ct'][-1]
    return np.array([np.interp(t, CTX['ct'], CTX['cp'][:, j]) for j in range(CTX['cp'].shape[1])])


def grain(t):
    m = CTX['m']
    return tuple(float(np.interp(t, m[:, 0], m[:, j])) for j in (2, 3, 4, 6))


def header(fig, title, t, slowdown):
    x, y, z, v = grain(t)
    fig.text(.035, .961, title, fontsize=22, weight='bold', ha='left', va='top')
    fig.text(.035, .911, f'Repaired Yang run  |  24 cells per grain diameter  |  '
             f't = {t * CTX["tref"] * 1000:.1f} ms  |  '
             f'depth = {CTX["yint"] - y:.2f} d  |  settling = {-v * CTX["uref"]:.2f} mm/s',
             color=MUTED, fontsize=12, va='top')
    fig.text(.035, .022, f'0.20 mm quartz grain; melting enabled; physical time shown; playback slowed {slowdown:g}×.  '
             'Source: P1b Yang 21021157 + 21061279; matched Yang control 21019101.',
             fontsize=9.5, color=MUTED)


def read_slice(path):
    with h5py.File(path) as f:
        k = 96
        g = lambda name: f[name][k, :-1, :-1]
        v, u = f['v'][k, :, :-1], f['u'][k, :-1, :]
        return dict(tr=g('Conc/2'), cl=g('VOF/C_L'), cs=g('VOF/C_S'),
                    v=.5 * (v[:-1] + v[1:]), u=.5 * (u[:, :-1] + u[:, 1:]),
                    x=f['grid/xc'][...].ravel()[:-1], y=f['grid/yc'][...].ravel()[:-1])


def solids(ax, s, t):
    depth = CTX['yint'] - s['y']
    ice = np.where((np.clip(1 - s['cl'] - s['cs'], 0, 1) > .5) & (s['cs'] < .05), 1, np.nan)
    ax.pcolormesh(s['x'], depth, ice, cmap=ListedColormap([ICE]), shading='auto', rasterized=True)
    x, y, _, _ = grain(t)
    ax.add_patch(Circle((x, CTX['yint'] - y), .5, facecolor=GRAIN, edgecolor='white', lw=.6, zorder=5))
    ax.axhline(20, color=MUTED, lw=1)


def history(ax, t, name):
    if name == 'speed':
        x, y = CTX['m'][:, 0], -CTX['m'][:, 6] * CTX['uref']
        title, label, color = 'Grain settling', 'speed (mm/s)', BLUE
    else:
        x, y = CTX['pt'], CTX['melt']
        title, label, color = 'Net ice melted — whole box', 'grain volumes', GREEN
        sel = CTX['ct'] <= t
        ax.plot(CTX['ct'][sel] * CTX['tref'] * 1000, CTX['cmelt'][sel], ls='--', color=MUTED, lw=1.5, label='no-grain control')
    sel = x <= t
    ax.plot(x * CTX['tref'] * 1000, y, color='#e4e9ed', lw=2)
    ax.plot(x[sel] * CTX['tref'] * 1000, y[sel], color=color, lw=2.5, label='with grain')
    ax.plot(t * CTX['tref'] * 1000, np.interp(t, x, y), 'o', color=color, ms=6)
    ax.set(xlim=(0, CTX['end'] * CTX['tref'] * 1000), xlabel='physical time (ms)', ylabel=label)
    ax.set_title(title, loc='left', fontsize=13)
    ax.set_ylim(0, 16 if name == 'speed' else 1.)
    ax.grid(True, color='#e1e6eb', lw=.6)
    if name == 'melt': ax.legend(fontsize=10, loc='upper left', frameon=False)


def render_2d(job):
    i, path, t, out, slowdown = job
    s = read_slice(path); depth = CTX['yint'] - s['y']
    excess = s['tr'] - cmean(t)[:, None]
    fig = plt.figure(figsize=(16, 9), dpi=120)
    gs = fig.add_gridspec(2, 4, width_ratios=(1, 1, 1, 1.6), left=.045, right=.96,
                          top=.825, bottom=.12, wspace=.5, hspace=.55)
    fields = [(s['tr'], SEQ, 0, .4, 'Meltwater fraction', 'fraction'),
              (excess, DIV, -.25, .25, 'Grain-induced tracer excess', 'run minus control'),
              (s['v'] * CTX['uref'], DIV, -15, 15, 'Vertical water velocity', 'mm/s; negative = downward')]
    for col, (field, cmap, lo, hi, title, label) in enumerate(fields):
        ax = fig.add_subplot(gs[:, col])
        im = ax.pcolormesh(s['x'], depth, np.where(s['cs'] >= .05, np.nan, field), cmap=cmap,
                           vmin=lo, vmax=hi, shading='auto', rasterized=True)
        solids(ax, s, t)
        ax.set(xlim=(0, 8), ylim=(20, -2), xlabel='x / d'); ax.set_aspect('equal')
        ax.set_title(title, fontsize=12, pad=12)
        if col == 0: ax.set_ylabel('depth below initial ice base / d')
        cb = fig.colorbar(im, ax=ax, orientation='horizontal', fraction=.03, pad=.085)
        cb.set_label(label, fontsize=10); cb.ax.tick_params(labelsize=9)
    history(fig.add_subplot(gs[0, 3]), t, 'speed')
    history(fig.add_subplot(gs[1, 3]), t, 'melt')
    header(fig, 'A sand grain carries meltwater beneath shelf ice', t, slowdown)
    fig.text(.045, .065, 'Central vertical slice. Pale blue = ice; charcoal = grain. '
             'Depth 20 d is the box floor. Interface motion is small at this scale.', fontsize=10, color=MUTED)
    fig.savefig(out / f'frame_{i:04d}.png'); plt.close(fig)


def render_closeup(job):
    i, path, t, out, slowdown = job
    s = read_slice(path); gx, gy, _, vg = grain(t); gd = CTX['yint'] - gy
    depth = CTX['yint'] - s['y']; ex = s['tr'] - cmean(t)[:, None]
    lo = np.clip(gd - 4.5, -.6, 13.5); hi = lo + 6.5
    fig = plt.figure(figsize=(16, 9), dpi=120)
    ax = fig.add_axes([.09, .16, .5, .65])
    im = ax.pcolormesh(s['x'], depth, np.where(s['cs'] >= .05, np.nan, ex), cmap=DIV,
                       vmin=-.25, vmax=.25, shading='auto')
    solids(ax, s, t)
    xs = (s['x'] > gx - 2.2) & (s['x'] < gx + 2.2)
    ys = (depth > lo - .15) & (depth < hi + .15)
    u = s['u'][np.ix_(ys, xs)]; w = -(s['v'][np.ix_(ys, xs)] - vg)
    solid = (s['cs'][np.ix_(ys, xs)] >= .05) | ((1 - s['cs'][np.ix_(ys, xs)] - s['cl'][np.ix_(ys, xs)]) > .5)
    u, w = np.where(solid, np.nan, u), np.where(solid, np.nan, w)
    zs = depth[ys]; order = np.argsort(zs)
    ax.streamplot(s['x'][xs], zs[order], u[order], w[order], color='#7a828a', density=1.25,
                  linewidth=.55, arrowsize=.65)
    ax.set(xlim=(gx - 2, gx + 2), ylim=(hi, lo), xlabel='x / d', ylabel='depth below initial ice base / d')
    ax.set_aspect('equal'); ax.set_title('Tracer excess and flow relative to the grain', fontsize=12)
    cb = fig.colorbar(im, ax=ax, orientation='horizontal', fraction=.03, pad=.085)
    cb.set_label('meltwater fraction minus matched no-grain control', fontsize=10)
    history(fig.add_axes([.62, .56, .32, .25]), t, 'speed')
    history(fig.add_axes([.62, .16, .32, .25]), t, 'melt')
    header(fig, 'Following the grain and its meltwater wake', t, slowdown)
    fig.text(.045, .067, 'Red = excess meltwater tracer; blue = deficit. '
             'Streamlines show the instantaneous in-plane flow in the grain frame.', fontsize=10, color=MUTED)
    fig.savefig(out / f'frame_{i:04d}.png'); plt.close(fig)


def surface(ax, field, level, rgb, alpha, spacing, offset):
    from skimage.measure import marching_cubes
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    if not (field.min() < level < field.max()): return
    verts, faces, normals, _ = marching_cubes(field, level, spacing=spacing, allow_degenerate=False)
    verts += np.array(offset)
    xyz, norm = verts[:, [2, 0, 1]], normals[:, [2, 0, 1]]
    light = np.array([.3, -.5, .8]); light /= np.linalg.norm(light)
    normal = norm[faces].mean(1); normal /= np.linalg.norm(normal, axis=1, keepdims=True) + 1e-12
    shade = .5 + .5 * abs(normal @ light)
    colors = np.c_[np.clip(shade[:, None] * np.array(rgb), 0, 1), np.full(len(faces), alpha)]
    ax.add_collection3d(Poly3DCollection(xyz[faces], facecolors=colors, edgecolors='none', zsort='average'))


def render_3d(job):
    i, path, t, out, slowdown = job
    step = 2
    with h5py.File(path) as f:
        shape = np.array(f['Conc/2'].shape) - 1
        sl = tuple(slice(0, int(n), step) for n in shape)
        tr, cl, cs = (f[name][sl] for name in ('Conc/2', 'VOF/C_L', 'VOF/C_S'))
        axes = [f['grid/' + q][...].ravel()[:-1] for q in ('zc', 'yc', 'xc')]
    ex = tr - cmean(t)[None, ::step, None]
    ice = np.where(cs < .05, np.clip(1 - cl - cs, 0, 1), 0)
    # Sediment extension values are not liquid tracer. Mask them before contours.
    tr, ex = np.where(cs < .05, tr, 0), np.where(cs < .05, ex, 0)
    spacing = tuple(float(v[1] - v[0]) * step for v in axes)
    offset = tuple(float(v[0]) for v in axes)
    gx, gy, gz, _ = grain(t)
    fig = plt.figure(figsize=(16, 9), dpi=120)
    ax = fig.add_axes([.02, .105, .59, .74], projection='3d')
    # Plot x,z,y so the simulation's vertical y direction is vertical on screen.
    ax.set_box_aspect((8, 8, 22), zoom=1.12)
    surface(ax, ex, .01, (.86, .24, .20), 1., spacing, offset)
    surface(ax, tr, .15, (.22, .51, .82), .16, spacing, offset)
    surface(ax, ice, .5, (.70, .83, .92), .60, spacing, offset)
    # Complete the ice slab's top and sides, using its measured mean half-ice base.
    mean_ice = ice.mean(axis=(0, 2)); yy = axes[1][::step]
    j = int(np.argmin(abs(mean_ice - .5))); base = float(yy[j])
    if 0 < j < len(yy) - 1:
        base = float(np.interp(.5, mean_ice[max(0, j-1):j+2], yy[max(0, j-1):j+2]))
    xz1, xz2 = np.meshgrid([0., 8.], [0., 8.])
    ax.plot_surface(xz1, xz2, np.full_like(xz1, 22.), color=ICE, alpha=.55, shade=False)
    for fixed, other in [(0., 0), (8., 0), (0., 1), (8., 1)]:
        a, h = np.meshgrid([0., 8.], [base, 22.])
        if other == 0: ax.plot_surface(np.full_like(a, fixed), a, h, color=ICE, alpha=.25, shade=False)
        else: ax.plot_surface(a, np.full_like(a, fixed), h, color=ICE, alpha=.25, shade=False)
    u, v = np.mgrid[0:2*np.pi:36j, 0:np.pi:20j]
    ax.plot_surface(gx + .5*np.cos(u)*np.sin(v), gz + .5*np.sin(u)*np.sin(v), gy + .5*np.cos(v),
                    color=GRAIN, linewidth=0, shade=True)
    for x in (0, 8):
        for z in (0, 8): ax.plot([x, x], [z, z], [0, 22], color='#a9b4bf', lw=.65, alpha=.6)
    for y in (0, 22): ax.plot([0,8,8,0,0], [0,0,8,8,0], [y]*5, color='#a9b4bf', lw=.65)
    ax.plot_surface(xz1, xz2, np.zeros_like(xz1), color='#d9dee2', alpha=.20, shade=False)
    ax.set(xlim=(0,8), ylim=(0,8), zlim=(0,22)); ax.view_init(elev=17, azim=-55)
    ax.set_axis_off()
    history(fig.add_axes([.66, .57, .28, .25]), t, 'melt')
    fig.text(.665, .45, 'Reading the 3D view', fontsize=14, weight='bold')
    legends = [(ICE, 'Ice: measured half-ice interface'),
               ('#508ac7', 'Blue: meltwater fraction = 0.15'),
               (RED, 'Red: excess tracer = 0.01'),
               (GRAIN, 'Charcoal: the 0.20 mm grain')]
    for k, (color, label) in enumerate(legends):
        y = .40 - k*.045
        fig.patches.append(plt.Rectangle((.667,y-.009), .011,.016, transform=fig.transFigure, color=color))
        fig.text(.689,y,label,fontsize=11,va='center')
    fig.text(.665, .16, 'Surfaces mark selected phase / tracer levels.\n'
             'Red compares with the same Yang no-grain control.\n'
             'Fixed camera; box dimensions 1.6 × 4.4 × 1.6 mm.\n'
             'Interface movement is small at this scale.', fontsize=10.5, color=MUTED, linespacing=1.6)
    header(fig, 'The meltwater trail in three dimensions', t, slowdown)
    fig.savefig(out / f'frame_{i:04d}.png'); plt.close(fig)


def encode(work, frames, movie, fps, slowdown):
    import imageio_ffmpeg
    times = np.array([t for _, t in frames]) * CTX['tref']
    durations = np.r_[np.diff(times) * slowdown, 1.5]
    durations[0] += .5  # first and last frames hold for reading
    lines = []
    for i, duration in enumerate(durations):
        lines.extend([f"file 'frame_{i:04d}.png'", f'duration {duration:.10f}'])
    lines.append(f"file 'frame_{len(frames)-1:04d}.png'")
    listing = work / 'frames.txt'; listing.write_text('\n'.join(lines)+'\n')
    subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(), '-y', '-loglevel', 'error', '-f', 'concat', '-safe', '0',
                    '-i', str(listing), '-fps_mode', 'cfr', '-r', str(fps), '-c:v', 'libx264',
                    '-pix_fmt', 'yuv420p', '-crf', '18', '-movflags', '+faststart', str(movie)], check=True)
    return float(durations.sum())


def main():
    p = argparse.ArgumentParser()
    p.add_argument('mode', choices=tuple(NAMES))
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--run', type=Path, default=DEFAULT_RUN)
    p.add_argument('--control', type=Path, default=DEFAULT_CONTROL)
    p.add_argument('--procs', type=int, default=4)
    p.add_argument('--fps', type=int, default=30)
    p.add_argument('--slowdown', type=float, default=30)
    p.add_argument('--preview-indices', type=int, nargs='+', help='Render selected source frames without encoding')
    p.add_argument('--reuse-frames', action='store_true', help='Use already rendered frames; still verify every frame exists')
    args = p.parse_args()
    if args.procs < 1 or args.fps < 1 or args.slowdown <= 0: p.error('Positive procs, fps and slowdown required')
    ctx = load_context(args.run, args.control); initialize(ctx)
    work = args.out / ('previews_' + args.mode if args.preview_indices else 'frames_' + args.mode)
    work.mkdir(parents=True, exist_ok=True)
    selected = args.preview_indices if args.preview_indices else range(len(ctx['frames']))
    jobs = [(i, *ctx['frames'][i], work, args.slowdown) for i in selected]
    fn = {'2d': render_2d, 'closeup': render_closeup, '3d': render_3d}[args.mode]
    if not args.reuse_frames:
        with Pool(args.procs, initializer=initialize, initargs=(ctx,)) as pool:
            for done, _ in enumerate(pool.imap_unordered(fn, jobs, chunksize=1), 1):
                if done % 20 == 0 or done == len(jobs): print(f'{args.mode}: {done}/{len(jobs)} rendered', flush=True)
    for i in selected:
        assert (work / f'frame_{i:04d}.png').exists(), f'Missing rendered frame {i}'
    if args.preview_indices: return
    movie = args.out / NAMES[args.mode]
    seconds = encode(work, ctx['frames'], movie, args.fps, args.slowdown)
    manifest = dict(mode=args.mode, run=str(args.run), control=str(args.control),
                    control_area_scale=ctx['control_area_scale'], source_frames=ctx['frames'],
                    physical_end_s=ctx['end']*ctx['tref'], intended_movie_seconds=seconds,
                    fps=args.fps, slowdown=args.slowdown, resolution=[1920,1080],
                    three_d_sampling_stride=2 if args.mode=='3d' else None,
                    contours={'ice_fraction':.5,'total_tracer':.15,'excess_tracer':.01} if args.mode=='3d' else None,
                    script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    movie_sha256=hashlib.sha256(movie.read_bytes()).hexdigest())
    (args.out / (args.mode + '_manifest.json')).write_text(json.dumps(manifest,indent=2)+'\n')
    print('Saved',movie,flush=True)


if __name__ == '__main__':
    main()
