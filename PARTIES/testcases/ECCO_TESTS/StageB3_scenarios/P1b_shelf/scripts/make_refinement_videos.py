#!/usr/bin/env python3
"""Dark 2D/3D comparison movies of the repaired Yang 24/32-cell pair.

Saved fields are paired by nearest particle-centre depth. Each panel displays
its actual saved time/depth; fields are never interpolated in time. The two
graphs use the audited matched-depth comparison, not isosurface volumes.
Requires numpy, h5py, matplotlib, Pillow, imageio-ffmpeg; 3D also PyVista/VTK.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
from multiprocessing import Pool

import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, SymLogNorm
from matplotlib.patches import Circle

BG, PANEL, TEXT, MUTED = '#07121f', '#0b1b2b', '#edf5ff', '#9bafc4'
CYAN, AMBER, PASS, FAIL = '#55dcf0', '#ffb65c', '#6ee4ad', '#ff7f8b'
COL = {'24': CYAN, '32': AMBER}
CMAP = LinearSegmentedColormap.from_list('wake_dark',
    [(0., '#63baff'), (.32, '#126bb6'), (.5, BG), (.72, '#d66c21'), (.90, '#ffd75b'), (1., '#fff7cc')])
CTX = None
PLOTTER = None
NAMES = {'2d': 'Yang_refinement_24_vs_32_2D.mp4', '3d': 'Yang_refinement_24_vs_32_3D.mp4'}


def default_analysis():
    for parent in Path(__file__).resolve().parents:
        candidate = parent / 'results/yang_refinement_24_32'
        if candidate.exists(): return candidate
    return Path('/anvil/scratch/x-mjalabert/ECCO_StageB3/P1_Attempts/P1b_shelf/analysis_yang_p2_20261006')


def profile(path):
    a = np.genfromtxt(path / 'ecco_profiles.csv', delimiter=',', names=True)
    yy = np.unique(a['y']); blocks, times = [], []
    for t in np.unique(a['time']):
        b = a[a['time'] == t][-len(yy):]
        assert len(b) == len(yy) and len(np.unique(b['y'])) == len(yy)
        times.append(t); blocks.append(b[np.argsort(b['y'])])
    return np.array(times), yy, np.array([b['tracer_integral'] for b in blocks])


def load(analysis):
    summary = json.loads((analysis / 'yang_p2_summary.json').read_text())
    data, contexts = {}, {}
    for k in ('24', '32'):
        run = Path(summary['runs'][k]); control = Path(summary['controls'][k]['run'])
        mobile = np.loadtxt(run / 'mobile.dat', delimiter=',')
        ct, cy, cp = profile(control)
        area = 64 / summary['controls'][k]['area_scale']; dy = cy[1] - cy[0]
        cp /= area * dy  # stored volume-averaged tracer, not its liquid mean
        paths = sorted(run.glob('Data_*.h5'), key=lambda p: int(p.stem.split('_')[-1]))
        frames = []
        for path in paths:
            with h5py.File(path) as f: t = float(f['time'][0])
            if t <= summary['common_end_time'] + 1e-9:
                frames.append(dict(path=str(path), t=t,
                                   depth=float(20 - np.interp(t, mobile[:, 0], mobile[:, 3]))))
        contexts[k] = dict(run=str(run), control=str(control), ct=ct, cp=cp, cy=cy,
                           mobile=mobile, frames=frames)
    pairs = []
    for frame in contexts['32']['frames']:
        coarse = min(contexts['24']['frames'], key=lambda f: abs(f['depth'] - frame['depth']))
        pairs.append({'24': coarse, '32': frame, 'target_depth': frame['depth']})
    for depth in (4, 12):
        data[depth] = np.loadtxt(analysis / f'yang_p2_matched_below_{depth}d.csv', delimiter=',', skiprows=1)
    g = {}
    for k in contexts:
        m = contexts[k]['mobile']; g[k] = (20 - m[:, 3], -m[:, 6])
    z = data[12][:, 0]; speed = {k: np.interp(z, *g[k]) for k in g}
    peak = max(v.max() for v in speed.values())
    data['speed_difference'] = np.c_[z, (speed['32'] - speed['24']) / peak * 100]
    case = json.loads((Path(contexts['32']['run']) / 'case.json').read_text())
    return dict(summary=summary, runs=contexts, pairs=pairs, graph=data,
                tref=case['scaling']['t_ref_s'], analysis=str(analysis))


def initialize(context):
    global CTX
    CTX = context
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11,
        'figure.facecolor': BG, 'axes.facecolor': BG, 'savefig.facecolor': BG,
        'text.color': TEXT, 'axes.labelcolor': MUTED, 'xtick.color': MUTED,
        'ytick.color': MUTED, 'axes.edgecolor': '#32445a', 'axes.spines.top': False,
        'axes.spines.right': False, 'legend.frameon': False})


def control_at(k, t):
    c = CTX['runs'][k]
    assert c['ct'][0] <= t <= c['ct'][-1]
    return np.array([np.interp(t, c['ct'], c['cp'][:, j]) for j in range(len(c['cy']))])


def particle(k, t):
    m = CTX['runs'][k]['mobile']
    return [float(np.interp(t, m[:, 0], m[:, j])) for j in (2, 3, 4)]


def canvas(pair, mode):
    fig = plt.figure(figsize=(16, 9), dpi=120)
    fig.text(.05, .948, 'YANG  /  REFINEMENT', fontsize=12, color=MUTED, weight='bold')
    fig.text(.05, .898, 'Does the grain carry the same meltwater wake?', fontsize=24, weight='bold')
    fig.text(.95, .946, '24 → 32 cells per diameter', fontsize=13, ha='right', color=TEXT)
    fig.text(.95, .905, 'Matched by grain depth', fontsize=12, ha='right', color=MUTED)
    for k, y in (('24', .857), ('32', .552)):
        frame = pair[k]
        fig.text(.05, y, f'{k} CELLS / d', fontsize=13, weight='bold', color=COL[k])
        fig.text(.925, y, f'{frame["t"] * CTX["tref"] * 1000:.1f} ms  ·  grain depth {frame["depth"]:.2f} d',
                 fontsize=11, ha='right', color=MUTED)
    fig.text(.05, .029, 'Repaired Yang  ·  0.20 mm grain  ·  depth increases →  ·  same matched-control subtraction',
             fontsize=9, color=MUTED)
    fig.text(.95, .029, 'Combined grid / timestep / interface-width screen', fontsize=9, ha='right', color=MUTED)
    if mode == '3d':
        fig.text(.05, .274, 'Outer surface: excess tracer +0.005   ·   inner core: +0.05   ·   same levels and camera', fontsize=10, color=MUTED)
    for artist in fig.texts: artist.set_zorder(20)
    return fig


def graphs(fig, depth):
    speed = CTX['graph']['speed_difference']; tr = CTX['graph'][12]
    ax = fig.add_axes([.075, .090, .37, .12])
    ax.axhspan(-2, 2, color=PASS, alpha=.07)
    ax.axhline(0, color='#32445a', lw=.7)
    sel = speed[:, 0] <= depth
    ax.plot(speed[:, 0], speed[:, 1], color='#304055', lw=1)
    ax.plot(speed[sel, 0], speed[sel, 1], color=PASS, lw=2)
    if depth >= speed[0, 0]: ax.plot(depth, np.interp(depth, speed[:, 0], speed[:, 1]), 'o', color=PASS, ms=4)
    ax.set(xlim=(2, 16.22), ylim=(-2.15, 2.15), yticks=(-2, 0, 2), xlabel='Grain depth / d', ylabel='Change (%)')
    ax.set_title('Settling: max 0.40%  /  limit 2%', color=PASS, fontsize=11, loc='left', pad=11)
    ax.tick_params(labelsize=9); ax.grid(color='#203044', lw=.5)
    ax = fig.add_axes([.575, .090, .35, .12]); sel = tr[:, 0] <= depth
    for col, k in ((1, '24'), (2, '32')):
        ax.plot(tr[:, 0], tr[:, col], color=COL[k], alpha=.13, lw=1)
        ax.plot(tr[sel, 0], tr[sel, col], color=COL[k], lw=2.1, label=f'{k} cells')
        if depth >= tr[0, 0]: ax.plot(depth, np.interp(depth, tr[:, 0], tr[:, col]), 'o', color=COL[k], ms=4)
    ax.set(xlim=(2, 16.22), ylim=(-.005, .26), yticks=(0, .1, .2), xlabel='Grain depth / d', ylabel='Grain volumes')
    ax.set_title('Below 12 d: max change 15.37%  /  limit 5%', color=FAIL, fontsize=11, loc='left', pad=11)
    ax.tick_params(labelsize=9); ax.grid(color='#203044', lw=.5)
    ax.legend(fontsize=8, loc='upper left', ncol=2)


def render_2d(job):
    i, pair, folder = job
    fig = canvas(pair, '2d')
    for k, bottom in (('24', .590), ('32', .287)):
        with h5py.File(pair[k]['path']) as f:
            kk = (f['Conc/2'].shape[0] - 1) // 2
            tr, cl, cs = (f[n][kk, :-1, :-1] for n in ('Conc/2', 'VOF/C_L', 'VOF/C_S'))
            x, y = (f['grid/' + n][...].ravel()[:-1] for n in ('xc', 'yc'))
        ex = np.where(cs < .05, tr - control_at(k, pair[k]['t'])[:, None], np.nan)
        ice = np.where(cs < .05, np.clip(1 - cl - cs, 0, 1), 0)
        ax = fig.add_axes([.05, bottom, .875, .224])
        im = ax.pcolormesh(20 - y, x, ex.T, cmap=CMAP,
            norm=SymLogNorm(linthresh=.005, vmin=-.25, vmax=.25, base=10), shading='auto', rasterized=True)
        ax.contourf(20 - y, x, ice.T, levels=[.5, 1.00001], colors=['#48647d'])
        ax.contour(20 - y, x, ice.T, levels=[.5], colors=['#b7d7e9'], linewidths=.8)
        gx, gy, _ = particle(k, pair[k]['t'])
        ax.add_patch(Circle((20 - gy, gx), .5, fc='#f3f6ff', ec=COL[k], lw=1.3, zorder=6))
        ax.axvline(12, color=MUTED, lw=.7, ls=(0, (4, 5)), alpha=.65)
        ax.set(xlim=(-.6, 20), ylim=(2.5, 5.5), aspect='equal', yticks=(3, 4, 5), xticks=(0, 4, 8, 12, 16, 20))
        ax.tick_params(labelsize=9, length=2)
        ax.set_ylabel('x / d', labelpad=6, fontsize=10)
        if k == '24': ax.set_xticklabels([])
        else: ax.set_xlabel('Depth below initial ice base / d', fontsize=10, labelpad=2)
    cax = fig.add_axes([.942, .315, .008, .47])
    cb = fig.colorbar(im, cax=cax, ticks=[-.1, -.01, 0, .01, .1])
    cb.set_label('Excess tracer fraction · symmetric log scale', fontsize=9, labelpad=7)
    cb.ax.tick_params(labelsize=8, length=2)
    graphs(fig, pair['target_depth'])
    path = folder / f'frame_{i:04d}.png'; fig.savefig(path); plt.close(fig)
    return str(path)


def vtk_scene(k, frame):
    import pyvista as pv
    global PLOTTER
    if PLOTTER is None:
        PLOTTER = pv.Plotter(off_screen=True, window_size=(1800, 270), lighting='none')
        PLOTTER.set_background(BG); PLOTTER.enable_anti_aliasing('ssaa')
        PLOTTER.add_light(pv.Light(position=(5, -7, 13), focal_point=(10, 4, 4),
            intensity=.9, light_type='scene light', positional=False))
        PLOTTER.add_light(pv.Light(position=(20, 12, 8), focal_point=(10, 4, 4),
            intensity=.35, light_type='scene light', positional=False))
    p = PLOTTER; p.clear()
    stride = 2
    with h5py.File(frame['path']) as f:
        x, y, z = (f['grid/' + q][...].ravel()[:-1] for q in ('xc', 'yc', 'zc'))
        slices = []
        for a, lo, hi in ((z, 2.5, 5.5), (y, 0., 21.5), (x, 2.5, 5.5)):
            idx = np.flatnonzero((a >= lo) & (a <= hi)); slices.append(slice(int(idx[0]), int(idx[-1]) + 1, stride))
        sl = tuple(slices)
        tr, cl, cs = (f[n][sl] for n in ('Conc/2', 'VOF/C_L', 'VOF/C_S'))
        xx, yy, zz = x[sl[2]], y[sl[1]], z[sl[0]]
    ex = np.where(cs < .05, tr - control_at(k, frame['t'])[sl[1]][None, :, None], 0.)
    ice = np.where(cs < .05, np.clip(1 - cl - cs, 0, 1), 0.)
    grid = pv.ImageData(dimensions=(len(yy), len(xx), len(zz)),
        spacing=(yy[1] - yy[0], xx[1] - xx[0], zz[1] - zz[0]), origin=(20 - yy[-1], xx[0], zz[0]))
    grid.point_data['excess'] = ex.transpose(1, 2, 0)[::-1].ravel(order='F')
    grid.point_data['ice'] = ice.transpose(1, 2, 0)[::-1].ravel(order='F')
    def shaded(mesh, color, opacity=1.):
        # Explicit normal-based shading remains deterministic under software EGL.
        from matplotlib.colors import to_rgb
        mesh = mesh.compute_normals(point_normals=True, cell_normals=False, split_vertices=False)
        normals = mesh.point_data['Normals']
        direction = np.array([-.2, -.55, .8]); direction /= np.linalg.norm(direction)
        brightness = .27 + .73 * np.abs(normals @ direction)
        rgb = (255 * np.clip(brightness[:, None] * np.array(to_rgb(color)), 0, 1)).astype(np.uint8)
        mesh.point_data['display_rgb'] = rgb
        p.add_mesh(mesh, scalars='display_rgb', rgb=True, opacity=opacity, lighting=False)
    for level, opacity, color in ((.005, .70, COL[k]), (.05, 1., '#f6f3e3')):
        if ex.max() > level:
            mesh = grid.contour([level], scalars='excess')
            if mesh.n_points: shaded(mesh, color, opacity)
    surface = grid.contour([.5], scalars='ice')
    if surface.n_points: p.add_mesh(surface, color='#aacde0', opacity=.75, smooth_shading=True)
    p.add_mesh(pv.Box(bounds=(-1.35, -.08, 2.5, 5.5, 2.5, 5.5)), color='#48647d', opacity=.20)
    gx, gy, gz = particle(k, frame['t'])
    shaded(pv.Sphere(radius=.5, center=(20 - gy, gx, gz), theta_resolution=48, phi_resolution=32), '#eef4ff')
    # Sparse guide rails retain a common spatial scale without enclosing the wake in a filled box.
    for side in (2.5, 5.5):
        p.add_mesh(pv.Line((0, side, 2.45), (20, side, 2.45)), color='#33475c', line_width=1)
    for depth in (0, 4, 8, 12, 16, 20):
        p.add_mesh(pv.Line((depth, 2.5, 2.45), (depth, 5.5, 2.45)), color='#33475c', line_width=1)
    p.add_mesh(pv.Line((12, 2.5, 2.5), (12, 2.5, 5.5)), color=MUTED, line_width=1)
    labels = np.array([(d, 2.5, 2.1) for d in (0, 4, 8, 12, 16, 20)])
    p.add_point_labels(labels, ['0', '4', '8', '12', '16', '20'], font_size=13,
        text_color=MUTED, show_points=False, shape_opacity=0, always_visible=True)
    p.camera_position = [(9.6, -24, 17), (9.6, 4., 3.8), (0., 0., 1.)]
    p.enable_parallel_projection(); p.camera.parallel_scale = 2.35
    return p.screenshot(return_img=True)


def render_3d(job):
    i, pair, folder = job
    fig = canvas(pair, '3d')
    for k, bottom in (('24', .590), ('32', .287)):
        image = vtk_scene(k, pair[k])
        ax = fig.add_axes([.05, bottom, .875, .224])
        ax.set_zorder(-2); ax.imshow(image); ax.set_axis_off()
    graphs(fig, pair['target_depth'])
    path = folder / f'frame_{i:04d}.png'; fig.savefig(path); plt.close(fig)
    return str(path)


def comparison_figure(out):
    fig, axes = plt.subplots(2, 2, figsize=(12, 7), dpi=160)
    sp = CTX['graph']['speed_difference']
    axes[0, 0].plot(sp[:, 0], sp[:, 1], color=PASS, lw=2)
    axes[0, 0].axhspan(-2, 2, color=PASS, alpha=.07)
    axes[0, 0].set(ylim=(-2.1, 2.1), title='Settling difference: 0.40% < 2%', ylabel='Change / peak speed (%)')
    for ax, d in ((axes[0, 1], 4), (axes[1, 0], 12)):
        a = CTX['graph'][d]
        for c, k in ((1, '24'), (2, '32')): ax.plot(a[:, 0], a[:, c], color=COL[k], lw=2, label=f'{k} cells/d')
        ax.set(title=f'Excess meltwater below {d} d', ylabel='Grain volumes'); ax.legend()
    for k in ('24', '32'):
        a = json.loads((Path(CTX['analysis']) / f'yang_p2_interface_{k}.json').read_text())
        axes[1, 1].plot([r['t'] * CTX['tref'] * 1000 for r in a], [r['downward_protrusion_d'] * 200 for r in a], color=COL[k], lw=2, label=k)
    axes[1, 1].set(title='Interface protrusion: 19.4 → 15.1 µm', ylabel='Downward bulge (µm)', xlabel='Physical time (ms)')
    axes[1, 1].legend()
    for ax in axes.flat:
        ax.grid(color='#203044', lw=.6)
        if ax is not axes[1, 1]: ax.set_xlabel('Grain centre depth / d')
    fig.suptitle('Repaired Yang: settling agrees; deep transport remains sensitive', fontsize=17, weight='bold')
    fig.tight_layout(rect=(0, 0, 1, .94))
    for ext in ('png', 'pdf'): fig.savefig(out / f'Yang_refinement_comparison.{ext}')
    plt.close(fig)


def encode(folder, out, mode, fps, slowdown):
    import imageio_ffmpeg
    times = np.array([p['32']['t'] for p in CTX['pairs']]) * CTX['tref']
    durations = np.r_[np.diff(times) * slowdown, 4.]
    durations[0] += 1.5
    lines = []
    for i, duration in enumerate(durations): lines.extend([f"file 'frame_{i:04d}.png'", f'duration {duration:.10f}'])
    lines.append(f"file 'frame_{len(durations)-1:04d}.png'")
    listing = folder / 'frames.txt'; listing.write_text('\n'.join(lines) + '\n')
    movie = out / NAMES[mode]
    subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(), '-y', '-loglevel', 'error', '-f', 'concat', '-safe', '0',
        '-i', str(listing), '-vf', f'fps={fps}', '-c:v', 'libx264', '-crf', '17',
        '-pix_fmt', 'yuv420p', '-movflags', '+faststart', '-t', f'{durations.sum():.10f}', str(movie)], check=True)
    manifest = dict(mode=mode, resolution=[1920, 1080], fps=fps, intended_seconds=float(durations.sum()),
        timing='32-cell physical time slowed; opening 1.5 s and final 4 s holds', slowdown=slowdown,
        pairing='Nearest saved 24-cell particle depth for each 32-cell saved field; no field interpolation',
        max_pair_depth_difference_d=max(abs(p['24']['depth'] - p['32']['depth']) for p in CTX['pairs']),
        frames=CTX['pairs'], controls={k: CTX['summary']['controls'][k] for k in COL},
        crop='2D central slice x=2.5..5.5 d; 3D core x,z=2.5..5.5 d; depth horizontal',
        three_d_sampling_stride=2 if mode == '3d' else None,
        isosurfaces=[.005, .05] if mode == '3d' else None,
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        movie_sha256=hashlib.sha256(movie.read_bytes()).hexdigest())
    (out / f'{mode}_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    return movie


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode', choices=tuple(NAMES))
    p.add_argument('--analysis', type=Path, default=default_analysis())
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--procs', type=int, default=2)
    p.add_argument('--fps', type=int, default=30)
    p.add_argument('--slowdown', type=float, default=150.)
    p.add_argument('--preview-indices', type=int, nargs='+')
    p.add_argument('--reuse-frames', action='store_true')
    a = p.parse_args()
    if a.procs < 1 or a.fps < 1 or a.slowdown <= 0: p.error('Use positive procs/fps/slowdown.')
    os.environ.setdefault('VTK_DEFAULT_OPENGL_WINDOW', 'vtkEGLRenderWindow')
    context = load(a.analysis); initialize(context)
    folder = a.out / ('previews_' + a.mode if a.preview_indices else 'frames_' + a.mode)
    folder.mkdir(parents=True, exist_ok=True)
    indices = a.preview_indices if a.preview_indices else range(len(context['pairs']))
    jobs = [(i, context['pairs'][i], folder) for i in indices]
    renderer = render_2d if a.mode == '2d' else render_3d
    if not a.reuse_frames:
        with Pool(a.procs, initializer=initialize, initargs=(context,)) as pool:
            for done, _ in enumerate(pool.imap_unordered(renderer, jobs, chunksize=1), 1):
                if done % 10 == 0 or done == len(jobs): print(f'{a.mode}: {done}/{len(jobs)}', flush=True)
    assert all((folder / f'frame_{i:04d}.png').exists() for i in indices)
    comparison_figure(a.out)
    if not a.preview_indices: print('Saved', encode(folder, a.out, a.mode, a.fps, a.slowdown), flush=True)


if __name__ == '__main__':
    main()
