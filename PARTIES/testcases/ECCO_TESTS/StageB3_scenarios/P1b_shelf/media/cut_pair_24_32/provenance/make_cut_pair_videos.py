#!/usr/bin/env python3
"""Dark 2D/3D comparison movies of the cut-cell 24/32 pair (build_v6, November 1).

  python scripts/make_cut_pair_videos.py 2d|3d --out <dir> [--procs N]

Adapted from make_refinement_videos.py (the October Yang pair).  Saved fields
are paired by nearest particle-centre depth; each panel shows its own saved
time and depth and no field is interpolated in time.  The excess tracer is the
run minus its own grain-free strip at the same time.  The graphs use the
audited matched-depth comparison of compare_repair_p2.py
(results/cut_pair_20261030).  Requires numpy, h5py, matplotlib,
imageio-ffmpeg; 3D also PyVista/VTK (PYTHONPATH to the saved deps).
Palette: 24/d blue #3987e5, 32/d orange #d95926 (validate_palette.js, dark
mode, surface #0b1622: all checks pass).
"""
import argparse
import hashlib
import json
import os
import subprocess
from multiprocessing import Pool
from pathlib import Path

import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, SymLogNorm
from matplotlib.patches import Circle, Rectangle

BG, TEXT, MUTED, GRID, AXIS = '#0b1622', '#edf3fa', '#9aabbd', '#1c2b3b', '#33475c'
GOOD = '#0ca30c'
COL = {'24': '#3987e5', '32': '#d95926'}
DIFF = '#c9d6e3'           # single-series difference line: primary ink, not a series hue
# diverging excess-tracer map: violet (negative) - neutral dark - yellow (positive)
CMAP = LinearSegmentedColormap.from_list('excess_dark', [
    (0., '#d9d4ff'), (.18, '#9085e9'), (.36, '#3d3a8a'), (.5, '#161c23'),
    (.64, '#7a5c00'), (.80, '#c98500'), (.92, '#ffd75b'), (1., '#fff7cc')])
AREA_SCALE = {'24': 2304., '32': 4096.}   # full 8 d x 8 d area / 4 x 4-cell strip area
Y_INT = 20.0
NAMES = {'2d': 'Cut_cells_24_vs_32_2D.mp4', '3d': 'Cut_cells_24_vs_32_3D.mp4'}
CTX = None
PLOTTER = None


def profile(path):
    a = np.genfromtxt(path / 'ecco_profiles.csv', delimiter=',', names=True)
    yy = np.unique(a['y']); blocks, times = [], []
    for t in np.unique(a['time']):
        b = a[a['time'] == t][-len(yy):]
        times.append(t); blocks.append(b[np.argsort(b['y'])])
    return np.array(times), yy, np.array([b['tracer_integral'] for b in blocks])


def load(analysis):
    summary = json.loads((analysis / 'repair_summary.json').read_text())
    end = min(summary['grain'][k]['final_t'] for k in ('24', '32'))
    runs = {}
    for k in ('24', '32'):
        run, control = Path(summary['runs'][k]), Path(summary['controls'][k])
        mobile = np.loadtxt(run / 'mobile.dat', delimiter=',')
        ct, cy, cp = profile(control)
        cp /= 64. / AREA_SCALE[k] * (cy[1] - cy[0])     # row integral -> mean volume-averaged tracer
        frames = []
        for path in sorted(run.glob('Data_*.h5'), key=lambda p: int(p.stem.split('_')[-1])):
            with h5py.File(path) as f:
                t = float(f['time'][0])
            if t <= end + 1e-9:
                frames.append(dict(path=str(path), t=t, depth=float(Y_INT - np.interp(t, mobile[:, 0], mobile[:, 3]))))
        runs[k] = dict(run=str(run), control=str(control), ct=ct, cp=cp, cy=cy, mobile=mobile, frames=frames)
    pairs = [{'24': min(runs['24']['frames'], key=lambda f: abs(f['depth'] - fr['depth'])), '32': fr,
              'target_depth': fr['depth']} for fr in runs['32']['frames']]
    graph = {d: np.loadtxt(analysis / f'repair_matched_fluid_below_{d}d.csv', delimiter=',', skiprows=1)
             for d in (4, 8)}
    g = {k: (Y_INT - runs[k]['mobile'][:, 3], -runs[k]['mobile'][:, 6]) for k in runs}
    z = graph[8][:, 0]
    speed = {k: np.interp(z, *g[k]) for k in g}
    peak = max(v.max() for v in speed.values())
    graph['speed_difference'] = np.c_[z, (speed['32'] - speed['24']) / peak * 100]
    case = json.loads((Path(runs['32']['run']) / 'case.json').read_text())
    return dict(summary=summary, runs=runs, pairs=pairs, graph=graph, end=end,
                tref=case['scaling']['t_ref_s'], analysis=str(analysis))


def initialize(context):
    global CTX
    CTX = context
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11,
        'figure.facecolor': BG, 'axes.facecolor': BG, 'savefig.facecolor': BG,
        'text.color': TEXT, 'axes.labelcolor': MUTED, 'xtick.color': MUTED,
        'ytick.color': MUTED, 'axes.edgecolor': AXIS, 'axes.spines.top': False,
        'axes.spines.right': False, 'legend.frameon': False})


def control_at(k, t):
    c = CTX['runs'][k]
    t = min(max(t, c['ct'][0]), c['ct'][-1])
    return np.array([np.interp(t, c['ct'], c['cp'][:, j]) for j in range(len(c['cy']))])


def particle(k, t):
    m = CTX['runs'][k]['mobile']
    return [float(np.interp(t, m[:, 0], m[:, j])) for j in (2, 3, 4)]


def canvas(pair, mode):
    fig = plt.figure(figsize=(16, 9), dpi=120)
    fig.text(.05, .948, 'CUT CELLS  /  REFINEMENT', fontsize=12, color=MUTED, weight='bold')
    fig.text(.05, .898, 'The grain carries the same meltwater wake at both resolutions', fontsize=23, weight='bold')
    fig.text(.95, .946, '24 → 32 cells per diameter', fontsize=13, ha='right', color=TEXT)
    fig.text(.95, .905, 'Matched by grain depth', fontsize=12, ha='right', color=MUTED)
    for k, y in (('24', .857), ('32', .552)):
        frame = pair[k]
        fig.text(.05, y, f'{k} CELLS / d', fontsize=13, weight='bold', color=TEXT)
        fig.add_artist(Rectangle((.035, y + .002), .009, .016, transform=fig.transFigure, color=COL[k]))
        fig.text(.925, y, f'{frame["t"] * CTX["tref"] * 1000:.1f} ms  ·  grain depth {frame["depth"]:.2f} d',
                 fontsize=11, ha='right', color=MUTED)
    fig.text(.05, .029, 'Cut-cell tracer and salt (build_v6)  ·  0.20 mm grain  ·  depth increases →  ·  '
             'each run minus its own grain-free strip', fontsize=9, color=MUTED)
    fig.text(.95, .029, 'Combined grid / timestep / interface-width screen', fontsize=9, ha='right', color=MUTED)
    if mode == '3d':
        fig.text(.05, .274, 'Outer surface: excess tracer +0.005   ·   inner core: +0.05   ·   same levels and camera',
                 fontsize=10, color=MUTED)
    for artist in fig.texts:
        artist.set_zorder(20)
    return fig


def graphs(fig, depth):
    s = CTX['summary']
    speed, tr = CTX['graph']['speed_difference'], CTX['graph'][8]
    ax = fig.add_axes([.075, .090, .37, .12])
    ax.axhspan(-2, 2, color=DIFF, alpha=.06, lw=0)
    ax.axhline(0, color=AXIS, lw=.7)
    sel = speed[:, 0] <= depth
    ax.plot(speed[:, 0], speed[:, 1], color='#2c3d50', lw=1)
    ax.plot(speed[sel, 0], speed[sel, 1], color=DIFF, lw=2)
    if depth >= speed[0, 0]:
        ax.plot(depth, np.interp(depth, speed[:, 0], speed[:, 1]), 'o', color=DIFF, ms=5)
    ax.set(xlim=(2, 16.22), ylim=(-2.15, 2.15), yticks=(-2, 0, 2), xlabel='Grain depth / d',
           ylabel='32 − 24 (%)')
    ax.set_title(f'Settling speed difference: max {100 * s["settling"]["max_difference_over_peak"]:.2f}%  ·  '
                 'limit 2%  ·  pass', color=TEXT, fontsize=11, loc='left', pad=11)
    ax.tick_params(labelsize=9); ax.grid(color=GRID, lw=.5)
    ax = fig.add_axes([.575, .090, .35, .12]); sel = tr[:, 0] <= depth
    for col, k in ((1, '24'), (2, '32')):
        ax.plot(tr[:, 0], tr[:, col], color=COL[k], alpha=.15, lw=1)
        ax.plot(tr[sel, 0], tr[sel, col], color=COL[k], lw=2, label=f'{k} cells/d')
        if depth >= tr[0, 0]:
            ax.plot(depth, np.interp(depth, tr[:, 0], tr[:, col]), 'o', color=COL[k], ms=5,
                    markeredgecolor=BG, markeredgewidth=2)
    ax.set(xlim=(2, 16.22), ylim=(-.005, .25), yticks=(0, .1, .2), xlabel='Grain depth / d',
           ylabel='Grain volumes')
    v = s['transport']['fluid']['8']['normalized']
    ax.set_title(f'Meltwater below 8 d: max difference {100 * v:.1f}%  ·  limit 5%  ·  pass',
                 color=TEXT, fontsize=11, loc='left', pad=11)
    ax.tick_params(labelsize=9); ax.grid(color=GRID, lw=.5)
    ax.legend(fontsize=9, loc='upper left', ncol=2, labelcolor=TEXT)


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
        im = ax.pcolormesh(Y_INT - y, x, ex.T, cmap=CMAP,
            norm=SymLogNorm(linthresh=.005, vmin=-.25, vmax=.25, base=10), shading='auto', rasterized=True)
        ax.contourf(Y_INT - y, x, ice.T, levels=[.5, 1.00001], colors=['#3c5469'])
        ax.contour(Y_INT - y, x, ice.T, levels=[.5], colors=['#b7d7e9'], linewidths=.8)
        gx, gy, _ = particle(k, pair[k]['t'])
        ax.add_patch(Circle((Y_INT - gy, gx), .5, fc='#f3f6ff', ec=COL[k], lw=1.6, zorder=6))
        ax.axvline(8, color=MUTED, lw=.7, ls=(0, (4, 5)), alpha=.65)
        ax.set(xlim=(-.6, 20), ylim=(2.5, 5.5), aspect='equal', yticks=(3, 4, 5), xticks=(0, 4, 8, 12, 16, 20))
        ax.tick_params(labelsize=9, length=2)
        ax.set_ylabel('x / d', labelpad=6, fontsize=10)
        if k == '24':
            ax.set_xticklabels([])
        else:
            ax.set_xlabel('Depth below initial ice base / d', fontsize=10, labelpad=2)
    cax = fig.add_axes([.942, .315, .008, .47])
    cb = fig.colorbar(im, cax=cax, ticks=[-.1, -.01, 0, .01, .1])
    cb.set_label('Excess meltwater tracer · symmetric log scale', fontsize=9, labelpad=7)
    cb.ax.tick_params(labelsize=8, length=2)
    graphs(fig, pair['target_depth'])
    path = folder / f'frame_{i:04d}.png'; fig.savefig(path); plt.close(fig)
    return str(path)


def vtk_scene(k, frame):
    import pyvista as pv
    from matplotlib.colors import to_rgb
    global PLOTTER
    if PLOTTER is None:
        PLOTTER = pv.Plotter(off_screen=True, window_size=(1800, 260), lighting='none')
        PLOTTER.set_background(BG); PLOTTER.enable_anti_aliasing('ssaa')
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
        spacing=(yy[1] - yy[0], xx[1] - xx[0], zz[1] - zz[0]), origin=(Y_INT - yy[-1], xx[0], zz[0]))
    grid.point_data['excess'] = ex.transpose(1, 2, 0)[::-1].ravel(order='F')
    grid.point_data['ice'] = ice.transpose(1, 2, 0)[::-1].ravel(order='F')

    def shaded(mesh, color, opacity=1.):
        # explicit normal-based shading stays deterministic under software EGL
        mesh = mesh.compute_normals(point_normals=True, cell_normals=False, split_vertices=False)
        direction = np.array([-.2, -.55, .8]); direction /= np.linalg.norm(direction)
        brightness = .27 + .73 * np.abs(mesh.point_data['Normals'] @ direction)
        mesh.point_data['display_rgb'] = (255 * np.clip(brightness[:, None] * np.array(to_rgb(color)), 0, 1)).astype(np.uint8)
        p.add_mesh(mesh, scalars='display_rgb', rgb=True, opacity=opacity, lighting=False)
    for level, opacity, color in ((.005, .70, COL[k]), (.05, 1., '#f6f3e3')):
        if ex.max() > level:
            mesh = grid.contour([level], scalars='excess')
            if mesh.n_points:
                shaded(mesh, color, opacity)
    surface = grid.contour([.5], scalars='ice')
    if surface.n_points:
        p.add_mesh(surface, color='#aacde0', opacity=.75, smooth_shading=True)
    p.add_mesh(pv.Box(bounds=(-1.35, -.08, 2.5, 5.5, 2.5, 5.5)), color='#48647d', opacity=.20)
    gx, gy, gz = particle(k, frame['t'])
    shaded(pv.Sphere(radius=.5, center=(Y_INT - gy, gx, gz), theta_resolution=48, phi_resolution=32), '#eef4ff')
    for side in (2.5, 5.5):
        p.add_mesh(pv.Line((0, side, 2.45), (20, side, 2.45)), color=AXIS, line_width=1)
    for depth in (0, 4, 8, 12, 16, 20):
        p.add_mesh(pv.Line((depth, 2.5, 2.45), (depth, 5.5, 2.45)), color=AXIS, line_width=1)
    labels = np.array([(d, 2.5, 2.1) for d in (0, 4, 8, 12, 16, 20)])
    p.add_point_labels(labels, ['0', '4', '8', '12', '16', '20'], font_size=13,
        text_color=MUTED, show_points=False, shape_opacity=0, always_visible=True)
    p.camera_position = [(9.6, -24, 17), (9.6, 4., 3.8), (0., 0., 1.)]
    p.enable_parallel_projection(); p.camera.parallel_scale = 2.15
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


def encode(folder, out, mode, fps, slowdown):
    import imageio_ffmpeg
    times = np.array([p['32']['t'] for p in CTX['pairs']]) * CTX['tref']
    durations = np.r_[np.diff(times) * slowdown, 4.]
    durations[0] += 1.5
    lines = []
    for i, duration in enumerate(durations):
        lines.extend([f"file 'frame_{i:04d}.png'", f'duration {duration:.10f}'])
    lines.append(f"file 'frame_{len(durations) - 1:04d}.png'")
    listing = folder / 'frames.txt'; listing.write_text('\n'.join(lines) + '\n')
    movie = out / NAMES[mode]
    subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(), '-y', '-loglevel', 'error', '-f', 'concat', '-safe', '0',
        '-i', str(listing), '-vf', f'fps={fps}', '-c:v', 'libx264', '-crf', '17',
        '-pix_fmt', 'yuv420p', '-movflags', '+faststart', '-t', f'{durations.sum():.10f}', str(movie)], check=True)
    manifest = dict(mode=mode, resolution=[1920, 1080], fps=fps, intended_seconds=float(durations.sum()),
        timing='32-cell physical time slowed; opening 1.5 s and final 4 s holds', slowdown=slowdown,
        pairing='Nearest saved 24-cell particle depth for each 32-cell saved field; no field interpolation',
        max_pair_depth_difference_d=max(abs(p['24']['depth'] - p['32']['depth']) for p in CTX['pairs']),
        frames=CTX['pairs'], controls={k: CTX['runs'][k]['control'] for k in COL},
        crop='2D central slice x = 2.5-5.5 d; 3D core x, z = 2.5-5.5 d; depth horizontal',
        three_d_sampling_stride=2 if mode == '3d' else None,
        isosurfaces=[.005, .05] if mode == '3d' else None,
        script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        movie_sha256=hashlib.sha256(movie.read_bytes()).hexdigest())
    (out / f'{mode}_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
    return movie


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('mode', choices=tuple(NAMES))
    p.add_argument('--analysis', type=Path,
                   default=Path(__file__).resolve().parent.parent / 'results' / 'cut_pair_20261030')
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--frames', type=Path, help='frame folder (default <out>/frames_<mode>)')
    p.add_argument('--procs', type=int, default=2)
    p.add_argument('--fps', type=int, default=30)
    p.add_argument('--slowdown', type=float, default=150.)
    p.add_argument('--preview-indices', type=int, nargs='+')
    a = p.parse_args()
    os.environ.setdefault('VTK_DEFAULT_OPENGL_WINDOW', 'vtkEGLRenderWindow')
    context = load(a.analysis); initialize(context)
    folder = a.frames or a.out / ('previews_' + a.mode if a.preview_indices else 'frames_' + a.mode)
    folder.mkdir(parents=True, exist_ok=True); a.out.mkdir(parents=True, exist_ok=True)
    indices = a.preview_indices if a.preview_indices else range(len(context['pairs']))
    jobs = [(i, context['pairs'][i], folder) for i in indices]
    renderer = render_2d if a.mode == '2d' else render_3d
    with Pool(a.procs, initializer=initialize, initargs=(context,)) as pool:
        for done, _ in enumerate(pool.imap_unordered(renderer, jobs, chunksize=1), 1):
            if done % 10 == 0 or done == len(jobs):
                print(f'{a.mode}: {done}/{len(jobs)}', flush=True)
    if not a.preview_indices:
        print('Saved', encode(folder, a.out, a.mode, a.fps, a.slowdown), flush=True)


if __name__ == '__main__':
    main()
