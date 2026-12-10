#!/usr/bin/env python3
"""3D movie of a bottle run.

    python bottle_video.py RUN_DIR OUT.mp4 [--every 1] [--fps 20] [--workers 4] [--frame K]

Left: the spheres in the closed box, rendered as shaded 3D spheres (one
Poly3DCollection, so faces are depth-sorted across spheres). The light sphere
is orange; neutral spheres are coloured by their vertical velocity v. The camera
turns slowly so the 3D arrangement reads. Gravity is -y; y is drawn upward.

Right: fluid vertical velocity v on the mid-plane z = Lz/2, with in-plane
velocity arrows and the sphere cross-sections, showing the central upflow and
the sidewall return flow.

--frame K renders only output K to a PNG next to OUT (for checking the look).
"""
import argparse
import glob
import os
import re
from multiprocessing import Pool

import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors as mcolors
from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
import numpy as np

VLIM = 0.15          # colour limit for sphere v
FLIM = 0.4           # colour limit for fluid v
CMAP = plt.get_cmap('RdBu_r')
LIGHT_COLOR = np.array(mcolors.to_rgb('#f28e2b'))
LIGHT_DIR = np.array([0.4, -0.5, 0.75]); LIGHT_DIR /= np.linalg.norm(LIGHT_DIR)


def index_list(run):
    ks = sorted(int(re.search(r'_(\d+)\.h5$', f).group(1))
                for f in glob.glob(os.path.join(run, 'Particle_*.h5')))
    return [k for k in ks if os.path.exists(os.path.join(run, f'Data_{k}.h5'))]


def unit_sphere(nu=14, nv=9):
    u = np.linspace(0, 2 * np.pi, nu + 1)
    v = np.linspace(0, np.pi, nv + 1)
    P = np.stack([np.outer(np.cos(u), np.sin(v)),
                  np.outer(np.sin(u), np.sin(v)),
                  np.outer(np.ones_like(u), np.cos(v))], axis=-1)   # (nu+1, nv+1, 3)
    quads = np.stack([P[:-1, :-1], P[1:, :-1], P[1:, 1:], P[:-1, 1:]], axis=2)
    quads = quads.reshape(-1, 4, 3)
    normals = quads.mean(axis=1)
    normals /= np.linalg.norm(normals, axis=1, keepdims=True)
    return quads, normals


QUADS, NORMALS = unit_sphere()


def to_plot(xyz):
    """Simulation (x, y, z) with y up -> plot (x, z, y) so the plot's z is up."""
    return xyz[..., [0, 2, 1]]


def load_particles(run, k):
    with h5py.File(os.path.join(run, f'Particle_{k}.h5'), 'r') as h:
        return (float(h['time'][0]), h['mobile/X'][:], h['mobile/U'][:],
                h['mobile/R'][:, 0], h['mobile/rho_s'][:, 0])


def load_slice(run, k):
    with h5py.File(os.path.join(run, f'Data_{k}.h5'), 'r') as h:
        xc, yc, zc = h['grid/xc'][:], h['grid/yc'][:], h['grid/zc'][:]
        kz = int(np.argmin(np.abs(zc - 2.0)))   # mid-plane of the 4-wide box
        u = h['u'][:, :, kz]
        v = h['v'][:, :, kz]
    return xc, yc, zc[kz], u, v


def draw(run, k, path, i_frame, n_frames, traj):
    t, X, U, R, rho = load_particles(run, k)
    xc, yc, zmid, uf, vf = load_slice(run, k)

    fig = plt.figure(figsize=(12.8, 7.2), dpi=100)
    ax = fig.add_axes([0.0, 0.02, 0.56, 0.86], projection='3d')
    ax2 = fig.add_axes([0.62, 0.09, 0.22, 0.82])

    # ---- 3D spheres ------------------------------------------------------
    polys, fcols = [], []
    for x, uvel, r, rs in zip(X, U, R, rho):
        light = abs(rs - 1.0) > 1e-12
        base = LIGHT_COLOR if light else np.array(
            CMAP(0.5 + 0.5 * np.clip(uvel[1] / VLIM, -1, 1))[:3])
        shade = 0.45 + 0.55 * np.clip(to_plot(NORMALS) @ LIGHT_DIR, 0, 1)
        polys.append(to_plot(QUADS * r + x))
        fcols.append(np.column_stack([base[None, :] * shade[:, None],
                                      np.full(len(shade), 1.0 if light else 0.92)]))
    pc = Poly3DCollection(np.concatenate(polys), facecolors=np.concatenate(fcols),
                          edgecolors='none', linewidths=0)
    ax.add_collection3d(pc)

    # box edges
    L = np.array([4.0, 8.0, 4.0])
    corners = np.array([[i, j, kk] for i in (0, 1) for j in (0, 1) for kk in (0, 1)]) * L
    edges = [(a, b) for a in range(8) for b in range(a + 1, 8)
             if np.sum(np.abs(corners[a] - corners[b]) > 0) == 1]
    ax.add_collection3d(Line3DCollection([to_plot(corners[[a, b]]) for a, b in edges],
                                         colors='0.35', linewidths=0.8))
    # light-sphere trail
    if len(traj) > 1:
        tr = to_plot(np.array(traj))
        ax.plot(tr[:, 0], tr[:, 1], tr[:, 2], color=LIGHT_COLOR, lw=1.2, alpha=0.7)

    ax.set_xlim(0, 4); ax.set_ylim(0, 4); ax.set_zlim(0, 8)
    ax.set_box_aspect((4, 4, 8), zoom=0.95)
    ax.view_init(elev=14, azim=-60 + 90 * i_frame / max(1, n_frames - 1))
    ax.set_axis_off()
    ax.set_proj_type('persp', focal_length=0.6)

    # ---- mid-plane fluid slice ------------------------------------------
    # u,v arrays are indexed (x, y); plot with y vertical
    im = ax2.pcolormesh(xc, yc, vf.T, cmap=CMAP, vmin=-FLIM, vmax=FLIM, shading='auto',
                        rasterized=True)
    s = 8
    ax2.quiver(xc[::s], yc[::s], uf[::s, ::s].T, vf[::s, ::s].T, color='k',
               scale=3, width=0.005, alpha=0.8)
    th = np.linspace(0, 2 * np.pi, 60)
    for x, r, rs in zip(X, R, rho):
        dz = x[2] - zmid
        if abs(dz) < r:
            rr = np.sqrt(r * r - dz * dz)
            light = abs(rs - 1.0) > 1e-12
            ax2.fill(x[0] + rr * np.cos(th), x[1] + rr * np.sin(th),
                     color=LIGHT_COLOR if light else '0.85', ec='k', lw=0.5,
                     alpha=1.0 if light else 0.85)
    ax2.set_xlim(0, 4); ax2.set_ylim(0, 8); ax2.set_aspect('equal')
    ax2.set_xlabel('x'); ax2.set_ylabel('y (up)')
    ax2.set_title(f'fluid v on mid-plane z = {zmid:.2f}', fontsize=10)
    cax = fig.add_axes([0.87, 0.25, 0.012, 0.5])
    fig.colorbar(im, cax=cax, label='fluid v')

    cax2 = fig.add_axes([0.05, 0.08, 0.16, 0.015])
    fig.colorbar(plt.cm.ScalarMappable(mcolors.Normalize(-VLIM, VLIM), CMAP),
                 cax=cax2, orientation='horizontal', label='neutral sphere v')

    big = int(np.argmax(np.abs(rho - 1.0)))
    fig.text(0.03, 0.95, 'Light sphere (orange, ρ/ρf = 0.9) rising through 200 neutral spheres',
             fontsize=12, weight='bold')
    fig.text(0.03, 0.91, f't = {t:6.2f}    light sphere: y = {X[big, 1]:.2f}, '
             f'v = {U[big, 1]:+.3f}    Re = 50, box 4×8×4', fontsize=10, family='monospace')
    fig.savefig(path)
    plt.close(fig)


def _job(args):
    draw(*args)
    return args[2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('run'); ap.add_argument('out')
    ap.add_argument('--every', type=int, default=1)
    ap.add_argument('--fps', type=int, default=20)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--frame', type=int)
    a = ap.parse_args()

    ks = index_list(a.run)[::a.every]
    big = None
    traj = []
    trajs = []
    for k in ks:
        with h5py.File(os.path.join(a.run, f'Particle_{k}.h5'), 'r') as h:
            if big is None:
                big = int(np.argmax(np.abs(h['mobile/rho_s'][:, 0] - 1.0)))
            traj.append(h['mobile/X'][big].copy())
        trajs.append(list(traj))

    if a.frame is not None:
        i = ks.index(a.frame)
        png = os.path.splitext(a.out)[0] + f'_frame{a.frame}.png'
        draw(a.run, a.frame, png, i, len(ks), trajs[i])
        print(png)
        return

    fdir = os.path.splitext(a.out)[0] + '_frames'
    os.makedirs(fdir, exist_ok=True)
    jobs = [(a.run, k, os.path.join(fdir, f'f{i:04d}.png'), i, len(ks), trajs[i])
            for i, k in enumerate(ks)]
    with Pool(a.workers) as p:
        for n, _ in enumerate(p.imap(_job, jobs), 1):
            if n % 25 == 0:
                print(f'{n}/{len(jobs)} frames', flush=True)

    import imageio_ffmpeg
    import subprocess
    ff = imageio_ffmpeg.get_ffmpeg_exe()
    subprocess.run([ff, '-y', '-loglevel', 'error', '-framerate', str(a.fps),
                    '-i', os.path.join(fdir, 'f%04d.png'), '-c:v', 'libx264',
                    '-pix_fmt', 'yuv420p', '-crf', '18', a.out], check=True)
    print(a.out)


if __name__ == '__main__':
    main()
