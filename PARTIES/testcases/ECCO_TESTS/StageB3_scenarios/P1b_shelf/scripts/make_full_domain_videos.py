#!/usr/bin/env python3
"""Render three full-domain, time-paired 2D/3D movies from the completed cut pair.

No simulations are run. All 84 saved outputs are included. HDF5 fields are
read once per pair for all three movies. Rendering and temporary frames belong
in scratch; only finished movies, selected stills and provenance go in media.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time
from multiprocessing import get_context

os.environ.setdefault('MPLBACKEND', 'Agg')
os.environ.setdefault('VTK_DEFAULT_OPENGL_WINDOW', 'vtkEGLRenderWindow')
os.environ.setdefault('OMP_NUM_THREADS', '1')
os.environ.setdefault('LP_NUM_THREADS', '2')
import h5py
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.patches import Circle, Rectangle
from PIL import Image

BG = '#0b1622'
FG = '#edf3fa'
MUTED = '#a7b6c6'
GRID = '#33475c'
COL = {'24': '#3987e5', '32': '#ed793c'}
ROOT = Path('/anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf')
STUDY = Path(__file__).resolve().parent.parent
SPECS = {
    'salinity': dict(title='Salinity around the settling grain', label='Absolute Salinity [g/kg]',
        cmap='viridis', limits=(20., 35.), levels=(24., 28., 32.),
        legend='3D surfaces: 24, 28 and 32 g/kg',
        description='Liquid salinity; the background stratification is included.',
        filename='Cut_cells_full_domain_salinity.mp4'),
    'meltwater': dict(title='Meltwater carried by the settling grain', label='Meltwater tracer [%]',
        cmap='plasma', limits=(0., 40.), levels=(1., 5., 20.),
        legend='3D surfaces: 1%, 5% and 20% meltwater tracer',
        description='Total meltwater tracer, including the initial sublayer; no control subtraction.',
        filename='Cut_cells_full_domain_meltwater.mp4'),
    'flow': dict(title='Flow, settling and meltwater transport', label='Fluid speed [mm/s]',
        cmap='plasma', limits=(0., 20.), levels=(1., 5., 10.),
        legend='3D surfaces: 1, 5 and 10 mm/s',
        description='Arrows show flow direction where speed exceeds 0.05 mm/s.',
        filename='Cut_cells_full_domain_flow_settling.mp4'),
}
CTX = None
PLOTTER = None


def load_context():
    summary = json.loads((STUDY/'results/cut_pair_20261030/repair_summary.json').read_text())
    case = json.loads((Path(summary['runs']['24'])/'case.json').read_text())
    runs = {}
    for k, folder in summary['runs'].items():
        folder = Path(folder)
        mobile = np.loadtxt(folder/'mobile.dat', delimiter=',')
        frames = []
        for f in sorted(folder.glob('Data_*.h5'), key=lambda p: int(p.stem.split('_')[-1])):
            with h5py.File(f) as h:
                t = float(h['time'][0])
            xyz = [float(np.interp(t, mobile[:, 0], mobile[:, j])) for j in (2, 3, 4)]
            frames.append(dict(path=str(f), time=t, xyz=xyz, depth=20-xyz[1]))
        runs[k] = dict(frames=frames, mobile=mobile)
    assert len(runs['24']['frames']) == len(runs['32']['frames']) == 84
    pairs = [{k: runs[k]['frames'][i] for k in ('24', '32')} for i in range(84)]
    tr = np.loadtxt(STUDY/'results/cut_pair_20261030/repair_matched_fluid_below_8d.csv',
                   delimiter=',', skiprows=1)
    return dict(runs=runs, pairs=pairs, tref=case['scaling']['t_ref_s'],
                uref=case['scaling']['U_ref_m_s']*1000, transport=tr)


def initialize(context):
    global CTX
    CTX = context
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 11,
        'figure.facecolor': BG, 'axes.facecolor': BG, 'text.color': FG,
        'axes.labelcolor': MUTED, 'xtick.color': MUTED, 'ytick.color': MUTED,
        'axes.edgecolor': GRID, 'axes.spines.top': False, 'axes.spines.right': False,
        'legend.frameon': False})


def read_fields(frame):
    """Native central slice and stride-2 full-volume fields, no spatial crop."""
    with h5py.File(frame['path']) as f:
        axes = [f['grid/'+a][...].ravel()[:-1] for a in ('zc', 'yc', 'xc')]
        nz, ny, nx = [len(a) for a in axes]
        kk = (nz-1)//2
        slices = (slice(0,nz,2), slice(0,ny,2), slice(0,nx,2))
        small_axes = [a[::2] for a in axes]
        two, three = {}, {}
        for key, name, factor in [('salinity','Conc/1',34.85), ('meltwater','Conc/2',100.),
                                  ('liquid','VOF/C_L',1.), ('solid','VOF/C_S',1.)]:
            two[key] = np.asarray(f[name][kk,:ny,:nx], dtype=np.float32)*factor
            three[key] = np.asarray(f[name][slices], dtype=np.float32)*factor
        # Cell-centred velocity from its staggered component, before magnitude.
        v3, v2 = {}, {}
        for component, ax in [('u',2), ('v',1), ('w',0)]:
            shifted = list(slices)
            n = (nz,ny,nx)[ax]
            shifted[ax] = slice(1,n+1,2)
            v3[component] = .5*(np.asarray(f[component][slices],dtype=np.float32)
                + np.asarray(f[component][tuple(shifted)],dtype=np.float32))*CTX['uref']
            if component == 'u':
                b = f[component][kk,:ny,1:nx+1]
            elif component == 'v':
                b = f[component][kk,1:ny+1,:nx]
            else:
                b = f[component][kk+1,:ny,:nx]
            v2[component] = .5*(np.asarray(f[component][kk,:ny,:nx],dtype=np.float32)
                + np.asarray(b,dtype=np.float32))*CTX['uref']
        two['flow'] = np.sqrt(sum(a*a for a in v2.values()))
        three['flow'] = np.sqrt(sum(a*a for a in v3.values()))
        two['u'], two['down'] = v2['u'], -v2['v']
        for block in (two,three):
            block['ice'] = np.where(block['solid'] < .05,
                np.clip(1-block['liquid']-block['solid'],0,1),0)
            block['valid'] = (block['solid'] < .05) & (block['ice'] < .5)
    return dict(two=two, three=three, axes=axes, small_axes=small_axes)


def scene3d(data, frame, kind):
    import pyvista as pv
    global PLOTTER
    if PLOTTER is None:
        PLOTTER = pv.Plotter(off_screen=True, window_size=(1250,600))
        PLOTTER.set_background(BG)
        PLOTTER.enable_anti_aliasing('ssaa')
    p = PLOTTER
    p.clear()
    spec = SPECS[kind]
    z, y, x = data['small_axes']
    # VTK coordinates: (downward depth, transverse x, transverse z).
    grid = pv.RectilinearGrid(20-y[::-1], x, z)
    block = data['three']
    gx,gy,gz = frame['xyz']
    grain_centre = np.array([20-gy,gx,gz])

    def outside_grain(mesh):
        # The display sample is coarser than the solver grid. Clip interpolated
        # surfaces to the geometric sphere too, to avoid surface/sphere
        # intersections caused by the sampled support mask.
        if mesh.n_points:
            mesh.point_data['grain_clearance'] = np.linalg.norm(mesh.points-grain_centre,axis=1)-.515
            mesh = mesh.clip_scalar(scalars='grain_clearance',value=0,invert=False)
        return mesh

    for key in (kind,'valid','ice'):
        a = block[key].astype(np.float32)
        grid.point_data[key] = a.transpose(1,2,0)[::-1].ravel(order='F')
    cmap = matplotlib.colormaps[spec['cmap']]
    norm = Normalize(*spec['limits'])
    for lev, opacity in zip(spec['levels'], (.35,.45,.60)):
        if float(block[kind].min()) < lev < float(block[kind].max()):
            surf = grid.contour([lev], scalars=kind)
            if surf.n_points:
                surf = surf.threshold(.5, scalars='valid').extract_surface(algorithm='dataset_surface')
                surf = outside_grain(surf)
                if surf.n_points:
                    p.add_mesh(surf, color=cmap(norm(lev))[:3], opacity=opacity,
                        smooth_shading=True, ambient=.55, diffuse=.45, show_scalar_bar=False)
    # A transparent central sheet provides a continuous concentration context.
    sheet = grid.slice(normal=(0,0,1), origin=(9,4,4))
    sheet = sheet.threshold(.5, scalars='valid')
    sheet = outside_grain(sheet)
    p.add_mesh(sheet, scalars=kind, cmap=spec['cmap'], clim=spec['limits'],
        opacity=.20, lighting=False, show_scalar_bar=False)
    ice_surface = grid.contour([.5], scalars='ice')
    if ice_surface.n_points:
        p.add_mesh(ice_surface, color='#9ec4de', opacity=.5, show_scalar_bar=False)
    p.add_mesh(pv.Box(bounds=(-2,0,0,8,0,8)), color='#587b94', opacity=.10)
    p.add_mesh(pv.Box(bounds=(-2,20,0,8,0,8)), style='wireframe', color='#718599',
               opacity=.65, line_width=1)
    sphere = pv.Sphere(radius=.5, center=(20-gy,gx,gz), theta_resolution=48, phi_resolution=32)
    p.add_mesh(sphere, color='#fff8ea', ambient=.5, diffuse=.5)
    # Tick labels include the complete ice and water extents.
    points = np.array([(d,-.35,-.45) for d in (-2,0,4,8,12,16,20)])
    p.add_point_labels(points, [str(d) for d in (-2,0,4,8,12,16,20)],
        font_size=14, text_color=MUTED, show_points=False, shape_opacity=0,
        always_visible=True)
    # Oblique view exposes the transverse extent; view-up has no depth
    # component, so the physical depth axis stays exactly horizontal.
    p.camera_position = [(26,-26,24), (9,4,4), (0,20,30)]
    p.enable_parallel_projection()
    p.camera.parallel_scale = 6.4
    return p.screenshot(return_img=True)


def plot2d(ax, data, frame, kind):
    spec = SPECS[kind]
    z,y,x = data['axes']
    b = data['two']
    a = np.where(b['valid'],b[kind],np.nan)
    im = ax.pcolormesh(20-y,x,a.T,cmap=spec['cmap'],vmin=spec['limits'][0],
                      vmax=spec['limits'][1],shading='nearest',rasterized=True)
    ax.contourf(20-y,x,b['ice'].T,levels=[.5,1.00001],colors=['#49657b'])
    ax.contour(20-y,x,b['ice'].T,levels=[.5],colors=['#c4e0f2'],linewidths=.7)
    ax.axvline(0,color='#b9c7d3',ls=':',lw=.6)
    if kind == 'flow':
        stride = max(1,round(.75/(x[1]-x[0])))
        ss = (slice(None,None,stride),slice(None,None,stride))
        speed = b['flow'][ss]
        ok = b['valid'][ss] & (speed>.05)
        down = np.where(ok,b['down'][ss]/np.maximum(speed,1e-8),np.nan)
        side = np.where(ok,b['u'][ss]/np.maximum(speed,1e-8),np.nan)
        ax.quiver(20-y[::stride],x[::stride],down.T,side.T,color='#e4f2ff',
                  angles='xy',scale_units='xy',scale=2.8,width=.0025,headwidth=3)
        ax.axvline(8,color='#b9c7d3',ls='--',lw=.6)
    gx,gy,gz = frame['xyz']
    ax.add_patch(Circle((20-gy,gx),.5,fc='#fff8ea',ec='#112238',lw=1.1,zorder=10))
    ax.text(-1,4,'ICE',color='#d6e4ed',rotation=90,ha='center',va='center',fontsize=10)
    ax.set(xlim=(-2,20),ylim=(0,8),aspect='equal',xticks=(-2,0,4,8,12,16,20),
           yticks=(0,2,4,6,8),xlabel='Depth below initial ice base / d',ylabel='x / d')
    ax.tick_params(labelsize=9)
    return im


def charts(fig,pair):
    now = pair['32']['time']*CTX['tref']*1000
    for which, left in [('speed',.075),('transport',.565)]:
        ax = fig.add_axes([left,.072,.36,.095])
        for col,k in enumerate(('24','32'),1):
            mobile = CTX['runs'][k]['mobile']
            if which == 'speed':
                xx = mobile[:,0]*CTX['tref']*1000
                yy = -mobile[:,6]*CTX['uref']
            else:
                tr=CTX['transport']
                xx=np.interp(tr[:,0],20-mobile[:,3],mobile[:,0])*CTX['tref']*1000
                yy=tr[:,col]
            tnow=pair[k]['time']*CTX['tref']*1000
            keep=xx<=tnow
            ax.plot(xx,yy,color=COL[k],lw=1,alpha=.16)
            ax.plot(xx[keep],yy[keep],color=COL[k],lw=1.7,label=f'{k}/d')
            if tnow>=xx[0]:
                ax.plot(tnow,np.interp(tnow,xx,yy),'o',color=COL[k],ms=3)
        ax.axvline(now,color=MUTED,lw=.5,alpha=.4)
        ax.set_xlim(0,228)
        ax.set_xlabel('Physical time [ms]',fontsize=9,labelpad=1)
        ax.set_ylim((0,18) if which=='speed' else (-.005,.24))
        ax.set_ylabel('mm/s' if which=='speed' else 'Grain volumes',fontsize=9)
        ax.set_title('Grain settling speed' if which=='speed' else 'Excess meltwater below 8d',
                     fontsize=11,loc='left',pad=6)
        ax.tick_params(labelsize=8)
        ax.grid(color=GRID,lw=.4,alpha=.7)
        if which=='speed': ax.legend(loc='lower right',ncol=2,fontsize=8,labelcolor=FG)


def compose(kind,pair,data,scenes,path):
    spec=SPECS[kind]
    fig=plt.figure(figsize=(16,9),dpi=160)
    fig.text(.045,.963,'CUT-CELL PAIR  /  FULL DOMAIN',fontsize=11,color=MUTED,weight='bold')
    fig.text(.045,.926,spec['title'],fontsize=23,weight='bold')
    fig.text(.955,.962,'d = 0.20 mm  |  depth increases to the right',ha='right',fontsize=11,color=MUTED)
    fig.text(.955,.928,f"Saved output {pair['index']+1:02d} / 84",ha='right',fontsize=12,color=MUTED)
    bottoms=(.565,.245) if kind=='flow' else (.55,.19)
    heights=(.235 if kind=='flow' else .265)
    for k,bottom in zip(('24','32'),bottoms):
        rowlabel=bottom+heights+.025
        frame=pair[k]
        fig.text(.045,rowlabel,f'{k} CELLS / DIAMETER',color=COL[k],weight='bold',fontsize=12)
        fig.text(.955,rowlabel,f"t = {frame['time']*CTX['tref']*1000:6.2f} ms   |   centre depth = {frame['depth']:.2f} d",
                 ha='right',fontsize=11,color=MUTED)
        ax=fig.add_axes([.06,bottom,.41,heights])
        im=plot2d(ax,data[k],frame,kind)
        if kind=='flow' and k=='32':
            ax.set_xlabel('')
        ax.set_title('2D  |  complete central slice',loc='left',fontsize=10,color=MUTED,pad=5)
        ax3=fig.add_axes([.525,bottom-.01,.44,heights+.015])
        ax3.imshow(scenes[k]); ax3.set_axis_off()
        ax3.set_title('3D  |  complete box and scalar surfaces',loc='left',fontsize=10,color=MUTED,pad=5)
    cax=fig.add_axes([.505,.56,.008,.23])
    cb=fig.colorbar(im,cax=cax)
    cb.ax.tick_params(labelsize=8)
    cb.ax.set_title(spec['label'],fontsize=9,pad=12)
    if kind=='flow':
        charts(fig,pair)
        fig.text(.045,.204,spec['description'],fontsize=9,color=MUTED)
        fig.text(.955,.204,spec['legend'],fontsize=9,color=MUTED,ha='right')
    else:
        fig.text(.045,.105,spec['description'],fontsize=11,color=MUTED)
        fig.text(.045,.075,spec['legend']+'; transparent sheet = central plane.',fontsize=10,color=MUTED)
        fig.text(.955,.075,'White sphere: grain  |  grey region: ice',ha='right',fontsize=10,color=MUTED)
    fig.text(.045,.023,'Full box: 8d × 22d × 8d = 1.6 × 4.4 × 1.6 mm  |  periodic in x and z',
             fontsize=9,color=MUTED)
    fig.text(.955,.023,'Release to final saved state  |  0–227 ms  |  fixed colour scales',ha='right',fontsize=9,color=MUTED)
    fig.savefig(path,facecolor=BG)
    plt.close(fig)


def render(job):
    index,folder=job
    start=time.monotonic()
    pair=dict(CTX['pairs'][index],index=index)
    data={k:read_fields(pair[k]) for k in ('24','32')}
    stats={k:{kind:[float(data[k]['two'][kind][data[k]['two']['valid']].min()),
                         float(data[k]['two'][kind][data[k]['two']['valid']].max())]
              for kind in SPECS} for k in ('24','32')}
    for kind in SPECS:
        scenes={k:scene3d(data[k],pair[k],kind) for k in ('24','32')}
        compose(kind,pair,data,scenes,Path(folder)/kind/f'frame_{index:04d}.png')
    return dict(index=index,seconds=round(time.monotonic()-start,2),slice_ranges=stats)


def encode(kind,folder,out,slowdown):
    import imageio_ffmpeg
    times=np.array([p['32']['time'] for p in CTX['pairs']])*CTX['tref']
    durations=np.r_[np.diff(times)*slowdown,3.]
    durations[0]+=1.5
    lines=[]
    for i,d in enumerate(durations):
        lines.extend([f"file 'frame_{i:04d}.png'",f'duration {d:.10f}'])
    lines.append("file 'frame_0083.png'")
    listing=folder/kind/'frames.txt'; listing.write_text('\n'.join(lines)+'\n')
    dest=out/SPECS[kind]['filename']
    subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(),'-y','-loglevel','error','-f','concat','-safe','0',
        '-i',str(listing),'-vf','fps=30','-c:v','libx264','-threads','2','-preset','medium',
        '-crf','17','-pix_fmt','yuv420p','-movflags','+faststart','-t',str(durations.sum()),str(dest)],check=True)
    return dict(file=dest.name,sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),
                duration_seconds=float(durations.sum()),frames=84,fps=30,resolution=[2560,1440])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--work',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--preview',type=int,nargs='+')
    p.add_argument('--procs',type=int,default=2)
    p.add_argument('--slowdown',type=float,default=180)
    p.add_argument('--encode-only',action='store_true')
    args=p.parse_args()
    context=load_context(); initialize(context)
    args.work.mkdir(parents=True,exist_ok=True); args.out.mkdir(parents=True,exist_ok=True)
    for kind in SPECS: (args.work/kind).mkdir(exist_ok=True)
    indices=args.preview if args.preview is not None else list(range(84))
    stats=[]
    if not args.encode_only:
        jobs=[(i,str(args.work)) for i in indices]
        with get_context('spawn').Pool(args.procs,initializer=initialize,initargs=(context,)) as pool:
            for result in pool.imap_unordered(render,jobs,chunksize=1):
                stats.append(result)
                print(json.dumps(result),flush=True)
        (args.work/'render_stats.json').write_text(json.dumps(stats,indent=2)+'\n')
    if args.preview is not None: return
    movies=[]
    for kind in SPECS:
        movie=encode(kind,args.work,args.out,args.slowdown); movies.append(movie)
        print('ENCODED',json.dumps(movie),flush=True)
    manifest=dict(created='2026-11-18',movies=movies,specs=SPECS,pairs=context['pairs'],
        pairing='Each saved index in both runs, 0 through 83; no saved output omitted or repeated.',
        max_time_offset_ms=max(abs(p['24']['time']-p['32']['time'])*context['tref']*1000 for p in context['pairs']),
        domain=dict(x=[0,8],y=[0,22],z=[0,8],display_depth=[-2,20]),
        representation='Full native central slices; full-volume stride-2 contours and translucent central sheet.',
        three_d_stride=2,source_script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        t_ref_s=context['tref'],u_ref_mm_s=context['uref'],slowdown=args.slowdown,
        frames_folder=str(args.work),warnings=['3D isosurfaces show selected levels, not all fluid.',
        'Salinity and meltwater are absolute fields, not control-subtracted.',
        'The diagnostic transport curve uses the existing scored grain-depth interval (from 2d).'])
    (args.out/'full_domain_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':
    main()
