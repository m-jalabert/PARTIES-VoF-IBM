"""Verify complete full-domain movie outputs and their saved-state coverage."""
from pathlib import Path
import hashlib
import json
import re
import subprocess
import sys
import numpy as np
import imageio_ffmpeg
from PIL import Image

media=Path(sys.argv[1])
manifest=json.loads((media/'full_domain_manifest.json').read_text())
work=Path(manifest['frames_folder'])
stats=json.loads((work/'render_stats.json').read_text())
assert sorted(s['index'] for s in stats)==list(range(84))
for k in ('24','32'):
    frames=[p[k] for p in manifest['pairs']]
    assert len(frames)==84
    assert [Path(p['path']).name for p in frames]==[f'Data_{i}.h5' for i in range(84)]
    assert frames[0]['time']==0
    assert np.all(np.diff([p['time'] for p in frames])>0)
    assert 8.29<frames[-1]['time']<8.31

checks=[]
for kind,spec in manifest['specs'].items():
    paths=[work/kind/f'frame_{i:04d}.png' for i in range(84)]
    for path in paths:
        with Image.open(path) as im:
            assert im.size==(2560,1440)
            im.verify()
    ranges={k:[min(s['slice_ranges'][k][kind][0] for s in stats),
               max(s['slice_ranges'][k][kind][1] for s in stats)] for k in ('24','32')}
    for lo,hi in ranges.values():
        assert np.isfinite([lo,hi]).all()
        assert lo>=spec['limits'][0]-1e-4 and hi<=spec['limits'][1]+1e-4
    movie=media/spec['filename']
    expected=next(m for m in manifest['movies'] if m['file']==movie.name)
    assert hashlib.sha256(movie.read_bytes()).hexdigest()==expected['sha256']
    reader=imageio_ffmpeg.read_frames(str(movie))
    metadata=next(reader)
    assert metadata['size']==(2560,1440)
    assert metadata['fps']==30
    reader.close()
    # Decode the complete stream: treat every reported decode error as failure.
    result=subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(),'-v','error','-xerror','-threads','2',
        '-i',str(movie),'-map','0:v:0','-progress','pipe:1','-f','null','-'],
        capture_output=True,text=True,check=True)
    assert not result.stderr.strip(),result.stderr
    count=int(re.findall(r'^frame=(\d+)$',result.stdout,re.M)[-1])
    assert abs(count/30-expected['duration_seconds'])<.1
    checks.append(dict(kind=kind,file=movie.name,bytes=movie.stat().st_size,
        decoded_frames=count,duration_s=count/30,dimensions=metadata['size'],
        fps=metadata['fps'],full_decode='pass',png_frames=84,slice_ranges=ranges,
        sha256=expected['sha256']))
    print(json.dumps(checks[-1]),flush=True)
report=dict(status='pass',all_84_outputs_present=True,all_252_pngs_valid=True,
    max_time_offset_ms=manifest['max_time_offset_ms'],movies=checks,
    note='The range checks cover all displayed 2D liquid samples; 3D isosurfaces use fixed levels.')
out=media/'provenance/full_domain/verification.json'
out.parent.mkdir(parents=True,exist_ok=True)
out.write_text(json.dumps(report,indent=2)+'\n')
