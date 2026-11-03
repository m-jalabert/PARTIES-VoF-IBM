#!/usr/bin/env python3
"""Verify paired-source provenance, MP4 metadata and complete decoding."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import h5py
import imageio_ffmpeg


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args(); results = {}
    for mode in ('2d', '3d'):
        movie = a.out / f'Yang_refinement_24_vs_32_{mode.upper()}.mp4'
        manifest = json.loads((a.out / f'{mode}_manifest.json').read_text())
        assert hashlib.sha256(movie.read_bytes()).hexdigest() == manifest['movie_sha256']
        assert len(manifest['frames']) == 84 and manifest['max_pair_depth_difference_d'] < .15
        for pair in manifest['frames']:
            for k in ('24', '32'):
                with h5py.File(pair[k]['path']) as f: assert abs(float(f['time'][0]) - pair[k]['t']) < 1e-12
        reader = imageio_ffmpeg.read_frames(str(movie)); meta = next(reader); reader.close()
        assert tuple(meta['size']) == (1920, 1080) and abs(meta['fps'] - 30) < .01
        assert 'h264' in meta['codec'] and abs(meta['duration'] - manifest['intended_seconds']) < .15
        decoded = subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(), '-v', 'error', '-i', str(movie),
            '-progress', 'pipe:1', '-f', 'null', '-'], capture_output=True, text=True, check=True)
        frames = int([v.split('=', 1)[1] for v in decoded.stdout.splitlines() if v.startswith('frame=')][-1])
        assert abs(frames / meta['fps'] - meta['duration']) < .1
        results[mode] = dict(movie=movie.name, complete_decode=True, metadata=meta,
            decoded_frames=frames, paired_saved_states=84,
            max_pair_depth_difference_d=manifest['max_pair_depth_difference_d'],
            sha256=manifest['movie_sha256'], bytes=movie.stat().st_size)
        print(f'{mode}: {meta["duration"]:.2f} s; {frames} frames; all sources and decoding verified.', flush=True)
    (a.out / 'video_validation.json').write_text(json.dumps(results, indent=2) + '\n')


if __name__ == '__main__':
    main()
