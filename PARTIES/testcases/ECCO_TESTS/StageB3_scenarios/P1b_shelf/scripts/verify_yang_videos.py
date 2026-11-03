#!/usr/bin/env python3
"""Check all repaired-Yang MP4s, including complete decoding and provenance.

python verify_yang_videos.py --out VIDEO_DIRECTORY
Requires imageio-ffmpeg. Does not read or change simulation outputs.
"""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import imageio_ffmpeg

MOVIES = {'2d': 'P1b_Yang_24_2D_midplane.mp4',
          'closeup': 'P1b_Yang_24_2D_grain_closeup.mp4',
          '3d': 'P1b_Yang_24_3D_meltwater.mp4'}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--out', type=Path, required=True)
    args = p.parse_args()
    results = {}
    for mode, name in MOVIES.items():
        movie = args.out / name
        manifest = json.loads((args.out / (mode + '_manifest.json')).read_text())
        assert hashlib.sha256(movie.read_bytes()).hexdigest() == manifest['movie_sha256'], name
        frames = imageio_ffmpeg.read_frames(str(movie))
        metadata = next(frames)
        frames.close()
        assert tuple(metadata['size']) == (1920, 1080), metadata
        assert abs(metadata['fps'] - manifest['fps']) < .01, metadata
        assert abs(metadata['duration'] - manifest['intended_movie_seconds']) < .2, metadata
        assert metadata['codec'] == 'h264', metadata
        proc = subprocess.run([imageio_ffmpeg.get_ffmpeg_exe(), '-hide_banner', '-v', 'error',
                               '-threads', '2', '-i', str(movie), '-map', '0:v:0',
                               '-progress', 'pipe:1', '-f', 'null', '-'],
                              check=True, capture_output=True, text=True)
        assert not proc.stderr.strip(), proc.stderr
        final_count = int([v.split('=', 1)[1] for v in proc.stdout.splitlines() if v.startswith('frame=')][-1])
        assert abs(final_count / metadata['fps'] - metadata['duration']) < .1
        results[mode] = dict(movie=name, bytes=movie.stat().st_size, source_frames=len(manifest['source_frames']),
                             decoded_frames=final_count, complete_decode=True, metadata=metadata,
                             movie_sha256=manifest['movie_sha256'])
        print(f'{name}: {final_count} decoded frames, {metadata["duration"]:.2f} s, 1920×1080', flush=True)
    (args.out / 'video_validation.json').write_text(json.dumps(results, indent=2)+'\n')


if __name__ == '__main__':
    main()
