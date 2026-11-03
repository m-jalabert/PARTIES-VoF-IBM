#!/usr/bin/env python3
"""Stage the organized study in the flat layout expected by its batch jobs.

Copies existing inputs, analysis scripts and launchers into a new scratch
directory. Does not regenerate decks, overwrite an existing stage or submit.
The bounded/resume Yang launchers retain their recorded stage/run guards.
"""
import argparse
import hashlib
import json
import shutil
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, required=True)
    a = p.parse_args(); root = Path(__file__).resolve().parents[1]
    out = a.out.resolve()
    if out.exists(): p.error('Choose a new stage directory; existing stages are preserved.')
    if root == out or root in out.parents: p.error('Stage outside the study source folder.')
    shutil.copytree(root / 'inputs', out)
    for folder, pattern in (('scripts', '*.py'), ('jobs', '*.sh')):
        for f in (root / folder).glob(pattern): shutil.copy2(f, out / f.name)
    records = {str(f.relative_to(out)): hashlib.sha256(f.read_bytes()).hexdigest()
               for f in sorted(out.rglob('*')) if f.is_file()}
    (out / 'stage_manifest.json').write_text(json.dumps(records, indent=2) + '\n')
    print(f'Staged {len(records)} files in {out}; no job submitted.')


if __name__ == '__main__':
    main()
