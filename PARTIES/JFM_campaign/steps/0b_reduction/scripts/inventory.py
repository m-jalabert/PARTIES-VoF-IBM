#!/usr/bin/env python3
"""Inventory of a run directory: name -> (inode, size, mtime_ns, symlink target).

    python inventory.py <run_dir> <out.json>
    python inventory.py --compare a.json b.json   # exit 1 on any difference

Used by 0b (C6) to prove that moving the raw runs into JFM_campaign was a
pure rename (same inodes, sizes, mtimes) and that the reduction never
modified a raw file.
"""
import json
import os
import sys


def inventory(root):
    out = {}
    for dp, dn, fn in os.walk(root):
        for n in sorted(fn + [d for d in dn if os.path.islink(os.path.join(dp, d))]):
            p = os.path.join(dp, n)
            s = os.lstat(p)
            out[os.path.relpath(p, root)] = [s.st_ino, s.st_size, s.st_mtime_ns,
                                             os.readlink(p) if os.path.islink(p) else None]
    return out


if __name__ == '__main__':
    if sys.argv[1] == '--compare':
        a, b = (json.load(open(f)) for f in sys.argv[2:4])
        diff = sorted(set(a) ^ set(b)) + [k for k in a if k in b and a[k] != b[k]]
        print(f'{len(a)} vs {len(b)} entries, {len(diff)} differences')
        for k in diff[:20]:
            print('  ', k, a.get(k), b.get(k))
        sys.exit(1 if diff else 0)
    inv = inventory(sys.argv[1])
    json.dump(inv, open(sys.argv[2], 'w'), indent=0, sort_keys=True)
    print(f'{len(inv)} entries, {sum(v[1] for v in inv.values()) / 1e9:.1f} GB')
