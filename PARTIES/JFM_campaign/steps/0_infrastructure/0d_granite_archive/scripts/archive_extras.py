#!/usr/bin/env python3
"""0d, user decision 2026-12-08: archive the frozen build and the P1b archive_control on Granite.

Both are small folders (not runs), so each goes as ONE pax tar + MANIFEST.json + SHA256SUMS,
with the same three layers as tools/jfm_archive.py: external SHA256 on every object, Globus
SHA256 verification (no --sync-level), recall of the tar and a member-by-member check
against the source.

    python archive_extras.py plan | submit | verify
"""
import hashlib
import json
import os
import subprocess
import sys
import tarfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[4] / 'tools'))
from jfm_archive import ANVIL, GRANITE_EP, sha256, globus, now, inventory  # noqa: E402
import registry  # noqa: E402

ITEMS = {
    'build_jfm_v6': (Path(registry.PROJECT) / 'builds/build_jfm_v6',
                     f'{registry.GRANITE}/builds/build_jfm_v6'),
    'p1b_archive_control': (Path('/anvil/projects/x-phy250167/NASA-JPL/ECCO_StageB3/P1_Attempts/P1b_shelf/archive_control'),
                            f'{registry.GRANITE}/steps/0_infrastructure/0b_reduction/raw/p1b_archive_control'),
}
WORK = Path(registry.SCRATCH) / 'steps/0_infrastructure/0d_granite_archive/work/extras'
STATE = WORK / 'state.json'


def plan():
    st = {}
    for name, (src, dst) in ITEMS.items():
        w = WORK / name
        w.mkdir(parents=True, exist_ok=True)
        inv = inventory(src)
        files = sorted(r for r, e in inv.items() if e['kind'] == 'file')
        sums = {r: sha256(src / r) for r in files}
        tarp = w / f'{name}.tar'
        with tarfile.open(tarp, 'w', format=tarfile.PAX_FORMAT) as tf:
            tf.add(src, arcname=name)           # whole tree, symlinks kept as links
        man = dict(name=name, source=str(src), granite=f'{GRANITE_EP}:{dst}', created_utc=now(),
                   tool='steps/0_infrastructure/0d_granite_archive/scripts/archive_extras.py',
                   tar=dict(file=tarp.name, sha256=sha256(tarp), size=tarp.stat().st_size),
                   entries={r: dict(e, **({'sha256': sums[r]} if r in sums else {})) for r, e in inv.items()})
        (w / 'MANIFEST.json').write_text(json.dumps(man, indent=1))
        (w / 'SHA256SUMS').write_text(''.join(f'{sums[r]}  {name}/{r}\n' for r in files)
                                      + f"{man['tar']['sha256']}  {tarp.name}\n")
        st[name] = dict(src=str(src), dst=dst, files=len(files), entries=len(inv),
                        bytes=sum(inv[r]['size'] for r in files), tar_sha256=man['tar']['sha256'])
        print(name, len(files), 'files', st[name]['bytes'], 'B', tarp.stat().st_size, 'B tar')
    STATE.write_text(json.dumps(st, indent=1))


def submit():
    st = json.loads(STATE.read_text())
    lines = []
    for name, s in st.items():
        w = WORK / name
        for f in (f'{name}.tar', 'MANIFEST.json', 'SHA256SUMS'):
            s.setdefault('sha', {})[f] = sha256(w / f)
            lines.append(f"--external-checksum {s['sha'][f]} {w / f} {s['dst']}/{f}")
    (WORK / 'batch.txt').write_text('\n'.join(lines) + '\n')
    res = globus('transfer', ANVIL, GRANITE_EP, '--batch', str(WORK / 'batch.txt'),
                 '--label', 'JFM archive build + p1b archive_control', '--verify-checksum',
                 '--checksum-algorithm', 'SHA256', '--preserve-mtime', '--fail-on-quota-errors',
                 '--notify', 'failed,inactive')
    for s in st.values():
        s['task'] = res['task_id']
    STATE.write_text(json.dumps(st, indent=1))
    print('task', res['task_id'])


def verify():
    st = json.loads(STATE.read_text())
    tid = next(iter(st.values()))['task']
    subprocess.run(['globus', 'task', 'wait', tid, '--timeout', '600'], capture_output=True)
    info = globus('task', 'show', tid)
    assert info['status'] == 'SUCCEEDED', info['status']
    succ = {d['destination_path']: d for d in globus('task', 'show', tid, '--successful-transfers')['DATA']}
    rec_lines = []
    for name, s in st.items():
        for f, h in s['sha'].items():
            d = succ[f"{s['dst']}/{f}"]
            assert d['checksum_algorithm'] == 'SHA256' and d['checksum'] == h, (name, f)
        listing = {e['name'] for e in globus('ls', f"{GRANITE_EP}:{s['dst']}")['DATA']}
        assert listing == set(s['sha']), (name, listing)
        (WORK / 'recall').mkdir(exist_ok=True)
        rec_lines.append(f"{s['dst']}/{name}.tar {WORK / 'recall' / (name + '.tar')}")
    (WORK / 'recall_batch.txt').write_text('\n'.join(rec_lines) + '\n')
    r = globus('transfer', GRANITE_EP, ANVIL, '--batch', str(WORK / 'recall_batch.txt'),
               '--label', 'JFM recall build + p1b archive_control', '--verify-checksum',
               '--checksum-algorithm', 'SHA256')
    subprocess.run(['globus', 'task', 'wait', r['task_id'], '--timeout', '900'], capture_output=True)
    assert globus('task', 'show', r['task_id'])['status'] == 'SUCCEEDED'
    for name, s in st.items():
        tarp = WORK / 'recall' / f'{name}.tar'
        assert sha256(tarp) == s['tar_sha256'], name
        man = json.loads((WORK / name / 'MANIFEST.json').read_text())
        n = 0
        with tarfile.open(tarp) as tf:
            for m in tf.getmembers():
                rel = m.name[len(name) + 1:]
                if not rel:
                    continue
                e = man['entries'][rel]
                if m.isfile():
                    assert hashlib.sha256(tf.extractfile(m).read()).hexdigest() == e['sha256'], rel
                elif m.issym():
                    assert m.linkname == e['target'], rel
                n += 1
        assert n == len(man['entries']), (name, n, len(man['entries']))
        assert inventory(Path(s['src'])) == {k: {kk: vv for kk, vv in v.items() if kk != 'sha256'}
                                             for k, v in man['entries'].items()}, f'{name}: source changed'
        s.update(recall_task=r['task_id'], recall_members=n, verified_utc=now())
        os.remove(tarp)
        print(f"{name}: layer 2 + recall OK ({n} members), source unchanged")
    STATE.write_text(json.dumps(st, indent=1))


if __name__ == '__main__':
    dict(plan=plan, submit=submit, verify=verify)[sys.argv[1]]()
