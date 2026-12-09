#!/usr/bin/env python3
"""Copy a finished run's raw output, in full, to NCSA Granite (sub-step 0d; PLAN §6.6-6.8).

    jfm_archive.py plan   <case|alias>... [--ref-sums SHA256SUMS]   # inventory, hashes, small.tar, MANIFEST
    jfm_archive.py submit <case|alias>...                           # one Globus task per run
    jfm_archive.py status [<case|alias>...]                         # poll Globus (never blocks)
    jfm_archive.py verify <case|alias> [--recall REL ...] [--wait S] # checksums + recall -> ARCHIVED_OK

Layout on Granite (hybrid, approved 2026-12-08 in 0d):
    <GRANITE>/steps/<N>_<step>/<id>_<slug>/raw/<case>_<jobid>/
        <every regular file >= 100 MB, as it is, same relative path>
        small.tar        all files < 100 MB + every symlink (pax, links kept as links)
        MANIFEST.json    every source entry: path, kind, size, mtime, sha256, where it lives
        SHA256SUMS       sha256sum -c compatible for the run restored (+ small.tar)

Verification (all three must pass before ARCHIVED_OK is written):
  1. source: large files carry --external-checksum (sha256 from --ref-sums, or computed here),
     so Globus refuses any file that differs; small files are re-hashed against the reference;
  2. transfer: --verify-checksum with SHA256; the per-file destination sha256 Globus records
     is compared with MANIFEST;
  3. recall: chosen objects are copied back to scratch and re-hashed (small.tar member by member).

Runs on a login node (Globus does the transfer: 0 SU). Paths come only from registry.find().
It refuses a run without REDUCED_OK (unless --before-reduced-ok and a reduced MANIFEST exist)
and never deletes anything on any tier.
State of each run: <scratch work>/<case>_<jobid>/state.json.
"""
import argparse
import csv
import hashlib
import json
import os
import stat
import subprocess
import sys
import tarfile
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import registry  # noqa: E402

ANVIL = 'c42f0096-2d87-42f9-8e6a-edd08f2e1834'      # "ACCESS Anvil"
GRANITE_EP = 'a6444820-30dd-4cf0-bb6b-4b2acc0bf62d'  # "NCSA Granite"
LARGE = 100 * 1000 ** 2                              # bytes; below this a file goes into small.tar
WORK = Path(registry.SCRATCH) / 'steps/0_infrastructure/0d_granite_archive/work/archive'
HASH_WORKERS = 8


def now():
    return datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')


def sha256(path, bufsize=16 << 20):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        while chunk := fh.read(bufsize):
            h.update(chunk)
    return h.hexdigest()


def globus(*args, json_out=True):
    cmd = ['globus', *args] + (['-F', 'json'] if json_out else [])
    p = subprocess.run(cmd, capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd)}\n{p.stdout}\n{p.stderr}")
    return json.loads(p.stdout) if json_out else p.stdout


# ---------------------------------------------------------------- run lookup
def resolve(case):
    rs = registry.find(case)
    if not rs:
        sys.exit(f'{case}: not in the registry')
    r = rs[0]
    name = f"{r['case']}_{r['jobid']}"
    src = Path(r['paths']['scratch'])
    red = Path(r['paths']['reduced'])
    sub = next(registry.STEPS.glob(f"*/{r['substep']}_*")).relative_to(registry.STEPS)
    dst = f"{registry.GRANITE}/steps/{sub}/raw/{name}"
    return dict(row=r, name=name, src=src, reduced=red, dst=dst, work=WORK / name)


def load_state(run):
    f = run['work'] / 'state.json'
    return json.loads(f.read_text()) if f.exists() else {}


def save_state(run, st):
    run['work'].mkdir(parents=True, exist_ok=True)
    tmp = run['work'] / 'state.json.tmp'
    tmp.write_text(json.dumps(st, indent=1))
    tmp.replace(run['work'] / 'state.json')


# ---------------------------------------------------------------- inventory
def inventory(root):
    """Every entry under root (lstat): files, symlinks, dirs."""
    out = {}
    for dirpath, dirnames, filenames in os.walk(root):
        for n in dirnames + filenames:
            p = Path(dirpath) / n
            s = p.lstat()
            rel = str(p.relative_to(root))
            kind = 'link' if stat.S_ISLNK(s.st_mode) else 'dir' if stat.S_ISDIR(s.st_mode) else \
                'file' if stat.S_ISREG(s.st_mode) else 'other'
            e = dict(kind=kind, size=s.st_size, mtime_ns=s.st_mtime_ns, ino=s.st_ino)
            if kind == 'link':
                e['target'] = os.readlink(p)
            out[rel] = e
    return out


def ref_sums(path, jobid):
    """sha256 of the run's files from an existing SHA256SUMS whose top folder ends with _<jobid>."""
    out = {}
    for line in Path(path).read_text().splitlines():
        h, p = line.split(None, 1)
        p = p.lstrip('*')
        top, _, rel = p.partition('/')
        if top.endswith(f'_{jobid}'):
            out[rel] = h
    return out


def cmd_plan(a):
    for case in a.cases:
        run = resolve(case)
        if not (run['reduced'] / 'REDUCED_OK').exists():
            # step 1 on: REDUCED_OK needs the archived sha256 (jfm_reduce.py --verify), so the archive
            # may come first when the reduced product exists (its MANIFEST was written by jfm_reduce.py)
            if not (a.before_reduced_ok and (run['reduced'] / 'MANIFEST.json').exists()):
                sys.exit(f"{run['name']}: no REDUCED_OK in {run['reduced']}; refusing (PLAN §6.6; "
                         "--before-reduced-ok if the reduced product exists)")
        st = load_state(run)
        if st.get('task'):
            sys.exit(f"{run['name']}: already submitted (task {st['task']}); plan is frozen")
        run['work'].mkdir(parents=True, exist_ok=True)
        inv = inventory(run['src'])
        (run['work'] / 'inventory_before.json').write_text(json.dumps(inv, indent=0))
        bad = [r for r, e in inv.items() if e['kind'] in ('other',)]
        if bad:
            sys.exit(f"{run['name']}: unsupported entries {bad[:5]}")
        files = sorted(r for r, e in inv.items() if e['kind'] == 'file')
        links = sorted(r for r, e in inv.items() if e['kind'] == 'link')
        large = [r for r in files if inv[r]['size'] >= LARGE]
        small = [r for r in files if inv[r]['size'] < LARGE]
        ref = ref_sums(a.ref_sums, run['row']['jobid']) if a.ref_sums else {}
        if ref:
            missing = [r for r in files if r not in ref]
            if missing:
                sys.exit(f"{run['name']}: {len(missing)} files have no reference sha256, e.g. {missing[:3]}")
        # small files are always hashed here; large ones only if there is no reference
        to_hash = small + ([] if ref else large)
        t0 = time.time()
        with ThreadPoolExecutor(HASH_WORKERS) as ex:
            got = dict(zip(to_hash, ex.map(lambda r: sha256(run['src'] / r), to_hash)))
        mism = [r for r in small if ref and got[r] != ref[r]]
        if mism:
            sys.exit(f"{run['name']}: small files differ from the reference: {mism}")
        sums = {r: (ref[r] if ref else got[r]) for r in files}
        # small.tar: pax, symlinks stored as links, names relative to the run folder
        tarp = run['work'] / 'small.tar'
        with tarfile.open(tarp, 'w', format=tarfile.PAX_FORMAT) as tf:
            for r in small + links:
                tf.add(run['src'] / r, arcname=r, recursive=False)
        # re-read the tar and check every member against the manifest
        with tarfile.open(tarp) as tf:
            for m in tf.getmembers():
                if m.issym():
                    assert m.linkname == inv[m.name]['target'], m.name
                else:
                    h = hashlib.sha256(tf.extractfile(m).read()).hexdigest()
                    assert h == sums[m.name] and m.size == inv[m.name]['size'], m.name
            assert sorted(tf.getnames()) == sorted(small + links)
        tar_sha = sha256(tarp)
        manifest = dict(
            run=run['name'], case=run['row']['case'], jobid=run['row']['jobid'],
            source=str(run['src']), granite=f"{GRANITE_EP}:{run['dst']}", created_utc=now(),
            tool='tools/jfm_archive.py', large_threshold_bytes=LARGE,
            reference=(str(a.ref_sums) if ref else 'computed by jfm_archive.py plan'),
            totals=dict(files=len(files), links=len(links), bytes=sum(inv[r]['size'] for r in files),
                        large_files=len(large), small_files=len(small),
                        granite_objects=len(large) + 3),
            small_tar=dict(sha256=tar_sha, size=tarp.stat().st_size, members=len(small) + len(links)),
            entries={r: dict(kind=inv[r]['kind'], size=inv[r]['size'], mtime_ns=inv[r]['mtime_ns'],
                             **({'target': inv[r]['target']} if inv[r]['kind'] == 'link' else
                                {'sha256': sums[r]}),
                             where=('object' if r in large else 'small.tar'))
                     for r in files + links})
        (run['work'] / 'MANIFEST.json').write_text(json.dumps(manifest, indent=1))
        (run['work'] / 'SHA256SUMS').write_text(
            ''.join(f'{sums[r]}  {r}\n' for r in files) + f'{tar_sha}  small.tar\n')
        st = dict(name=run['name'], planned_utc=now(), dst=run['dst'],
                  objects=len(large) + 3, bytes=manifest['totals']['bytes'])
        save_state(run, st)
        print(f"{run['name']}: {len(large)} large + {len(small)} small + {len(links)} links, "
              f"{manifest['totals']['bytes'] / 1e9:.3f} GB, small.tar {tarp.stat().st_size / 1e6:.1f} MB, "
              f"hashed {len(to_hash)} files in {time.time() - t0:.0f} s -> {run['work']}")


# ---------------------------------------------------------------- submit
def cmd_submit(a):
    for case in a.cases:
        run = resolve(case)
        st = load_state(run)
        if 'planned_utc' not in st:
            sys.exit(f"{run['name']}: run `plan` first")
        if st.get('task') and not a.again:
            print(f"{run['name']}: already submitted, task {st['task']} (--again to resend)")
            continue
        if st.get('task'):
            st.setdefault('earlier_tasks', []).append(st['task'])
            for k in ('verify', 'recall_task', 'recall_list'):
                st.pop(k, None)
        man = json.loads((run['work'] / 'MANIFEST.json').read_text())
        lines = [f"--external-checksum {e['sha256']} {run['src'] / r} {run['dst']}/{r}"
                 for r, e in man['entries'].items() if e['where'] == 'object']
        st['meta_sha256'] = {'small.tar': man['small_tar']['sha256'],
                             'MANIFEST.json': sha256(run['work'] / 'MANIFEST.json'),
                             'SHA256SUMS': sha256(run['work'] / 'SHA256SUMS')}
        for f, h in st['meta_sha256'].items():
            lines.append(f"--external-checksum {h} {run['work'] / f} {run['dst']}/{f}")
        batch = run['work'] / 'batch.txt'
        batch.write_text('\n'.join(lines) + '\n')
        res = globus('transfer', ANVIL, GRANITE_EP, '--batch', str(batch),
                     '--label', f"JFM archive {run['name']}"[:128],
                     '--verify-checksum', '--checksum-algorithm', 'SHA256',
                     # no --sync-level: with any sync level Granite records SHA1, not SHA256 (0d probe)
                     '--preserve-mtime', '--fail-on-quota-errors',
                     '--notify', 'failed,inactive')
        st.update(task=res['task_id'], submitted_utc=now())
        save_state(run, st)
        print(f"{run['name']}: task {res['task_id']} ({len(lines)} objects)")


# ---------------------------------------------------------------- status
def task_info(tid):
    d = globus('task', 'show', tid)
    return {k: d.get(k) for k in ('status', 'nice_status', 'files', 'files_transferred', 'files_skipped',
                                  'bytes_transferred', 'faults', 'effective_bytes_per_second',
                                  'request_time', 'completion_time', 'fatal_error')}


def cmd_status(a):
    names = [resolve(c)['name'] for c in a.cases] if a.cases else \
        sorted(p.name for p in WORK.iterdir() if (p / 'state.json').exists())
    for n in names:
        st = json.loads((WORK / n / 'state.json').read_text())
        for key in ('task', 'recall_task'):
            if st.get(key):
                i = task_info(st[key])
                gb = (i['bytes_transferred'] or 0) / 1e9
                rate = (i['effective_bytes_per_second'] or 0) / 1e6
                print(f"{n:24s} {key:11s} {i['status']:9s} {i['nice_status'] or '':16s} "
                      f"files {i['files_transferred']}/{i['files']}  {gb:8.1f} GB  {rate:6.0f} MB/s  "
                      f"faults {i['faults']}")
        if st.get('archived_ok'):
            print(f"{n:24s} ARCHIVED_OK {st['archived_ok']}")


# ---------------------------------------------------------------- verify
def update_registry(run, st, status):
    sub = next(registry.STEPS.glob(f"*/{run['row']['substep']}_*"))
    f = sub / 'runs.csv'
    with open(f) as fh:
        rows = list(csv.DictReader(fh))
        cols = list(rows[0])
    for r in rows:
        if r['case'] == run['row']['case'] and r['jobid'] == run['row']['jobid']:
            r.update(status=status, granite_path=run["dst"], globus_task=st['task'],
                     tar_parts=str(st['objects']), archived_bytes=str(st['bytes']))
            note = f"archived {st['archived_ok'][:10]} (ARCHIVED_OK; tar_parts = Granite object count)"
            if 'archived ' not in r['notes']:
                r['notes'] = f"{r['notes']}; {note}"
    with open(f, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=cols, lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def cmd_verify(a):
    run = resolve(a.case)
    st = load_state(run)
    man = json.loads((run['work'] / 'MANIFEST.json').read_text())
    report = st.setdefault('verify', {})
    # layer 2: the transfer task and the destination sha256 of every object
    i = task_info(st['task'])
    if i['status'] != 'SUCCEEDED':
        sys.exit(f"{run['name']}: task {st['task']} is {i['status']} ({i['nice_status']}); try later")
    succ = globus('task', 'show', st['task'], '--successful-transfers')['DATA']
    got = {s['destination_path'][len(run['dst']) + 1:]: s for s in succ}
    want = {r: e['sha256'] for r, e in man['entries'].items() if e['where'] == 'object'}
    want.update(st['meta_sha256'])
    bad = [r for r, h in want.items()
           if r not in got or got[r].get('checksum_algorithm') != 'SHA256' or got[r].get('checksum') != h]
    listing = globus('ls', f"{GRANITE_EP}:{run['dst']}")['DATA']
    on_granite = {e['name']: e['size'] for e in listing if e['type'] == 'file'}
    sizes = {r: (run['work'] / r).stat().st_size for r in st['meta_sha256']}
    size_bad = [r for r in want if on_granite.get(r) != sizes.get(r, man['entries'].get(r, {}).get('size'))]
    report['layer2'] = dict(task=st['task'], task_info=i, objects_expected=len(want),
                            successful_transfers=len(succ), objects_on_granite=len(on_granite),
                            checksum_mismatch=bad, size_mismatch=size_bad,
                            extra_on_granite=sorted(set(on_granite) - set(want)),
                            ok=not bad and not size_bad and set(on_granite) == set(want))
    save_state(run, st)
    print(f"{run['name']}: layer 2 {'PASS' if report['layer2']['ok'] else 'FAIL'} "
          f"({len(succ)} transfers, {len(on_granite)} objects on Granite, {len(bad)} checksum / "
          f"{len(size_bad)} size mismatches)")
    if not report['layer2']['ok']:
        sys.exit(1)
    # layer 3: recall
    if a.recall:
        rdir = run['work'] / 'recall'
        if not st.get('recall_task') or st.get('recall_list') != a.recall:
            rdir.mkdir(exist_ok=True)
            batch = run['work'] / 'recall_batch.txt'
            batch.write_text(''.join(f"{run['dst']}/{r} {rdir / Path(r).name}\n" for r in a.recall))
            res = globus('transfer', GRANITE_EP, ANVIL, '--batch', str(batch),
                         '--label', f"JFM recall {run['name']}"[:128], '--verify-checksum',
                         '--checksum-algorithm', 'SHA256', '--notify', 'failed,inactive')
            st.update(recall_task=res['task_id'], recall_list=a.recall, recall_submitted_utc=now())
            save_state(run, st)
            print(f"{run['name']}: recall task {res['task_id']}")
        if a.wait:
            subprocess.run(['globus', 'task', 'wait', st['recall_task'], '--timeout', str(a.wait),
                            '--polling-interval', '20'], capture_output=True)
        ri = task_info(st['recall_task'])
        if ri['status'] != 'SUCCEEDED':
            sys.exit(f"{run['name']}: recall task is {ri['status']} ({ri['nice_status']}); rerun verify later")
        res3 = {}
        for r in a.recall:
            p = rdir / Path(r).name
            h = sha256(p)
            ok = h == want[r]
            members = None
            if r == 'small.tar' and ok:
                members = {'checked': 0, 'bad': []}
                with tarfile.open(p) as tf:
                    for m in tf.getmembers():
                        e = man['entries'][m.name]
                        if m.issym():
                            good = m.linkname == e['target']
                        else:
                            good = hashlib.sha256(tf.extractfile(m).read()).hexdigest() == e['sha256']
                        members['checked'] += 1
                        if not good:
                            members['bad'].append(m.name)
                ok = not members['bad'] and members['checked'] == man['small_tar']['members']
            res3[r] = dict(sha256=h, ok=ok, members=members)
            print(f"  recall {r}: {'OK' if ok else 'MISMATCH'}" + (f" ({members['checked']} members)" if members else ''))
        report['layer3'] = dict(task=st['recall_task'], task_info=ri, files=res3,
                                recall_delay_s=_delay(ri), ok=all(v['ok'] for v in res3.values()))
        save_state(run, st)
        if not report['layer3']['ok']:
            sys.exit(1)
    # non-destruction of the source
    before = json.loads((run['work'] / 'inventory_before.json').read_text())
    after = inventory(run['src'])
    (run['work'] / 'inventory_after.json').write_text(json.dumps(after, indent=0))
    report['source_unchanged'] = before == after
    save_state(run, st)
    print(f"{run['name']}: source unchanged {report['source_unchanged']} ({len(after)} entries)")
    if not report['source_unchanged']:
        sys.exit(1)
    if a.no_mark:
        return
    if not report.get('layer3', {}).get('ok'):
        sys.exit(f"{run['name']}: no recall checked; ARCHIVED_OK not written (give --recall)")
    st['archived_ok'] = now()
    ok = dict(run=run['name'], archived_utc=st['archived_ok'], granite=f"{GRANITE_EP}:{run['dst']}",
              globus_task=st['task'], objects=st['objects'], bytes=st['bytes'],
              recall_task=st['recall_task'], recalled=a.recall,
              manifest_sha256=sha256(run['work'] / 'MANIFEST.json'), tool='tools/jfm_archive.py')
    (run['reduced'] / 'ARCHIVED_OK').write_text(json.dumps(ok, indent=1) + '\n')
    save_state(run, st)
    update_registry(run, st, 'archived')
    print(f"{run['name']}: ARCHIVED_OK written to {run['reduced']}")


def _delay(i):
    try:
        t0 = datetime.fromisoformat(i['request_time'])
        t1 = datetime.fromisoformat(i['completion_time'])
        return (t1 - t0).total_seconds()
    except (TypeError, ValueError):
        return None


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest='cmd', required=True)
    q = sp.add_parser('plan')
    q.add_argument('cases', nargs='+')
    q.add_argument('--ref-sums', type=Path, help='existing SHA256SUMS (top folder *_<jobid>/)')
    q.add_argument('--before-reduced-ok', action='store_true',
                   help='archive a run whose reduced product exists but has no REDUCED_OK yet (it needs this archive)')
    q = sp.add_parser('submit')
    q.add_argument('cases', nargs='+')
    q.add_argument('--again', action='store_true', help='resend a submitted run (earlier task ids are kept)')
    q = sp.add_parser('status')
    q.add_argument('cases', nargs='*')
    q = sp.add_parser('verify')
    q.add_argument('case')
    q.add_argument('--recall', nargs='*', default=[], help='object paths (relative to the run) to copy back')
    q.add_argument('--wait', type=int, default=0, help='seconds to wait for the recall task')
    q.add_argument('--no-mark', action='store_true', help='check only; do not write ARCHIVED_OK')
    a = p.parse_args()
    dict(plan=cmd_plan, submit=cmd_submit, status=cmd_status, verify=cmd_verify)[a.cmd](a)


GRANITE = registry.GRANITE
if __name__ == '__main__':
    main()
