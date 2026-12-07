#!/usr/bin/env python3
"""Numbers ledger (plan §6.3). Sub-step 0c.

Each sub-step writes steps/<N>_<step>/<id>_<slug>/ledger.json:
    key: {value, uncertainty, unit, definition, source, substep}
Keys are dotted, lower case: <group><value>.<quantity>[.<qualifier>], e.g.
R0.melt.excess_ice_loss.n24; a sub-step's own technical numbers use its id
as prefix (0b.su_used). A key is written by exactly one sub-step.

    from jfm_lib.ledger import Ledger
    L = Ledger('0c')                                # steps/0_infrastructure/0c_*/ledger.json
    L.add('R0.melt.excess_ice_loss.n24', 3.14e-3, unit='d^3', definition='...', source='figdata/...')
    L.write()

    python ledger.py --check            # every ledger: schema, one owner per key
    python ledger.py --merge out.json   # merged ledger for the article (step 10)
"""
import argparse
import json
import math
import re
import sys
from pathlib import Path

STEPS = Path(__file__).resolve().parents[2] / 'steps'
FIELDS = ('value', 'uncertainty', 'unit', 'definition', 'source', 'substep')
KEY = re.compile(r'^[A-Za-z0-9]+(\.[A-Za-z0-9_\-+]+)+$')


def _clean(v):
    if hasattr(v, 'item'):
        v = v.item()
    if isinstance(v, float) and not math.isfinite(v):
        raise ValueError('ledger values must be finite')
    return v


class Ledger:
    def __init__(self, substep):
        self.substep = substep
        d = next(STEPS.glob(f'*/{substep}_*'))
        self.path = d / 'ledger.json'
        self.data = json.loads(self.path.read_text()) if self.path.exists() else {}

    def add(self, key, value, uncertainty=None, unit='', definition='', source=''):
        if not KEY.match(key):
            raise ValueError(f'bad key {key!r}')
        if not definition or not source:
            raise ValueError(f'{key}: definition and source are required')
        self.data[key] = dict(value=_clean(value), uncertainty=_clean(uncertainty), unit=unit,
                              definition=definition, source=str(source), substep=self.substep)
        return self.data[key]

    def write(self):
        self.path.write_text(json.dumps(dict(sorted(self.data.items())), indent=1) + '\n')
        return self.path


def load_all():
    out = {}
    for f in sorted(STEPS.glob('*/*/ledger.json')):
        out[f.parent.name] = json.loads(f.read_text())
    return out


def check():
    problems, notes, owner = [], [], {}
    for step, led in load_all().items():
        sid = step.split('_')[0]
        for k, e in led.items():
            if not KEY.match(k):
                problems.append(f'{step}: bad key {k}')
            miss = [f for f in FIELDS if f not in e and f != 'uncertainty']
            if miss:
                problems.append(f'{step}: {k} lacks {miss}')
            if 'uncertainty' not in e:
                notes.append(f'{step}: {k} has no uncertainty field (read as null)')
            if e.get('substep') != sid:
                problems.append(f'{step}: {k} substep {e.get("substep")} != {sid}')
            if not e.get('definition') or not e.get('source'):
                problems.append(f'{step}: {k} without definition/source')
            if k in owner:
                problems.append(f'{k}: written by {owner[k]} and {step}')
            owner[k] = step
    return problems, notes, len(owner)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--check', action='store_true')
    p.add_argument('--merge', type=Path)
    a = p.parse_args()
    probs, notes, n = check()
    for x in probs:
        print('PROBLEM', x)
    print(f'{n} keys, {len(probs)} problems, {len(notes)} notes (missing uncertainty, read as null)')
    if a.merge and not probs:
        merged = {k: {'uncertainty': None, **v} for led in load_all().values() for k, v in led.items()}
        a.merge.write_text(json.dumps(dict(sorted(merged.items())), indent=1) + '\n')
        print('merged ->', a.merge)
    sys.exit(1 if probs else 0)


if __name__ == '__main__':
    main()
