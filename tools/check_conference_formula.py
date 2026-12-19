"""Scope and directly check the p=129 conference patch in the Dec 18 preprint."""
import json
from pathlib import Path
import sys

import numpy as np

root = Path('results')


def check():
    report = {}
    for name, field, key in [('patches','patches','order'), ('progressions','templates','residue')]:
        records = json.loads((root / f'conference_{name}.json').read_bytes())
        shapes = [(r[key], len(t['masks']), t['p']) for r in records for t in r.get(field, [r])]
        assert all((p-1) % 128 == 0 for n,d,p in shapes)
        affected = [[n,d,p] for n,d,p in shapes if d*(p-1) % 256]
        report[name] = dict(records=len(records), blocks=len(shapes), affected=affected)
    assert report['patches']['affected'] == []
    assert report['progressions']['affected'] == [[12,1,129]]
    case, = [r for r in records if r['residue']==12]
    template, = case['templates']
    assert template['masks']==[14] and template['group']==[3,43]
    assert case['phases']['12']['q']==773
    p = template['p']
    h = 773-1
    identity = np.eye(p, dtype=np.int64)
    ones = np.ones_like(identity)
    block = 2*identity - ones
    for side, x in [('rows',block), ('columns',block.T)]:
        assert np.all((x.sum(axis=1)-p)%256 == 0)
        gram = x @ x.T
        assert np.all((gram-h*identity-(p-h)*ones)%256 == 0)
        assert np.all((gram-h*identity-(1-h)*ones)%256 == 128)
        target = case['certificate'][side]['512']['patch_nonzero_shift_mod256']
        assert target==int(gram[0,1])%256
        report[side] = dict(diagonal=p, off_diagonal=target, original_diagonal=1,
                            original_off_diagonal=(1-h)%256, pairs_checked=p*(p-1)//2)
    return report


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    receipt = root / 'conference_formula_20261219.json'
    result = check()
    if '--write' in sys.argv:
        receipt.write_text(json.dumps(result, indent=2)+'\n', encoding='utf8', newline='\n')
    else:
        assert json.loads(receipt.read_bytes()) == result
    print(result)
