"""Rebuild Schumer's explicit matrices from hash-pinned Hexagon JSON inputs."""
import argparse
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from urllib.request import Request, urlopen
from zipfile import ZipFile

import numpy as np


def inputs(version, hashes, folder):
    url = 'https://hexagonmath.org/src/' + version
    if folder:
        raw = (folder / (version + '.zip')).read_bytes()
    else:
        with urlopen(Request(url, headers={'User-Agent': 'Mozilla/5.0'}), timeout=45) as f:
            raw = f.read(32_000_000)
    data = {}
    with ZipFile(BytesIO(raw)) as archive:
        for name, digest in hashes.items():
            path = 'anc/' + name + '.json'
            assert archive.getinfo(path).file_size < 100_000
            content = archive.read(path)
            assert sha256(content).hexdigest() == digest
            data[name] = json.loads(content)
    return data, dict(source=url, sha256_json=hashes)


def signs(strings):
    assert all(set(row) <= {'+', '-'} for row in strings)
    return np.array([[1 if s == '+' else -1 for s in row] for row in strings], dtype=np.int8)


def real_side(a):
    n = len(a)
    packed = np.packbits(a < 0, axis=1, bitorder='little')
    vec = [int.from_bytes(row, 'little') for row in packed]
    count = 0
    for i, x in enumerate(vec):
        for y in vec[:i]:
            assert (x ^ y).bit_count() == n // 2
        count += i
    return dict(pairs_checked=count, diagonal=n, max_abs_off_diagonal=0,
                bad_pairs_mod512=0, packed_sha256=sha256(packed.tobytes()).hexdigest())


def real(folder):
    data, report = inputs('2612.04079v2', {
        'array': '4ff30f3b913646e8187af62ddc5e6d68115c6b591d55a5c74215abbdae1979d2',
        'quadruples': '35a20e562fb9edf9280953765aeb1624dc9caf67747c24a8af4a4f7d1cc93efb'
    }, folder)
    arr = data['array']
    a, c, d = (signs(arr[k]) for k in 'ACD')
    p = 571
    x = np.arange(p)
    for key in ('first', 'second'):
        f = signs(data['quadruples'][key]['words'])
        assert f.shape == (4, p)
        assert all((f * np.roll(f, k, axis=1)).sum() == 0 for k in range(1, p))
        parity = f * f[:, -x]
        assert np.all(parity[1:] == parity[1])
        h = np.empty((12*p, 12*p), dtype=np.int8)
        for i, j in np.ndindex(12, 12):
            u = f[int(arr['even'][i][j]) - 1]
            v = f[int(arr['odd'][i][j]) - 1]
            w = (a[i,j]*(u+u[-x]) + c[i,j]*(v-v[-x])) // 2
            assert (abs(w) == 1).all()
            indices = (a[i,j]*d[i,j]*x[None,:] - x[:,None]) % p
            h[i*p:(i+1)*p, j*p:(j+1)*p] = w[indices]
        report[key] = dict(order=len(h), shifts=570, rows=real_side(h), columns=real_side(h.T))
        print(key, report[key], flush=True)
    return report

def core(x, y):
    return np.block([[x, y], [-y.T, 3 - x.T]])


def construct(c, kind):
    if kind == 'BH106_twisted':
        indices = np.arange(53)
        offsets = (indices[None,:] - indices[:,None]) % 53
        def matrix(tag):
            word = np.zeros(53, dtype=int)
            for j in range(52):
                d = int(c['digits_'+tag][j % 13])
                word[pow(2,j,53)] = -d if c['type_'+tag]=='B' and j//13 % 2 else d
            return word[offsets]
        return core(matrix('x'), matrix('y')) % 6

    q = 17 if kind == 'BH106_bordered' else 19
    def sequence(s):
        w = np.zeros(q, dtype=int)
        w[0] = int(s[0])
        if q == 19:
            for j in range(18):
                w[pow(2,j,q)] = int(s[1+j%6])
        else:
            for coset, digit in zip((1,2,3,6), s[1:]):
                for j in range(4):
                    w[(coset*4**j) % 17] = int(digit)*(-1)**j
        return w
    a,b,g,d = (sequence(c[key]) for key in 'ABCD')
    j, i = np.indices((3,q)).reshape(2,-1)
    idx = ((j[None,:]-j[:,None]) % 3, (i[None,:]-i[:,None]) % q)
    m = core(np.array([a,b,a])[idx], np.array([g,g,d])[idx])
    block = np.repeat([0,1], len(j))
    layer = np.tile(j, 2)
    u, v = [], []
    for r in (1,2):
        for ell in (0,1):
            u.append(2*r*layer + block*(c['phase_pair'][r-1]+3*ell))
            v.append(2*r*layer*(1-2*block) + block*(3*ell+c['t']*(r==2)))
    k = np.array([list(map(int,row)) for row in c['corner']])
    return np.block([[k, -np.array(u)], [np.array(v).T, m]]) % 6


def complex_side(h):
    # Exact coefficients in the integral basis (1,z), z^2=z-1.
    n = len(h)
    e = (h[:,None,:] - h[None,:,:]) % 6
    for target, basis in [(n, [1,0,-1,-1,0,1]), (0, [0,1,1,0,-1,-1])]:
        gram = np.array(basis)[e].sum(axis=2)
        assert np.array_equal(gram, np.eye(n, dtype=int)*target)
    return dict(diagonal=n, pairs_checked=n*(n-1)//2, nonzero_off_diagonal=0)


def butson(folder):
    data, report = inputs('2612.04056v1', {
        'certificates': 'd7f0a05ca535ab7117fce3ada114223402ad40c69ace8517123c357be413ca80'
    }, folder)
    items = {}
    for kind, count in [('BH106_twisted',3), ('BH106_bordered',4), ('BH118',6)]:
        records = data['certificates'][kind]
        assert len(records) == count
        for c in records:
            h = construct(c, kind)
            assert h.shape == (c['n'], c['n'])
            items[c['name']] = dict(order=len(h), rows=complex_side(h), columns=complex_side(-h.T),
                                    exponents_sha256=sha256(h.astype('u1').tobytes()).hexdigest())
    assert len(items) == 13
    report['matrices'] = items
    print(len(items), 'Butson matrices checked in both orientations')
    return report


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archives', type=Path, help='Directory containing VERSION.zip for each paper')
    parser.add_argument('--write', action='store_true')
    parser.add_argument('case', choices=['real','butson'])
    args = parser.parse_args()
    result = (real if args.case == 'real' else butson)(args.archives)
    out = Path('results') / ('schumer_' + args.case + '_20261219.json')
    if args.write:
        out.write_text(json.dumps(result, indent=2) + '\n', encoding='utf8', newline='\n')
    else:
        assert result == json.loads(out.read_bytes())
