"""Exact half-sum, half-difference and swap-distance tests for order 9004."""
from collections import Counter, defaultdict
from functools import cache
from itertools import product, combinations_with_replacement
from pathlib import Path
import argparse
import json

Q = 2251
TARGET = 2249
OUT = Path('results/parent_9004_20261217.json')


def act(pt):
    a, b, c, d, e = pt
    return b, (a+b)%3, 2*c%5, (3*d+2*e)%5, (4*d+4*e)%5


@cache
def orbits():
    remaining = set(product(*map(range, (3,3,5,5,5))))
    cycles = []
    while remaining:
        p = min(remaining)
        cyc = []
        while p in remaining:
            remaining.remove(p)
            cyc.append(p)
            p = act(p)
        assert p == cyc[0]
        cycles.append(cyc)
    return cycles


@cache
def section(axes, point):
    """(invariant sum, alternating sum) to bitset of alternating support sizes."""
    states = {(0,0): 1}
    for cyc in orbits():
        positions = [i for i,p in enumerate(cyc) if tuple(p[j] for j in axes)==point]
        if not positions:
            continue
        w = len(positions)
        t = sum((-1)**i for i in positions)
        h = len(cyc)
        choices = [(w,0,0), (-w,0,0)]
        if h%2 == 0:
            choices.extend([(0,t,h), (0,-t,h)])
        nxt = defaultdict(int)
        for (a,b),mask in states.items():
            for i,j,k in choices:
                nxt[a+i,b+j] |= mask << k
        states = nxt
    return states


def plus(l,r):
    if l.bit_count() > r.bit_count():
        l,r = r,l
    val = 0
    while l:
        bit = l & -l
        val |= r << (bit.bit_length()-1)
        l ^= bit
    return val


@cache
def layer(axis, value, x):
    # X interchanges the roles of invariant and alternating coordinates.
    p, f = (5,225) if axis == 5 else (9,125)
    axes = (2,) if axis==5 else (0,1)
    zero = section(axes, (0,)*len(axes))
    unit = section(axes, (1,)+(0,)*(len(axes)-1))
    rows = {}
    for (a,b),mask in sorted(unit.items()):
        if b<0:
            continue
        c = value-(p-1)*a
        if (c,0) not in zero:
            continue
        u,v = c*c+(p-1)*a*a, (p-1)*b*b
        s,d = (v,u) if x else (u,v)
        if s<=Q and d<=Q-2*f:
            dist = plus(mask,zero[c,0])
            if x:
                dist = int(f'{dist:01126b}'[::-1],2)
            rows[c,a,b] = (s,d,dist)
    return rows


def profiles():
    sums = {0}
    for cyc in orbits():
        for h in ([len(cyc)] if len(cyc)%2 else [len(cyc)//2]*2):
            sums = {s+i for s in sums for i in (-h,h)}
    assert 1 in sums
    return [(1,y,z,w) for y,z,w in combinations_with_replacement(sorted(i for i in sums if 0<i<=47),3)
            if y*y+z*z+w*w==Q]


def parents(axis):
    f = 1125//axis
    out = []
    for profile in profiles():
        opts = [layer(axis,h,i==0) for i,h in enumerate(profile)]
        right = defaultdict(list)
        for (a,(s,d,j)),(b,(t,e,k)) in product(opts[2].items(),opts[3].items()):
            right[s+t,d+e].append((a,b,j,k))
        before = 0
        passed = []
        for (a,(s,d,j)),(b,(t,e,k)) in product(opts[0].items(),opts[1].items()):
            for c,e2,l,m in right.get((Q-s-t,Q-2*f-d-e),()):
                before += 1
                if plus(plus(j,k),plus(l,m)) >> TARGET & 1:
                    passed.append((a,b,c,e2))
        out.append(dict(profile=(0,*profile[1:]), choices=list(map(len,opts)),
                        energy=before, distance=len(passed), vectors=passed))
    return out


def study():
    assert sum(1+(len(c)%2==0) for c in orbits())==113
    return dict(order=9004, scope='integer bordered, X anti, YZW swap, alternating signs normalized independently',
                cycles=sorted(Counter(map(len,orbits())).items()), ten=parents(5), eighteen=parents(9))


def receipt(out, data):
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    raw = json.dumps(data, separators=(',',':'))+'\n'
    if args.write:
        out.write_text(raw,encoding='utf-8',newline='\n')
    elif json.loads(raw)!=json.loads(out.read_bytes()):
        raise ValueError(f'{out} mismatch')


if __name__=='__main__':
    data = study()
    receipt(OUT,data)
    for k in ['ten','eighteen']:
        for r in data[k]:
            print(k,r['profile'],r['choices'],r['energy'],r['distance'])
