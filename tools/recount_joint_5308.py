"""Direct layer-sum check. No orbit, distance or correlation helpers from the first test."""
from collections import defaultdict
from itertools import product,combinations_with_replacement
from functools import cache
import argparse
import json
from pathlib import Path

OUT = Path('results/recount_joint_5308_20261217.json')
ODD = (-3,-1,1,3)


@cache
def sections(x,zero):
    # From the 13-coordinate layer sums to possible 17-unit layer sums.
    # A fibre at 0 has 1+2+3*16 positions, and each unit has 3+6*8.
    rows = defaultdict(set)
    if zero:
        if x:
            for a,b,c,d in product(ODD,repeat=4):
                rows[a+16*c,b+16*d].add((c,d))
        else:
            for s,c,d in product(ODD,repeat=3):
                rows[s+8*(c+d),s+8*(c+d)].add((c,d))
    else:
        for u,v,a,b,c,d in product(ODD,repeat=6):
            key = u+8*(a+b),v+8*(c+d)
            rows[key].add((3*(a+b),3*(c+d)) if x else (3*(a+d),3*(c+b)))
    return rows


def signature(vec,x):
    layers = [[0]*13 for _ in range(2)]
    for i in range(2):
        layers[i][0] = vec[0][i]
        for j in [1,2]:
            for k in range(6):
                layers[i][j*4**k%13] = vec[j][i if x else (i+k)%2]
    return tuple(sum(layers[i][k]*layers[i^swap][(k+t)%13] for i in range(2) for k in range(13))
                 for t in (0,1) for swap in (0,1))


@cache
def catalog(h,x):
    zero,units = sections(x,True),sections(x,False)
    units = [u for u in units if 6*sum(i*i for i in u)<=5104]
    out = defaultdict(list)
    for (a,b),(c,d) in product(units,repeat=2):
        s = 3*(a+b+c+d)
        org = (h+1-6*(a+c),h-1-6*(b+d)) if x else (h-s,h-s)
        if org not in zero:
            continue
        vec = (org,(a,b),(c,d))
        key = signature(vec,x)
        if key[0]+key[1]<=5308 and key[0]-key[1]<=4900:
            out[key].append(vec)
    return out


@cache
def next_energies(h,x,vec):
    possible = {(0,0)}
    for j,p in enumerate(vec):
        possible = {(i+k,l+m) for i,l in possible for k,m in sections(x,j==0)[p]}
    out = set()
    for a,b in possible:
        u,v = (h+1-16*a,h-1-16*b) if x else (h-8*(a+b),)*2
        n = u*u+v*v+16*(a*a+b*b)
        t = 2*(u*v+16*a*b)
        if n+t<=5308 and n-t<=4996:
            out.add((n,t))
    return out


def count(profile):
    rows = [catalog(h,j==0) for j,h in enumerate(profile)]
    left = defaultdict(list)
    for a,b in product(*rows[:2]):
        left[tuple(i+j for i,j in zip(a,b))].append((a,b))
    n = m = 0
    for c,d in product(*rows[2:]):
        k = tuple(t-i-j for t,i,j in zip((5104,204,-204,204),c,d))
        for a,b in left.get(k,()):
            for vec in product(*(row[key] for row,key in zip(rows,(a,b,c,d)))):
                n+=1
                sets = [next_energies(h,j==0,v) for j,(h,v) in enumerate(zip(profile,vec))]
                pairs = {(i+k,j+l) for (i,j),(k,l) in product(*sets[:2])}
                m+=any((5152-i-k,156-j-l) in pairs for (i,j),(k,l) in product(*sets[2:]))
    return dict(profile=profile,at26=n,both=m)


def study():
    # Include even impossible layer sums as an independent relaxation.
    rows = [count((x,y,z,w)) for x in range(0,37,2)
            for y,z,w in combinations_with_replacement(range(1,37,2),3) if x*x+y*y+z*z+w*w==1327]
    return dict(scope='5308 integer (2,4,3) X linear, YZW swap, no distance imposed',
                profiles=len(rows),row_excluded=sum(not r['both'] for r in rows),
                column_excluded=sum(not r['both'] for r in rows),rows=rows)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--write',action='store_true')
    data = study()
    print(len(data['rows']),[r for r in data['rows'] if r['at26']])
    raw = json.dumps(data,indent=2)+'\n'
    if parser.parse_args().write:
        OUT.write_text(raw,encoding='utf-8',newline='\n')
    elif json.loads(raw)!=json.loads(OUT.read_bytes()):
        raise ValueError('direct recount mismatch')
