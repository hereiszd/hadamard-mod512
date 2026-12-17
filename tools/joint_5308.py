"""Common full-orbit assignments for the 26 and 34 projections of (2,4,3)."""
from collections import Counter,defaultdict
from functools import cache
from itertools import product
from pathlib import Path
from orbit_sections import cycles,plus,receipt

DIMS = (3,13,17)
A = (2,4,3)
GROUP = cycles(DIMS,lambda p:tuple(i*a%d for i,a,d in zip(p,A,DIMS)))
PROFILE = (26,11,13,19)
OUT = Path('results/joint_5308_20261217.json')
GOAL = (1327,1225,0,-102)


def mask_sum(*args):
    bits = 1
    for val in args:
        bits = plus(bits,val)
    return bits


@cache
def blocks(rep,x):
    # Store half sum/difference at 13-coordinate rep, contributions at 17-coordinate
    # 0 and 1, and distance. Distinct 13-orbits use disjoint full cycles.
    states = { (0,0,0,0,0,0):1 }
    for c in GROUP:
        idx = [i for i,p in enumerate(c) if p[1]==rep]
        if not idx:
            continue
        h = len(c)
        layers = [idx]+[[i for i,p in enumerate(c) if p[2]==k] for k in (0,1)]
        values = tuple(len(li) for li in layers)
        signs = values if x else tuple(sum((-1)**i for i in li) for li in layers)
        opts = [(tuple(t for v in values for t in (s*v,0)),0) for s in (-1,1)]
        if x or h%2==0:
            opts += [(tuple(t for v in signs for t in (0,s*v)),h) for s in (-1,1)]
        nxt = defaultdict(int)
        for key,bits in states.items():
            for changes,d in opts:
                nxt[tuple(a+b for a,b in zip(key,changes))] |= bits<<d
        states = nxt
    out = defaultdict(dict)
    for (a,b,*row),mask in states.items():
        out[a,b][tuple(row)] = mask
    return out


def correlations(u,v,x):
    a = [0]*13
    b = [0]*13
    a[0],b[0] = u[0],v[0]
    for j in (1,2):
        for i in range(6):
            k = j*pow(4,i,13)%13
            a[k],b[k] = u[j],v[j]*(1 if x else (-1)**i)
    def dot(z,t):
        return sum(r*s for r,s in zip(z,z[t:]+z[:t]))
    return dot(a,0),dot(b,0),dot(a,1),dot(b,1)


def entries(x,h):
    zero,p,q = [blocks(j,x) for j in range(3)]
    out = defaultdict(dict)
    for (i,j),(k,l) in product(p,q):
        a,b = h-6*(i+k), int(x)*(1-6*(j+l))
        if (a,b) not in zero:
            continue
        key = correlations((a,i,k),(b,j,l),x)
        if key[0]>1327 or key[1]>1225:
            continue
        vec = ((a,b),(i,j),(k,l))
        out[key][vec] = mask_sum(*(union(blocks(t,x)[v].values()) for t,v in enumerate(vec)))
    return out


def union(masks):
    val = 0
    for mask in masks:
        val |= mask
    return val


def match(rows,goal):
    def pairs(A,B):
        for i,j in product(A,B):
            key = tuple(a+b for a,b in zip(i,j))
            if key[0]<=goal[0] and key[1]<=goal[1]:
                yield key,(i,j)
    left = defaultdict(list)
    for key,vals in pairs(*rows[:2]):
        left[key].append(vals)
    for key,vals in pairs(*rows[2:]):
        rest = tuple(a-b for a,b in zip(goal,key))
        for pair in left.get(rest,()):
            yield pair+vals


@cache
def lift(x,vec):
    options = [blocks(i,x)[v] for i,v in enumerate(vec)]
    out = defaultdict(int)
    for keys in product(*options):
        a,b,c,d = map(sum,zip(*keys))
        s,t = a*a+16*c*c,b*b+16*d*d
        if s>1327 or t>1249:
            continue
        out[s,t] |= mask_sum(*(block[k] for block,k in zip(options,keys)))
    return out


def study():
    rows = [entries(i==0,h) for i,h in enumerate(PROFILE)]
    counts = Counter()
    samples = {}
    print('vectors', [sum(map(len,r.values())) for r in rows],flush=True)
    for keys in match(rows,GOAL):
        counts['signatures26']+=1
        choices = [r[k] for r,k in zip(rows,keys)]
        for vecs in product(*choices):
            counts['vectors26']+=1
            if not (mask_sum(*(r[v] for r,v in zip(choices,vecs)))>>1325)&1:
                continue
            counts['distance26']+=1
            samples.setdefault('distance26',vecs)
            tables = [lift(i==0,v) for i,v in enumerate(vecs)]
            if not all(tables):
                continue
            counts['individual34']+=1
            for sub in match(tables,(1327,1249)):
                counts['energy34']+=1
                if mask_sum(*(r[v] for r,v in zip(tables,sub)))>>1325&1:
                    counts['joint']+=1
                    samples.setdefault('joint',(vecs,sub))
                    break
    return dict(order=5308,action=A,profile=PROFILE,scope='integer X linear, YZW swap, labelled 26-vectors',
                counts=dict(counts),samples=samples,row_excluded=not counts['joint'],column_excluded=not counts['joint'])


if __name__=='__main__':
    data = study()
    print(data)
    receipt(OUT,data)
