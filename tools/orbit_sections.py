"""Exact small quotient tests for integer width-four arrays. Counts are of signatures."""
from collections import defaultdict, Counter
from functools import cache
from itertools import product, combinations_with_replacement
from math import isqrt,prod
from pathlib import Path
from parent_9004 import plus, orbits, profiles, receipt, act

OUT = Path('results/orbit_sections_20261217.json')


def cycles(dims, step):
    unseen = set(product(*map(range,dims)))
    result = []
    while unseen:
        g = min(unseen)
        c = []
        while g in unseen:
            unseen.remove(g)
            c.append(g)
            g = step(g)
        assert g==c[0]
        result.append(c)
    return result


def states(group, axes, point, kind):
    # Ordered pair = half-sum and half-difference at chosen representative.
    rows = {(0,0):1}
    for c in group:
        idx = [i for i,p in enumerate(c) if tuple(p[j] for j in axes)==point]
        if not idx:
            continue
        h,w,t = len(c),len(idx),sum((-1)**i for i in idx)
        choices = [(w,0,0),(-w,0,0)]
        if kind=='linear':
            choices += [(0,w,h),(0,-w,h)]
        else:
            if h%2==0:
                choices += [(0,t,h),(0,-t,h)]
            if kind=='anti':
                choices = [(b,a,h-d) for a,b,d in choices]
        nex = defaultdict(int)
        for (u,v),bits in rows.items():
            for a,b,d in choices:
                nex[u+a,v+b] |= bits<<d
        rows = nex
    return rows


def options(group,axes,dims,step,kind,totals,verbose=False):
    m = sum(map(len,group))
    q = 2*m+1
    p = prod(dims)
    target = q-2*(m//p)
    orbs = cycles(dims,step)
    n = len(orbs)-1
    assert n in (1,2)
    length = len(orbs[1])
    assert length%2==0 and all(len(c)==length for c in orbs[1:])
    zero,*units = [states(group,axes,c[0],kind) for c in orbs]
    if verbose:
        print(kind,len(zero),list(map(len,units)),flush=True)
    # With two nonzero lag orbits, R(0), R(t1) and the total determine R(t2).
    def corr(alt):
        if n==1:
            return lambda a,b: 0
        rep = orbs[1][0]
        basis = {pt:(j,(-1)**i if alt else 1) for j,c in enumerate(orbs) for i,pt in enumerate(c)}
        counts = Counter()
        for pt,(j,s) in basis.items():
            k,t = basis[tuple((a+b)%d for a,b,d in zip(pt,rep,dims))]
            counts[min(j,k),max(j,k)] += s*t
        return lambda a,b: sum(w*a[i]*a[j] for (i,j),w in counts.items())
    sc,dc = corr(kind=='anti'),corr(kind=='swap')
    out = defaultdict(lambda:defaultdict(int))
    units = [[(u,v,b) for (u,v),b in s.items() if length*u*u<=q and length*v*v<=target] for s in units]
    for choice in product(*units):
        us,vs,masks = zip(*choice)
        es,ed = length*sum(i*i for i in us),length*sum(i*i for i in vs)
        if es>q or ed>target:
            continue
        su = 0 if kind=='anti' else length*sum(us)
        sv = length*sum(vs) if kind!='swap' else 0
        mask = None
        for h in totals:
            a,b = h-su, int(kind!='swap')-sv
            if es+a*a>q or ed+b*b>target or (a,b) not in zero:
                continue
            if mask is None:
                mask = masks[0] if n==1 else plus(*masks)
            key = (es+a*a,ed+b*b,sc((a,*us),0),dc((b,*vs),0))
            out[h][key] |= plus(zero[a,b],mask)
    return out


def test(group,axes,dims,step,parents,kind,verbose=False):
    m = sum(map(len,group))
    q = 2*m+1
    f = m//prod(dims)
    xvals = sorted({r[0] for r in parents})
    yvals = sorted({v for r in parents for v in r[1:]})
    X = options(group,axes,dims,step,kind,xvals,verbose)
    Y = options(group,axes,dims,step,'swap',yvals,verbose)
    goal = q,q-2*f,0,-2*f if len(cycles(dims,step))==3 else 0
    sizes = [[len(seq[h]) for h in vals] for seq,vals in [(X,xvals),(Y,yvals)]]
    if verbose:
        print(goal,sizes,flush=True)
    @cache
    def pairs(first,a,b):
        out = defaultdict(int)
        for (i,j,k,l),mask in (X if first else Y)[a].items():
            for (u,v,w,z),bits in Y[b].items():
                if i+u<=q and j+v<=q-2*f:
                    out[i+u,j+v,k+w,l+z] |= plus(mask,bits)
        return out
    passed = []
    for r in parents:
        x,y,z,w = r
        other = pairs(False,z,w)
        for key,mask in pairs(True,x,y).items():
            bits = other.get(tuple(a-b for a,b in zip(goal,key)),0)
            if bits and (plus(mask,bits)>>(2*m-1))&1:
                passed.append(r)
                break
    return dict(axes=axes,points=2*prod(dims),target=goal,x=xvals,y=yvals,signature_counts=sizes,
                survivors=len(passed),passed=passed)


def prime_case(dims,factors,axes,verbose=False):
    def step(ix):
        return lambda pt:tuple(a*factors[j]%dims[j] for j,a in zip(ix,pt))
    group = cycles(dims,step(range(len(dims))))
    q = 2*prod(dims)+1
    anti = q%8==3
    def sums(weights):
        s = {0}
        for h in weights:
            s = {i+j for i in s for j in (h,-h)}
        return s
    xs = sums(map(len,group))
    ys = sums(h for c in group for h in ([len(c)] if len(c)%2 else [len(c)//2]*2))
    xvals = [0] if anti and 1 in ys else ([] if anti else [i for i in range(0,isqrt(q)+1,2) if i+1 in xs and i-1 in xs])
    parents = [(x,y,z,w) for x in xvals for y,z,w in combinations_with_replacement(sorted(v for v in ys if 0<v<=isqrt(q)),3) if x*x+y*y+z*z+w*w==q]
    checks = []
    passed = set(parents)
    for j in axes:
        row = test(group,(j,),(dims[j],),step((j,)),parents,'anti' if anti else 'linear',verbose)
        checks.append(row)
        passed.intersection_update(row['passed'])
        if verbose:
            print(dims,j,len(parents),row['survivors'],len(passed),flush=True)
    swap = sum(1+(len(c)%2==0) for c in group)
    return dict(order=4*q,dims=dims,factors=factors,cycle_lengths=sorted(Counter(map(len,group)).items()),
                signs=3*swap+(swap if anti else 2*len(group)),profiles=parents,checks=checks,
                intersection=sorted(passed),row_excluded=len(parents)-len(passed),column_excluded=len(parents)-len(passed))


def fifty(verbose=False):
    return test(orbits(),(3,4),(5,5),lambda pt:act((0,0,0,*pt))[3:],
                [(0,*r[1:]) for r in profiles()],'anti',verbose)


if __name__=='__main__':
    data = prime_case((3,13,17),(2,4,3),(2,0,1),True)
    receipt(OUT,data)
