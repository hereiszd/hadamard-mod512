"""Mixed A and -A swap symmetries on YZW at order 5308. No distance test."""
import json
from collections import defaultdict
from itertools import product,combinations_with_replacement
from functools import cache
from pathlib import Path
from joint_5308 import blocks,correlations,GOAL,receipt

OUT = Path('results/mixed_5308_20261217.json')


def negative():
    # On C13, -4 has the four nonzero orbits below. C3 is fixed. At a
    # representative each of three C17 fibres contributes one origin sign
    # plus sixteen equal signs or an alternating pair, at either layer.
    orbs = [[0]]+[[i*9**k%13 for k in range(3)] for i in (1,2,4,7)]
    assert sorted(sum(orbs,[]))==list(range(13))
    rows = defaultdict(set)
    for s in (-3,-1,1,3):
        for a in range(-3,4):
            for b in range(abs(a)-3,4-abs(a),2):
                rows[s+16*a].add((s,a,b))
    out = defaultdict(lambda:defaultdict(set))
    units = [u for u in rows if 3*u*u<=1327]
    for u in product(units,repeat=4):
        norm = 3*sum(i*i for i in u)
        if norm>1327:
            continue
        for t in rows:
            h = t+3*sum(u)
            if not 0<h<37 or norm+t*t>1327:
                continue
            vec = (t,*u)
            v = [0]*13
            for orbit,i in zip(orbs,vec):
                for k in orbit:
                    v[k] = i
            r = sum(i*j for i,j in zip(v,v[1:]+v[:1]))
            key = norm+t*t,0,r,0
            target = out[h][key]  # Keep the 26 projection even if no 34 energy fits.
            for choices in product(*(rows[i] for i in vec)):
                s,a,b = (sum(i*len(c) for i,c in zip(vals,orbs)) for vals in zip(*choices))
                assert s+16*a==h
                if s*s+16*a*a<=1327 and 16*b*b<=1249:
                    target.add((s*s+16*a*a,16*b*b))
    return out


def positive(x):
    zero,P,R = [blocks(i,x) for i in range(3)]
    out = defaultdict(lambda:defaultdict(set))
    for (a,b),(c,d) in product(P,R):
        if 6*(a*a+c*c)>1327 or 6*(b*b+d*d)>1225:
            continue
        for i,j in zero:
            if j+6*(b+d)*x!=x:
                continue
            h = i+6*(a+c)
            if not 0<=h<=36 or i*i+6*(a*a+c*c)>1327 or j*j+6*(b*b+d*d)>1225:
                continue
            key = correlations((i,a,c),(j,b,d),x)
            target = out[h][key]
            for v in product(zero[i,j],P[a,b],R[c,d]):
                s,t,u,w = map(sum,zip(*v))
                if s*s+16*u*u<=1327 and t*t+16*w*w<=1249:
                    target.add((s*s+16*u*u,t*t+16*w*w))
    return out


def check():
    groups = dict(X=positive(True),P=positive(False),N=negative())
    def table(word):
        return groups[word[0]][word[1]]

    @cache
    def pair(a,b):
        left,right = table(a),table(b)
        out = defaultdict(set)
        for (i,j,k,l),v in left.items():
            for (s,t,u,w),z in right.items():
                if i+s>1327 or j+t>1225:
                    continue
                key = i+s,j+t,k+u,l+w
                out[key].update((p+r,q+h) for p,q in v for r,h in z if p+r<=1327 and q+h<=1249)
        return out

    def match(words):
        # Store the smaller pair only, then stream the other pair.
        a,b,c,d = sorted(words,key=lambda w:len(table(w)))
        compressed = pair(a,b)
        passed = False
        for (i,j,k,l),v in table(c).items():
            for (s,t,u,w),z in table(d).items():
                rest = compressed.get((1327-i-s,1225-j-t,-k-u,-102-l-w))
                if rest is None:
                    continue
                passed = True
                if any((1327-p-r,1249-q-h) in rest for p,q in v for r,h in z):
                    return 2
        return int(passed)

    runs = []
    for n in (3,2,1,0):
        source = sorted((x,*p,*q) for x in range(2,37,4)
                        for p in combinations_with_replacement(range(1,37,2),3-n)
                        for q in combinations_with_replacement(range(1,37,2),n)
                        if sum(i*i for i in (x,*p,*q))==1327)
        family = 'X'+'P'*(3-n)+'N'*n
        status = [match(list(zip(family,h))) for h in source]
        passed = [r for r,s in zip(source,status) if s==2]
        print(family,len(source),sum(bool(i) for i in status),len(passed),flush=True)
        runs.append(dict(family=family,profiles=source,stage=status,joint=passed,
                         row_excluded=len(source)-len(passed),column_excluded=len(source)-len(passed)))
        pair.cache_clear()
    return dict(scope='integer 5308, X linear A, P swap A, N swap -A, simultaneous 26 and 34 without distance',
                energy26=GOAL,energy34=[1327,1249],runs=runs)


if __name__=='__main__':
    receipt(OUT,check())
