"""Klein quotient with a principal word 2 chi and two-level nonprincipal spectra.
For each nonprincipal channel enumerate all totals and 14 active orbit labels.
"""
from functools import cache
from pathlib import Path
from itertools import combinations,product
import numpy as np
from walsh_13236_principal import calc,ROOT,rad
from walsh_13236 import limit,rot


@cache
def catalogue(w,s,z):
    locations=np.array(list(combinations(range(14),w)),int)
    signs=np.array(list(combinations(range(w),(w+s)//2)),int)
    p=np.ones((len(signs),w),np.int8)
    p[np.arange(len(signs))[:,None],signs]=-1
    y=np.zeros((len(locations),len(signs),14),np.int8)
    y[np.arange(len(locations))[:,None,None],np.arange(len(signs))[None,:,None],locations[:,None,:]]=-p
    x=y.reshape(-1,14)
    assert (x.sum(1)==s).all()
    if not z and s==0 and w>0:
        x=x[x[np.arange(len(x)),np.argmax(x!=0,axis=1)]>0]
    x=np.column_stack((np.full(len(x),z,np.int8),x))
    P=np.vstack([calc(x[i:i+8000]) for i in range(0,len(x),8000)])
    code=(P%64).astype(np.uint64)@rad
    u=x[:,1:]
    val=u@(3**np.arange(14))
    keep=np.logical_and.reduce([val<=np.roll(u,k,axis=1)@(3**np.arange(14)) for k in range(1,14)])
    return x,code,keep,P


def targets():
    for i,j,k in product(range(-14,15), range(15),range(15)):
        if abs(i)+j+k>14 or (i+j+k)%2 or j>k or (2*i+59*(i*i+j*j+k*k)-14)%128:continue
        n=(14-abs(i)-j-k)//2
        for a in range(n+1):
            for b in range(n+1-a):
                yield ((2*a+abs(i),i,1),(2*b+j,j,0),(2*(n-a-b)+k,k,0))


def channel(t):
    raw=[catalogue(*s) for s in t]
    a,b,c=sorted(range(3),key=lambda k:len(raw[k][0]))
    i,j=raw[a][1],raw[b][1]
    f=np.flatnonzero(raw[b][2])
    goal=((64*rad.sum()-(i[:,None]+j[f]))&(63*rad.sum())).ravel()
    order=raw[c][1].argsort()
    v=raw[c][1][order]
    loc=v.searchsorted(goal)
    hits=[]
    for h in np.flatnonzero(v[loc%len(v)]==goal):
        x,y=divmod(h,len(f))
        for z in order[loc[h]:v.searchsorted(goal[h],side="right")]:
            ids=[0,0,0]
            ids[a],ids[b],ids[c]=x,f[y],z
            w=np.stack([r[0][i] for i,r in zip(ids,raw)])
            paf=sum(r[3][i] for i,r in zip(ids,raw))
            assert (paf%64==0).all()
            hits.append(np.r_[w.ravel(),paf//64])
    return hits


if __name__=="__main__":
    rows=[]
    for t in targets():
        h=channel(t)
        if h:print(t,len(h),flush=True)
        rows.extend(h)
    x=np.array(rows,int).reshape(-1,52)
    print("hits",len(x),flush=True)
    np.savez_compressed(ROOT/"walsh_13236_ternary.npz",rows=x)
