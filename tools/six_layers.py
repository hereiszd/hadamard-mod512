"""Projection onto C6 and the six central signs of each bordered GS word."""
import argparse
from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
import json
import math
import numpy as np


def paf(x):
    return np.column_stack([(x*np.roll(x,k,axis=1)).sum(1) for k in range(4)])


@cache
def catalogue(q,d,x):
    # Exact line sums (2,0,0,0), h > 6 ensures unique centre counts.
    h=(q-1)//d
    assert h*d+1==q and h>6 and h%2 and d%2==0
    signs=[s for s in product((-1,1),repeat=6) if sum(s)==2*int(x)]
    vals=[v for v in product(range(-d//2,d//2+1),repeat=6) if sum(v)==0]
    reps={}
    for s in signs:
        for v in vals:
            u=tuple(i+2*h*j for i,j in zip(s,v))
            if u in reps:continue
            images=[]
            for w in (u,u[::-1]):
                for k in range(6):
                    a=w[k:]+w[:k]
                    images.append(a)
                    if not x:images.append(tuple(-i for i in a))
            if min(images)==u:reps[u]=(s,v)
    u=np.array(list(reps),dtype=np.int64)
    sv=np.array(list(reps.values()),dtype=np.int64)
    assert ((u.sum(1)==2*int(x))).all()
    return sv,np.column_stack((paf(u),paf(sv[:,0,:])))


def targets(q,d):
    h=(q-1)//d
    # For each central shift k=1,2,3, R(k,0)=a+h*b.
    out={}
    for a in range(-24,25,4):
        for b in range(-24*d,24*d+1,4):
            if (a+h*b+4)%512==0:
                assert a not in out
                out[a]=(b,(a+h*b+4)//512)
    return out


def match(q,d):
    h=(q-1)//d
    a,b=[catalogue(q,d,x)[1] for x in (True,False)]
    # Key encodes combined T_0 mod 1024h and T_1,T_2 mod 512.
    # T(0) = 24 + 4h * (20 mod 256).
    def key(t,complement):
        r=(t[:,0]-12)//(4*h)
        assert np.array_equal(4*h*r+12,t[:,0])
        x,y=t[:,1],t[:,2]
        if complement:r,x,y=20-r,-4*q-x,-4*q-y
        return ((r%256)<<18)+((x%512)<<9)+y%512
    i,j=np.triu_indices(len(b))
    keys=key(b[i]+b[j],True)
    idx=keys.argsort()
    keys=keys[idx]
    i,j=i[idx],j[idx]
    for first in range(0,len(a),16):
        p,r=np.indices((min(len(a)-first,16),len(b))).reshape(2,-1)
        p+=first
        t=a[p]+b[r]
        wanted=key(t,False)
        lo=keys.searchsorted(wanted)
        hi=keys.searchsorted(wanted,side="right")
        source=np.repeat(np.arange(len(p)),hi-lo)
        if not len(source):continue
        pair=np.arange(len(source))+np.repeat(lo-np.cumsum(hi-lo)+(hi-lo),hi-lo)
        ok=r[source]<=i[pair]
        source=source[ok]
        pair=pair[ok]
        yield (np.column_stack((p[source],r[source],i[pair],j[pair])),t[source]+b[i[pair]]+b[j[pair]])


def pass_centre(q,d,v):
    h=(q-1)//d
    allowed=targets(q,d)
    tab=np.full(49,-100000000,dtype=np.int64)
    for a,(b,k) in allowed.items():tab[a+24]=k
    ks=tab[v[:,5:]+24]
    test=(ks!=-100000000).all(1)
    assert ((v[:,0]+4*q-24*q-4)%(1024*h)==0).all()
    assert ((v[:,1:4]+4*q)%512==0).all()
    B=((v[:,1:4]+4*q)//512-ks)
    test &= ((B%np.array([h,h,2*h]))==0).all(1)
    return test


def study(q,d,save=False):
    assert q>2 and all(q%k for k in range(2,math.isqrt(q)+1))
    h=(q-1)//d
    a,b=[catalogue(q,d,x)[1] for x in (True,False)]
    cnt=0
    profiles=[]
    for p,v in match(q,d):
        cnt+=len(p)
        test=pass_centre(q,d,v)
        if test.any():
            profiles.append(np.column_stack((p[test],v[test])))
    tab=np.vstack(profiles) if profiles else np.empty((0,12),dtype=np.int64)
    hist=Counter(((tab[:,4]+4*q-24*q-4)//(1024*h)).tolist())
    cases=Counter(map(tuple,tab[:,4:].tolist()))
    if save:
        np.savez_compressed(Path("results")/f"six_layers_{24*q+4}_i{d}.npz",table=tab)
    return dict(order=24*q+4,prime=q,index=d,first=len(a),other=len(b),matched=cnt,passed=len(tab),
                signatures=len(cases),units=sorted(hist.items()),sample=tab[:1].tolist())


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("q",type=int,nargs="+")
    ap.add_argument("--d",type=int,default=4)
    ap.add_argument("--save",action="store_true")
    args=ap.parse_args()
    for q in args.q:print(json.dumps(study(q,args.d,args.save)),flush=True)
