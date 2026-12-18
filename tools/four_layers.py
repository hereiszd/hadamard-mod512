"""Exact projection to C4 (or C2 x C2) for a four-row bordered GS array."""
from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
import math
import json
import numpy as np

def shifts(x,klein):
    return [x[:,np.arange(4)^k] if klein else np.roll(x,k,axis=1)
            for k in range(4 if klein else 3)]


def paf(x,klein):
    return np.column_stack([(x*y).sum(1) for y in shifts(x,klein)])


@cache
def catalogue(q,d,klein,U,V):
    h=(q-1)//d
    assert h*d+1==q and h%2 and d%2==0
    signs=[s for s in product((-1,1),repeat=4) if sum(s)==U]
    vals=[v for v in product(range(-d//2,d//2+1),repeat=4) if sum(v)==V]
    reps={}
    for s in signs:
        for v in vals:
            u=tuple(i+2*h*j for i,j in zip(s,v))
            images=[]
            if klein:
                images.extend(tuple(u[i^j] for i in range(4)) for j in range(4))
            else:
                for w in (u,u[::-1]):
                    for k in range(4):images.append(w[k:]+w[:k])
            if not U and not V:
                images.extend([tuple(-i for i in a) for a in images])
            if min(images)==u:reps[u]=(s,v)
    u=np.array(list(reps),dtype=np.int64)
    sv=np.array(list(reps.values()),dtype=np.int64)
    assert (u.sum(1)==U+2*h*V).all()
    return sv,np.column_stack((paf(u,klein),paf(sv[:,0,:],klein)))


def centres(q,d):
    h=(q-1)//d
    out={}
    for a in range(-16,17,4):
        for b in range(-16*d,16*d+1,4):
            if (a+h*b+4)%512==0:
                assert a not in out
                out[a]=(b,(a+h*b+4)//512)
    return out


@cache
def lines(q,d):
    from itertools import combinations_with_replacement
    h=(q-1)//d
    def vals(target):
        return [(s,v,(s+2*h*v-target)//128) for s in range(-4,5,2) for v in range(-2*d,2*d+1)
                if (s+2*h*v-target)%128==0 and (target or s+2*h*v>=0)]
    out=[]
    for x in vals(2):
        for y in combinations_with_replacement(vals(0),3):
            t=[x,*y]
            r=[u[-1] for u in t]
            if any((a-r[0])%2 for a in r):continue
            if not r[0]%2 and sum(r)%4:continue
            out.append(tuple(u[:2] for u in t))
    return tuple(sorted(out,key=lambda x:sum(abs(r)+abs(s) for r,s in x)))


def project(q,d,klein,line):
    h=(q-1)//d
    m=4 if klein else 3
    a,b,c,e=[catalogue(q,d,klein,*x)[1] for x in line]
    # Each T_r - C_r is a multiple of 2h. Preserve T0 ≡ 16+12hd (mod 1024h).
    # For the other lags the required divisibility is T_r+4q-512k by 512h.
    # Use mod 512 on all but the last lag, which follows from the total.
    def key(t,complement):
        r=(t[:,0]-8)//(4*h)
        assert (4*h*r+8==t[:,0]).all()
        if complement:r=3*d-r
        x=r%256
        for k in range(1,m-1):
            v=t[:,k]
            if complement:v=-4*q-v
            x=x*512+(v%512)
        return x
    def positions(x,y,ordered):
        return np.triu_indices(len(x)) if ordered else np.indices((len(x),len(y))).reshape(2,-1)
    i,j=positions(c,e,line[2]==line[3])
    p,r=positions(a,b,False)
    keys=key(c[i]+e[j],True)
    idx=keys.argsort()
    keys=keys[idx];i,j=i[idx],j[idx]
    wanted=key(a[p]+b[r],False)
    lo,hi=keys.searchsorted(wanted),keys.searchsorted(wanted,side="right")
    src=np.repeat(np.arange(len(p)),hi-lo)
    match=np.arange(len(src))+np.repeat(lo-np.cumsum(hi-lo)+(hi-lo),hi-lo)
    if line[1]==line[2]:
        keep=r[src]<=i[match]
        src=src[keep];match=match[keep]
    indices=np.column_stack((p[src],r[src],i[match],j[match]))
    sig=a[p[src]]+b[r[src]]+c[i[match]]+e[j[match]]
    central=np.full(33,-10**8,dtype=np.int64)
    for s,(_,e0) in centres(q,d).items():central[s+16]=e0
    k=central[sig[:,m+1:]+16]
    assert ((sig[:,0]+4*q-16*q-4)%(1024*h)==0).all()
    assert ((sig[:,1:m]+4*q)%512==0).all()
    passed=(k!=-10**8).all(1)
    mod=np.array([2*h]*3 if klein else [h,2*h])
    passed&=(((sig[:,1:m]+4*q)//512-k)%mod==0).all(1)
    return len(sig),indices[passed],sig[passed]


def study(q,d,klein,save):
    assert all(q%k for k in range(2,math.isqrt(q)+1))
    n=16*q+4
    rows=[]
    for j,line in enumerate(lines(q,d)):
        total,idx,sig=project(q,d,klein,line)
        counts=Counter(map(tuple,sig.tolist()))
        print(n,klein,j,line,total,len(idx),len(counts),counts.most_common(1),flush=True)
        rows.append(np.column_stack((np.full(len(idx),j),idx,sig)))
    if save:
        np.savez_compressed(Path("results")/f"four_layers_{n}_i{d}_k{int(klein)}.npz",
                            table=np.vstack(rows))


if __name__=="__main__":
    import argparse
    ap=argparse.ArgumentParser()
    ap.add_argument("q",type=int,nargs="+")
    ap.add_argument("--d",type=int,default=6)
    ap.add_argument("--save",action="store_true")
    args=ap.parse_args()
    for q in args.q:
        for klein in (False,True):study(q,args.d,klein,args.save)
