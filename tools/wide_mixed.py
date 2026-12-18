"""Two independent necessary tests on the width-20 frame with two quadratic fields.

Fix the six layer sums of word i to S[i]+c[i]. Changing the sign on
the constant word can make 1+c[0]>0. Negation followed by translation
by three makes c[3]>=0. Neither change affects periodic correlations.
The zero layer lag test sums individual orbit autocorrelations. The
second test sums each layer over one field and checks the resulting
projected autocorrelations for *every* C6 shift. No hit in these tests
is claimed to be a matrix.
"""
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path
from argparse import ArgumentParser
import json
import numpy as np
from walsh_5276 import field

S=np.array([[1]*6,[1,-1,-1,1,-1,-1],[1,1,-1,1,-1,1],[-1,-1,1,1,1,-1]],np.int32)
ROOT=Path('results')


@lru_cache(maxsize=6)
def tables(p,q):
    a,b,c=field(p)
    d,e,f=field(q)
    w=np.kron(a,d)
    X=1-2*(np.arange(512)[:,None]>>np.arange(9)&1)
    z=X@w
    M=np.kron(b,e)
    C=np.column_stack([((X@x)*X).sum(1) for x in M])
    return X,z,M,C


def alternatives(z,i):
    v=set(map(int,z))
    vals={u-1 for u in v if (u>0 if i==0 else u-2 in v)}
    return sorted(u for u in vals if i!=3 or u>=0)


def profiles(p,q):
    X,z,M,C=tables(p,q)
    assert p%4==3 or q%4==3
    if p%4==3 and q%4==3:sel=[1,3,4,5]
    elif p%4==3:sel=[1,2,4,5]
    else:sel=[3,6,4,7]
    w=np.array([1,256,65536,16777216],np.int64)
    mask=int(w.sum()*127)
    assert ((C-p*q)%4==0).all()
    loc={int(t):set(map(int,(((C[z==t][:,sel]-p*q)//4)%128)@w)) for t in set(z)}
    out=[]
    for i,row in enumerate(S):
        tab={}
        for v in alternatives(z,i):
            g={0}
            for a in row:
                g={(x+y)&mask for x in g for y in loc[v+int(a)]}
            tab[v]=(int(2*v*sum(row)+6*v*v),np.array(sorted(g),np.int64))
        out.append(tab)
    return out


def sweep(p,q):
    # On summing over all field shifts the zero-layer test must satisfy
    # sum_i (2 c_i sum_t S[i,t]+6 c_i^2) = 4(pq-1) mod 1024. The
    # extra factor 2 follows by pairing every nonzero shift with its inverse.
    # If one axis was omitted, its coefficient divided by two is odd.
    catalogues=profiles(p,q)
    t=4*(p*q-1)
    u=(1+256+65536+16777216)
    mask=u*127
    goal=u*(((-20-24*p*q)//4)%128)

    @lru_cache(maxsize=160)
    def join(i,a,j,b):
        x=catalogues[i][a][1]
        y=catalogues[j][b][1]
        if len(x)*len(y)>2000000:
            v=np.empty(0,np.int64)
            for batch in np.array_split(x,(len(x)*len(y)+1999999)//2000000):
                v=np.union1d(v,np.unique((batch[:,None]+y)&mask))
            return v
        return np.unique((x[:,None]+y)&mask)

    hits=[]
    n=0
    for items in product(*catalogues):
        if (sum(h[a][0] for h,a in zip(catalogues,items))-t)%1024:continue
        n+=1
        i,j,k,l=sorted(range(4),key=lambda h:len(catalogues[h][items[h]][1]))
        x=join(i,items[i],l,items[l])
        y=join(j,items[j],k,items[k])
        if len(x)<len(y):x,y=y,x
        h=(goal+u*128-y)&mask
        idx=x.searchsorted(h)
        if (x[idx%len(x)]==h).any():hits.append(items)
    join.cache_clear()
    return n,hits


def pack(c):
    assert (c%4==0).all()
    return (c//4%128).astype(np.uint64)@(np.uint64(1)<<(8*np.arange(c.shape[1],dtype=np.uint64)))


def coordinates(q):
    # Keep both nonzero classes unless inversion already identifies them.
    return [(i,j) for i in range(4) for j in (1,2)
            if not (q%4==3 and i in (0,3) and j==2)]


@lru_cache(maxsize=96)
def proj_options(p,q,i,a):
    X,z,M,C=tables(p,q)
    v=field(p)[0]@X.reshape(-1,3,3)
    return [np.unique(v[z==x+a],axis=0).astype(np.int32) for x in S[i]]


def variants(choices):
    inds=np.indices(tuple(map(len,choices)),dtype=np.int32).reshape(6,-1)
    return np.stack([v[k] for v,k in zip(choices,inds)],axis=1)


@lru_cache(maxsize=96)
def projected(p,q,i,a):
    choices=proj_options(p,q,i,a)
    x=variants(choices)
    m=field(q)[1].astype(np.int32)
    r=np.column_stack([((x@m[j])*np.roll(x,-k,axis=1)).sum((1,2),dtype=np.int64)
                       for k,j in coordinates(q)])
    ref=6*q*p*p
    z=pack(r-ref)
    ids=np.unique(z,return_index=True)[1]
    return z[ids],x[ids]


def projected_goal(p,q):
    k=coordinates(q)
    unit=(2**(8*len(k))-1)//255
    y=np.array([[((4-24*(i==0))*p-24*q*p*p) for i,j in k]],dtype=np.int64)
    return np.uint64(unit*128)+pack(y)[0],np.uint64(unit*127)


def check_projection(p,q,hits,budget=80000000):
    def width(i,a):
        return int(np.prod(list(map(len,proj_options(p,q,i,a)))))
    @lru_cache(maxsize=6)
    def join(i,a,j,b):
        x,y=[projected(p,q,t,v)[0] for t,v in ((i,a),(j,b))]
        if len(x)*len(y)>budget:return None
        return np.unique((x[:,None]+y)&mask)

    goal,mask=projected_goal(p,q)
    result=[]
    for items in hits:
        if max(width(i,a) for i,a in enumerate(items))>500000:
            result.append((items,'size_limit'))
            continue
        v=[len(projected(p,q,i,a)[0]) for i,a in enumerate(items)]
        i,j,k,l=sorted(range(4),key=v.__getitem__)
        x=join(i,items[i],l,items[l])
        y=join(j,items[j],k,items[k])
        if x is None or y is None:
            result.append((items,'pair_limit'))
            continue
        if len(x)<len(y):x,y=y,x
        h=(goal-y)&mask
        ix=x.searchsorted(h)
        ok=x[ix%len(x)]==h
        if ok.any():result.append((items,int(ok.sum())))
    join.cache_clear()
    projected.cache_clear()
    return result


def run(p,q,reuse=False):
    n=24*p*q+20
    path=ROOT/f"wide_six_{n}_mixed_20261218.json"
    partial=ROOT/f"wide_six_{n}_lag0_20261218.json"
    if reuse:
        entry=json.loads(partial.read_bytes())
        assert (entry["p"],entry["q"])==(p,q)
        hits=entry['survivors']
    else:
        attempted,hits=sweep(p,q)
        entry=dict(order=n,p=p,q=q,frame=1388,indices=[2,2],centres=S.tolist(),
                   reduced_offsets=attempted,survivors=hits)
        partial.write_text(json.dumps(entry,separators=(",",":"))+"\n",encoding='utf-8',newline='\n')
    print(n,"lag0",entry["reduced_offsets"],len(hits),flush=True)
    a=check_projection(p,q,hits)
    print(n,"onto",q,len(a),Counter(v for t,v in a if isinstance(v,str)),a[:4],flush=True)
    b=check_projection(q,p,[k for k,t in a])
    print(n,"onto",p,len(b),Counter(v for t,v in b if isinstance(v,str)),b[:4],flush=True)
    r=dict(order=n,frame=1388,group=[6,p,q],indices=[2,2],lag_zero=partial.as_posix(),
           project_onto_q=a,then_onto_p=b)
    path.write_text(json.dumps(r,indent=2)+"\n",encoding="utf-8",newline="\n")


if __name__=="__main__":
    if not __debug__:raise RuntimeError("run without -O")
    ap=ArgumentParser()
    ap.add_argument("p",type=int)
    ap.add_argument("q",type=int)
    ap.add_argument("--reuse",action="store_true")
    args=ap.parse_args()
    run(args.p,args.q,args.reuse)
