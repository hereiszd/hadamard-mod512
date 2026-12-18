"""Lift C6 projections using integer correlation and angular energies."""
from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache,cache
from itertools import product
import json
import math
from pathlib import Path
from time import monotonic,time

import numpy as np
from six_layers import catalogue,targets
from search_2876 import coset_labels
from search_paley_two_rank4 import primitive_root

ROOT=Path("results")
FOURIER=np.array([[1,2,2,1],[1,1,-1,-1],[1,-1,-1,1],[1,-2,2,-1]],dtype=np.int64).T
RNG=np.random.default_rng(20261218)
HASH=RNG.integers(0,2**64,24,dtype=np.uint64)
ALTERNATING=np.array([1,-1,1,-1,1,-1],dtype=np.int64)


def alt_lower(q,d,s,v):
    h=(q-1)//d
    centre=s@ALTERNATING
    z=v@ALTERNATING
    lo,k=np.divmod(z,d)
    ceiling=(d-k)*lo**2+k*(lo+1)**2
    return q*(centre**2+4*h*ceiling)-(centre+2*h*z)**2


def angular_bound(q,d,record,p):
    a,b=[catalogue(q,d,x)[0] for x in (True,False)]
    lowx,lowy=[alt_lower(q,d,x[:,0,:],x[:,1,:]) for x in (a,b)]
    low=lowx[p[:,0]]+lowy[p[:,1:]].sum(1)
    # Parseval removes precisely the principal q-character.
    k=np.array(record["central"],dtype=np.int64)
    r=512*k-4
    r[0]=24*q
    cap=int(q*(r@FOURIER[:,3])-np.array(record["signature"][:4])@FOURIER[:,3])
    return low,cap


@cache
def matrices(q,d):
    c=coset_labels(q,primitive_root(q),d).astype(np.int32)
    width=d+1
    out=[]
    for j in range(width):
        lag=int(np.flatnonzero(c==j)[0])
        t=np.bincount(width*c+np.roll(c,lag),minlength=width*width).reshape(width,width)
        out.append(t)
    return np.array(out,dtype=np.int32)


@cache
def options(d,t):
    return np.array([r for r in product((1,-1),repeat=d) if sum(r)==2*t],dtype=np.int8)


@lru_cache(maxsize=220)
def lifted(q,d,x,j):
    s,v=catalogue(q,d,x)[0][j]
    opts=[options(d,int(t)) for t in v]
    n=math.prod(map(len,opts))
    idx=np.indices(tuple(map(len,opts)),dtype=np.int32).reshape(6,n)
    w=np.stack([a[k] for a,k in zip(opts,idx)],axis=1)
    u=np.empty((n,6,d+1),dtype=np.int32)
    u[:,:,0]=s
    u[:,:,1:]=w
    # Each column at a nonzero class is a sign sequence of length six.
    ang=np.stack([np.sum(w*np.roll(w,a,axis=1),axis=(1,2),dtype=np.int32) for a in range(4)],axis=1)
    energies=ang@FOURIER
    corr=np.empty((n,4,d+1),dtype=np.int32)
    for b,t in enumerate(matrices(q,d)):
        A=u@t
        for k in range(4):
            corr[:,k,b]=(A*np.roll(u,k,axis=1)).sum((1,2))
    assert np.all(corr[:,0,0]==6*q)
    # Keep a witness for each distinct exact signature.
    rational=corr.reshape(n,-1)
    code=rational.view(np.dtype((np.void,rational.dtype.itemsize*rational.shape[1]))).ravel()
    ids=np.unique(code,return_index=True)[1]
    corr=corr[ids]
    fingerprint=corr.reshape(len(ids),-1).astype(np.uint64)@HASH[:4*(d+1)]
    return u[ids].astype(np.int8),energies[ids],corr,fingerprint


def target(q,d,rec,z):
    k=np.array(rec["central"],dtype=np.int64)
    r=512*k-4
    r[0]=24*q
    h=(q-1)//d
    center=np.array(rec["signature"][-4:])
    assert not ((r-center)%h).any()
    energies=((r-center)//h)@FOURIER
    corr=np.column_stack((r,512*np.array(z,dtype=np.int64)-4))
    fp=corr.ravel().astype(np.uint64)@HASH[:4*(d+1)]
    return energies,corr,fp


def prune(cats,e):
    masks=[np.arange(len(a[0])) for a in cats]
    while all(len(ids) for ids in masks):
        mins=np.array([c[1][i].min(0) for c,i in zip(cats,masks)])
        maxs=np.array([c[1][i].max(0) for c,i in zip(cats,masks)])
        upper=e-mins.sum(0)
        lower=e-maxs.sum(0)
        if (upper<0).any() or (lower>0).any():return None
        changed=False
        for j,(c,i) in enumerate(zip(cats,masks)):
            en=c[1][i]
            keep=((en<=upper+mins[j])&(en>=lower+maxs[j])).all(1)
            if not keep.all():
                masks[j]=i[keep]
                changed=True
        if not changed:return masks
    return None


def match(cats,ids,goal,stats):
    e,corr,fp=goal
    a,b,c,d=sorted(range(4),key=lambda i:len(ids[i]))
    if len(ids[a])*len(ids[d])>len(ids[b])*len(ids[c]):
        a,d,b,c=b,c,a,d
    left,right=(a,d),(b,c)
    keys=[cat[3][xx] for cat,xx in zip(cats,ids)]
    size,other=len(keys[a])*len(keys[d]),len(keys[b])*len(keys[c])
    stats['pairs']+=size+other
    for start in range(0,len(keys[a]),max(1,900000//len(keys[d]))):
        step=max(1,900000//len(keys[d]))
        x=(keys[a][start:start+step,None]+keys[d]).ravel()
        perm=x.argsort()
        sortedx=x[perm]
        for k in range(0,len(keys[b]),max(1,75000//len(keys[c]))):
            y=(fp-keys[b][k:k+max(1,75000//len(keys[c])),None]-keys[c]).ravel()
            pos=sortedx.searchsorted(y)
            hit=np.flatnonzero(sortedx[pos.clip(max=len(sortedx)-1)]==y)
            for j in hit:
                for h in range(pos[j],sortedx.searchsorted(y[j],side="right")):
                    u,v=divmod(perm[h],len(keys[d]))
                    p,r=divmod(j,len(keys[c]))
                    ii=[0]*4
                    ii[a],ii[d],ii[b],ii[c]=ids[a][start+u],ids[d][v],ids[b][k+p],ids[c][r]
                    if np.array_equal(sum(t[2][i] for i,t in zip(ii,cats)),corr):
                        return [t[0][i].tolist() for i,t in zip(ii,cats)]
    return None


@cache
def filters(q,d):
    # Fourier positivity using integer polynomials. 1732/1000 < sqrt(3).
    # Replacing sqrt(3) by a smaller rational weakens the inequalities safely.
    from six_spectral import waves
    norm,real,imag=waves(q,d,256)
    row=[]
    for j in range(d):
        c=np.array([norm]+[real[(j+k)%d] for k in range(d)],np.int64)
        s=np.array([0]+[imag[(j+k)%d] for k in range(d)],np.int64)
        for k in range(4):
            p=250*FOURIER[:,k,None]*c
            if k in (0,3):
                row.append(p.ravel())
            else:
                b=433*np.array((0,1,1 if k==1 else -1,0),np.int64)[:,None]*s
                row.extend(((p-b).ravel(),(p+b).ravel()))
    forms=np.unique(np.array(row),axis=0)
    assert max(abs(forms).sum(1).tolist())*(24*q+4)<2**61
    return forms.T.copy()


def positive(cats,goal,q,d):
    e,corr,fp=goal
    mat=filters(q,d)
    threshold=corr.ravel()@mat
    assert (threshold>=0).all()
    # Iterate over both the Gram inequalities and necessary angular energies.
    data=[]
    for w,en,z,keys in cats:
        f=z.reshape(len(z),-1).astype(np.int64)
        zpsd=f@mat
        assert (zpsd>=0).all()
        data.append((w,np.column_stack((en,zpsd,f))))
    return prune(data,np.concatenate((e,threshold,corr.ravel())))


def accelerated(cats,goal,stats,q,d,matcher):
    idx=positive(cats,goal,q,d)
    if idx is None:
        stats["spectral_rejected"]+=1
        return
    e,corr,fp=goal
    keys=[c[3][i] for c,i in zip(cats,idx)]
    hits,count=matcher.search(keys,fp)
    stats["pairs"]+=count
    for hit in hits:
        ix=[i[j] for i,j in zip(idx,hit)]
        if np.array_equal(sum(c[2][i] for c,i in zip(cats,ix)),corr):
            return [c[0][i].tolist() for c,i in zip(cats,ix)]


def study(q,d,path,stop,matcher=None):
    n=24*q+4
    tab=np.load(ROOT/f"six_layers_{n}_i{d}.npz")["table"]
    recs=json.loads((ROOT/f"six_spectral_{n}_i{d}.json").read_bytes())
    existing=[json.loads(s) for s in path.read_bytes().splitlines()] if path.exists() else []
    ts=monotonic()
    ix=0
    for num,rec in enumerate(recs['results']):
        if not rec['passed']:continue
        p=tab[(tab[:,4:]==rec["signature"]).all(1),:4]
        low,cap=angular_bound(q,d,rec,p)
        print(n,num,len(p),"min",int(low.min()),"cap",cap,"possible",int((low<=cap).sum()),flush=True)
        for offset in range(0,len(p),100):
            if time()>=stop:return
            if ix<len(existing):
                item=existing[ix]
                assert (item["prime"],item["record"],item["offset"])==(q,num,offset)
                if item.get("found"):return
                ix+=1
                continue
            item=dict(prime=q,index=d,record=num,offset=offset,checked=0,cap=cap,
                      minimum=int(low[offset:offset+100].min()),target_count=len(rec["passed"]))
            stats=Counter()
            for k in range(offset,min(len(p),offset+100)):
                item["checked"]+=1
                if low[k]>cap:
                    stats["alt_rejected"]+=1
                    continue
                cats=[lifted(q,d,j==0,int(h)) for j,h in enumerate(p[k])]
                e=target(q,d,rec,rec["passed"][0])[0]
                mask=prune(cats,e)
                if mask is None:
                    stats["energy_rejected"]+=1
                    continue
                for z in rec['passed']:
                    goal=target(q,d,rec,z)
                    sol=match(cats,mask,goal,stats) if matcher is None else accelerated(cats,goal,stats,q,d,matcher)
                    if sol is not None:
                        item.update(found=sol,profile=k,cosets=z)
                        break
                if item.get("found"):break
            if matcher is not None:item["accelerated"]=True
            item.update(stats)
            with path.open("a",encoding="utf-8",newline="\n") as f:
                f.write(json.dumps(item,separators=(",",":"))+"\n")
            ix+=1
            if item.get("found") or ix%10==1:print(n,num,offset,stats,round(monotonic()-ts,2),flush=True)
            if item.get("found"):return


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("q",type=int,nargs="+")
    ap.add_argument("--d",type=int,default=4)
    ap.add_argument("--stop",type=int,default=2**40)
    ap.add_argument("--exe",type=Path)
    ap.add_argument("--outdir",type=Path,default=ROOT)
    args=ap.parse_args()
    from contextlib import nullcontext
    from fingerprint_match import Matcher
    with (Matcher(args.exe) if args.exe else nullcontext()) as matcher:
        for q in args.q:
            study(q,args.d,args.outdir/f"six_lifts_{24*q+4}_i{args.d}.jsonl",args.stop,matcher)
