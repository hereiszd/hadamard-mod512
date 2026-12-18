"""Lift exact four-layer projections on C4 x Fq, d=6. Require exact mixed blocks."""
from argparse import ArgumentParser
from collections import Counter
from functools import cache,lru_cache
import json,math
from pathlib import Path
from time import monotonic
import numpy as np
from four_layers import lines,catalogue
from six_lifts import matrices,options,prune
from six_spectral import waves
from fingerprint_match import Matcher

ROOT=Path("results")
HASH=np.random.default_rng(184).integers(0,2**64,(3,7),dtype=np.uint64)
FOURIER=np.array([[1,2,1],[1,0,-1],[1,-2,1]],dtype=np.int64).T


@cache
def forms(q,d):
    norm,re,im=waves(q,d,256)
    allrows=[]
    for j in range(d):
        r=[norm]+[re[(k+j)%d] for k in range(d)]
        t=[0]+[im[(k+j)%d] for k in range(d)]
        r=np.array(r,dtype=np.int64)
        t=np.array(t,dtype=np.int64)
        for e in (1,-1):
            allrows.append(np.stack((r,2*e*r,r)).ravel())
            allrows.append(np.stack((r,2*e*t,-r)).ravel())
    a=np.unique(np.stack(allrows),axis=0).T.copy()
    assert a.shape[0]==21 and int(abs(a).sum(0).max())*(16*q+4)<2**62
    return a


def features(q,d,corr):
    p=corr.reshape(-1,21).astype(np.int64)
    energy=p[:,::7]@FOURIER
    psd=p@forms(q,d)
    assert (psd>=0).all()
    return np.column_stack((p,energy,psd))


@lru_cache(maxsize=20)
def lifted(q,d,x,idx):
    sv,_=catalogue(q,d,False,2*int(x),0)
    s,v=sv[idx]
    opts=[options(d,int(t)) for t in v]
    n=math.prod(map(len,opts))
    j=np.indices(tuple(map(len,opts)),dtype=np.int32).reshape(4,n)
    u=np.empty((n,4,d+1),dtype=np.int32)
    u[:,:,0]=s
    for k,a in enumerate(opts):u[:,k,1:]=a[j[k]]
    corr=np.empty((n,3,d+1),dtype=np.int32)
    for b,t in enumerate(matrices(q,d)):
        mat=u@t
        for a in range(3):
            corr[:,a,b]=(mat*np.roll(u,a,axis=1)).sum((1,2))
    assert np.all(corr[:,0,0]==4*q)
    keys=(corr.astype(np.uint64)*HASH).sum((1,2),dtype=np.uint64)
    # Deduplicate exact vectors only.
    code=corr.reshape(n,21).view('V84').ravel()
    ids=np.unique(code,return_index=True)[1]
    corr=corr[ids]
    return (u[ids].astype(np.int8),features(q,d,corr),keys[ids],corr)


def canonical(z):
    return tuple(map(tuple,z))==min(tuple(tuple(x[i:]+x[:i]) for x in z) for i in range(len(z[0])))


def tasks(q):
    name=f"{16*q+4}_i6_k0"
    prof=np.load(ROOT/f"four_layers_{name}.npz")["table"]
    rec=json.loads((ROOT/f"four_spectral_{name}.json").read_bytes())
    out=[]
    for j,r in enumerate(rec['results']):
        u=prof[(prof[:,5:]==r["signature"]).all(1)]
        keep=[z for z in r["passed"] if canonical(z)]
        if not keep:continue
        for k,row in enumerate(u):
            if row[0]:continue
            h=[]
            for a,i in enumerate(row[1:5]):
                s,v=catalogue(q,6,False,2*int(a==0),0)[0][i]
                h.append(math.prod(math.comb(6,3+int(x)) for x in v))
            a,b,c,d=sorted(h)
            out.append(((a*d+b*c)*len(keep),j,k,r,row,keep))
    return sorted(out)


def match(q,matcher,cats,rec,z):
    c=np.column_stack((rec['central'],z))
    corr=512*c-4
    corr[0,0]=16*q
    feat=features(q,6,corr)[0]
    idx=prune(cats,feat)
    if idx is None:return 0,None
    key=(corr.astype(np.uint64)*HASH).sum(dtype=np.uint64)
    keys=[a[2][i] for a,i in zip(cats,idx)]
    # Simultaneously rotate field classes by any period fixing the target.
    period=next(t for t in (1,2,3,6) if (np.roll(corr[:,1:],t,axis=1)==corr[:,1:]).all())
    if period<6:
        h=int(np.argmax(list(map(len,idx))))
        arr=cats[h][3][idx[h]]
        least=keys[h]
        mask=np.ones(len(least),bool)
        for i in range(period,6,period):
            rotated=arr.copy()
            rotated[:,:,1:]=np.roll(arr[:,:,1:],i,axis=2)
            mask&=least<=(rotated.astype(np.uint64)*HASH).sum((1,2),dtype=np.uint64)
        idx[h]=idx[h][mask]
        keys[h]=least[mask]
    hits,work=matcher.search(keys,key)
    for sol in hits:
        ix=[p[k] for p,k in zip(idx,sol)]
        if np.array_equal(sum(a[3][j] for a,j in zip(cats,ix)),corr):
            masks=[sum(1<<i for i,t in enumerate(a[0][k].ravel()) if t<0) for a,k in zip(cats,ix)]
            return work,dict(masks=masks,paf=sorted(set(map(int,corr.ravel()[1:]))),status="FOUND")
    return work,None


def study(q,matcher,folder):
    n=16*q+4
    path=folder/f"four_lifts_{n}_i6_20261218.jsonl"
    old=list(map(json.loads,path.read_bytes().splitlines())) if path.exists() else []
    if any(x["status"]=="FOUND" for x in old):return
    done={(x["record"],x["offset"]) for x in old}
    total=tasks(q)
    print(n,len(total),flush=True)
    start=monotonic()
    for i,(raw,j,k,r,row,keep) in enumerate(total):
        if (j,k) in done:continue
        cats=[lifted(q,6,t==0,int(ix)) for t,ix in enumerate(row[1:5])]
        record=dict(order=n,q=q,index=6,layers=4,record=j,offset=k,profile=row[1:5].tolist(),
                    targets=0,pairs=0,status="NO_HIT")
        for z in keep:
            cnt,sol=match(q,matcher,cats,r,z)
            record["targets"]+=1
            record["pairs"]+=cnt
            if sol:
                record.update(sol)
                break
        with path.open('a',encoding="utf-8",newline="\n") as f:
            f.write(json.dumps(record,separators=(",",":"))+"\n")
        if sol or i%10==0:print(i,record,round(monotonic()-start,2),flush=True)
        if sol:return


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("q",type=int,nargs="+")
    ap.add_argument("--exe",type=Path,required=True)
    ap.add_argument("--outdir",type=Path,default=ROOT)
    args=ap.parse_args()
    with Matcher(args.exe) as matcher:
        for q in args.q:study(q,matcher,args.outdir)
