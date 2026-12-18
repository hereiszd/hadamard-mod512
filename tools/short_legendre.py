"""Search 13-layer cores by prescribing a sparse Legendre part.
For one or two impulses A, set T=S-eV. First solve P_T and then
lift S by matching the exact P_S, symmetrized S,T and skew S-V,A.
"""
from argparse import ArgumentParser
from functools import lru_cache,cache
from itertools import combinations,product
from math import comb
import json
from pathlib import Path
import numpy as np
from symmetric_fibres import certificate
from fingerprint_match import Matcher

b=13
H=np.random.default_rng(531).integers(0,2**64,18,dtype=np.uint64)
idx=np.arange(b)
rev=(-idx)%b


def ac(w):
    return np.column_stack([(w*np.roll(w,j,axis=1)).sum(1) for j in range(1,7)]).astype(np.int32)


def weights(totals,r,m):
    # T has r unit impulses. The other nonzero entries have modulus two.
    for sizes in product(*(range(1-x%2 if j<r else 0,12+int(j>=r)+1)
                           for j,x in enumerate(totals))):
        if sum(sizes)!=m:continue
        if any(j>=r and ((x-2*k)%4 or x>2*k) for j,(x,k) in enumerate(zip(totals,sizes))):continue
        if any(j<r and x>2*k+1 for j,(x,k) in enumerate(zip(totals,sizes))):continue
        if r==1 and sizes[0]%2:continue
        yield sizes


@cache
def all_ternary(n,weight,total):
    if not 0<=weight<=n or abs(total)>weight or (total+weight)%2:
        return np.empty((0,n),np.int16)
    plus=(total+weight)//2
    v=np.array(list(combinations(range(n),weight)),int)
    u=np.array(list(combinations(range(weight),plus)),int)
    sign=-np.ones((len(u),weight),np.int16)
    sign[np.arange(len(u))[:,None],u]=1
    w=np.zeros((len(v),len(u),n),np.int16)
    w[np.arange(len(v))[:,None,None],np.arange(len(u))[None,:,None],v[:,None,:]]=sign
    return w.reshape(-1,n)


@lru_cache(maxsize=50)
def raw(kind,weight,total):
    if kind=="symmetric":
        v=2*all_ternary(6,weight//2,(total-1)//4)
        if (total-1)%4 or weight%2:v=v[:0]
        w=np.column_stack((np.ones(len(v),np.int16),v,v[:,::-1]))
    elif kind=="origin":
        sign=1 if (total-1-2*weight)%4==0 else -1
        v=2*all_ternary(12,weight,(total-sign)//2)
        w=np.column_stack((np.full(len(v),sign,np.int16),v))
    else:
        w=2*all_ternary(13,weight,total//2)
    # Independent translations and reflection for rows with no A.
    # If A has two impulses, only *simultaneous* reflection of rows 0,1
    # is used since the two skew terms can cancel each other.
    if kind in ("free","first"):
        k=3**idx
        code=w@k
        keep=code<=w[:,rev]@k
        if kind=="free":
            for i in range(1,b):
                keep&=code<=w[:,(idx+i)%b]@k
                keep&=code<=w[:,(i-idx)%b]@k
        w=w[keep]
    assert (w.sum(1)==total).all()
    return w,ac(w)


def gen(r,totals,sizes,solver):
    kinds=(["symmetric","free"] if r==1 else ["first","origin"])+["free","free"]
    vs=[raw("origin" if k=="first" else k,i,j) for k,i,j in zip(kinds,sizes,totals)]
    if r==2:
        w=vs[0][0]
        keep=(w@(3**idx))<=(w[:,rev]@(3**idx))
        vs[0]=(w[keep],vs[0][1][keep])
    if any(not len(t[0]) for t in vs):return
    keys=[c.astype(np.uint64)@H[:6] for _,c in vs]
    if r==2:
        for i in range(2):
            x=vs[i][0]
            mask=(x[:,1:7]-x[:,12:6:-1])//2%2
            keys[i]+=((mask.astype(np.uint64)@H[6:12])<<np.uint64(63))
    hits,work=solver.search(keys,0)
    for h in hits:
        if sum(c[j] for j,(_,c) in zip(h,vs)).any():continue
        T=np.array([w[j] for j,(w,_) in zip(h,vs)],int)
        if r==2 and ((T[:2,1:7]-T[:2,12:6:-1]).sum(0)%4).any():continue
        yield T


@lru_cache(maxsize=4096)
def rows(i,t,ss):
    x=np.array(t)
    z=np.flatnonzero(x==0)
    s=np.sign(x)
    v=all_ternary(len(z),len(z),ss-int(s.sum())) if len(z) else np.empty((int(ss==s.sum()),0),int)
    a=np.tile(s,(len(v),1))
    a[:,z]=v
    sym=np.stack([np.roll(x,k)+np.roll(x,-k) for k in range(1,7)],axis=1)
    c=np.column_stack((ac(a),a@sym))
    val=c.astype(np.uint64)@H[:12]
    if not i:
        # P_S and the symmetrized cross-correlation are unchanged by
        # reversing a row with symmetric T.
        if np.array_equal(x,x[rev]):
            keep=(a@(2**idx))<=(a[:,rev]@(2**idx))
            a,val=a[keep],val[keep]
    else:
        skew=2*(a[:,1:7]-a[:,12:6:-1])-(x[1:7]-x[12:6:-1])
        val+=skew.astype(np.uint64)@H[12:]
    return a,val


def attempt(T,S,r,e,matcher):
    cats=[rows(int(e<0 and j<r),tuple(map(int,x)),ss) for j,(x,ss) in enumerate(zip(T,S))]
    if any(not len(k[0]) for k in cats):return None
    for sign in ([1,-1] if r==2 else [1]):
        keys=[y for x,y in cats]
        if sign<0:
            a=cats[1][0]
            skew=2*(a[:,1:7]-a[:,12:6:-1])-(T[1,1:7]-T[1,12:6:-1])
            keys[1]=keys[1]-np.uint64(2)*(skew.astype(np.uint64)@H[12:])
        hits,work=matcher.search(keys,0)
        for h in hits:
            s=np.array([x[j] for j,(x,_) in zip(h,cats)])
            v=e*(s-T)
            a=np.zeros_like(v)
            a[:r,0]=[1,sign][:r]
            assert (abs(v)+abs(a)==1).all()
            if ac(s).sum(0).any() or ac(v).sum(0).any():continue
            if any(((s-v)*(np.roll(a,j,1)-np.roll(a,-j,1))).sum() for j in range(1,7)):continue
            return s,v,a


def run(q,r,totals,sums,solver,limit):
    w=52-r
    d=next(i for i in range(w+1) if ((q+1)*w-4*i-52)%512==0)
    m=min(d,w-d)
    e=1 if m==d else -1
    assert r==1 and e==1 or r==2 and e==-1
    assert all(sum(t*t for t in u)==52 and sum(t*i for t,i in zip(u,totals))==r+2*m for u in sums)
    assert sum(t*t for t in totals)==r+4*m
    sizes=sorted(weights(totals,r,m),key=lambda z:(max(abs(v-m/4) for v in z),max(z),-z[0]))
    out=Path(f"results/short_legendre_{52*q}_i2_20261218.jsonl")
    if out.exists() and any(t["status"]=="FOUND" for t in map(json.loads,out.read_bytes().splitlines())):return True
    done=set()
    if out.exists():
        for t in map(json.loads,out.read_bytes().splitlines()):
            if tuple(t["totals"])==totals and t["sums"]==[list(v) for v in sums] and t["status"]=="NO_HIT":
                done.add(tuple(t["weights"]))
    for wt in sizes:
        if wt in done:continue
        print(q,totals,wt,flush=True)
        row=dict(order=52*q,layers=13,q=q,index=2,r=r,e=e,totals=totals,sums=sums,weights=wt,status="NO_HIT")
        ct=0
        for T in gen(r,totals,wt,solver):
            ct+=1
            for S in sums:
                ans=attempt(T,S,r,e,solver)
                if ans is not None:
                    s,v,a=ans
                    row.update(certificate(s,v,a,q))
                    row.update(s=s.tolist(),v=v.tolist(),a=a.tolist())
                    break
            if row["status"]=="FOUND":break
            if ct>=limit:
                row["status"]="LIMIT"
                break
        row["tested"]=ct
        print(row,flush=True)
        with out.open("a",encoding="utf-8",newline="\n") as f:f.write(json.dumps(row,separators=(",",":"))+"\n")
        if row["status"]=="FOUND":return True


if __name__=="__main__":
    ap=ArgumentParser()
    ap.add_argument("--exe",type=Path,required=True)
    ap.add_argument("q",type=int,choices=[443,167])
    ap.add_argument("--limit",type=int,default=2000)
    args=ap.parse_args()
    with Matcher(args.exe) as m:
        if args.q==443:
            for totals,sums in [
                ((1,7,2,4),[(-1,1,5,5),(-1,1,1,7),(-5,5,1,1)]),
                ((3,3,4,6),[(3,3,-3,5),(5,-3,3,3),(-3,5,3,3)]),
                ((5,5,2,4),[(1,1,-1,7),(1,5,5,-1),(7,-1,1,1),(-1,7,1,1),(5,1,5,-1)]),
                ((3,5,0,6),[(-3,3,3,5)]),((1,1,2,8),[(-5,-1,1,5),(-1,-5,1,5)])]:
                if run(443,2,totals,sums,m,args.limit):break
            else:run(443,1,(5,0,2,6),[(1,5,-1,5),(5,5,1,1)],m,args.limit)
        else:
            run(167,2,(1,5,2,4),[(-1,-1,1,7),(-1,-1,5,5),(1,1,7,1)],m,args.limit)
